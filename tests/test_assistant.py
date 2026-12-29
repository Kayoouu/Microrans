"""Assistant : règles pures, sans Qt — états de l'arbre, maillage réglé par la
physique, diagnostic. Les valeurs de référence sont celles du README et de docs/depannage.md."""
import copy
import re
from pathlib import Path

import pytest

from microrans import assistant as A
from microrans.cli import examples_dir
from microrans.fv2d.case import run_case
from microrans.mesh2d.builder import build_mesh, load_config

ROOT = Path(__file__).resolve().parents[1]


def example(name):
    return load_config(examples_dir() / f"{name}.toml")


# ------------------------------------------------------------------ arbre
@pytest.mark.parametrize("name", ["cavite_re100", "cylindre_re20", "plaque_plane_loi_de_paroi",
                                  "tuyau_turbulent_sst", "canal_turbulent_3d",
                                  "compressible_rampe_mach2", "sphere_re100_axisym"])
def test_boundaries_known_before_meshing(name):
    c = example(name)
    m = build_mesh(c)
    per = {p for pair in m.periodic_pairs for p in pair[:2]}
    assert set(A.expected_boundaries(c)) == {n for n, _, _ in m.all_boundary_patches()
                                             if n not in per}


def test_tree_of_a_complete_case_has_nothing_to_do():
    root = A.case_tree(example("cylindre_re20"))
    assert all(n.state in (A.OK, A.NONE) for n in root.walk())
    assert A.next_step(root)[0].key == "maillage"        # pas encore généré


def test_tree_of_an_incomplete_case():
    c = example("naca0012_sa")
    del c["physics"]["reynolds"], c["boundary"]["farfield"]
    c["physics"]["model"] = "ke"
    c["solver"].update(wall_treatment="wall_function", max_iterr=10)
    root = A.case_tree(c)
    st = {n.key: n.state for n in root.walk()}
    assert st["fluide"] == st["cl.farfield"] == st["cl"] == A.TODO
    assert st["modele"] == st["physique"] == A.ERROR        # le plus grave remonte
    assert st["etude.numerique"] == A.WARN and st["cl.airfoil"] == st["geometrie"] == A.OK
    assert root.find("modele").path == ("solver", "wall_treatment")
    assert not root.messages                                # aucun message sans étape
    assert A.next_step(root)[0].key == "modele"


@pytest.mark.parametrize("msg, key, path", [
    ("[boundary.inlet] (inlet) : donner la vitesse U = [ux, uy] ou le débit flow_rate.",
     "cl.inlet", ("boundary", "inlet", "U")),
    ("[physics] nu = -1 : doit être > 0.", "fluide", ("physics", "nu")),
    ("[solver] dt manquant (mode transient : pas de temps).", "etude.type", ("solver", "dt")),
    ("[mesh.layers] n = 0 : doit être ≥ 1.", "maillage", ("mesh", "layers", "n")),
    ("[[bodies]] n° 1, type : clé inconnue", "geometrie", ("bodies", "type")),
    ("Section [porous] : sans effet avec le solveur compressible", "options", None),
])
def test_messages_go_to_their_step(msg, key, path):
    assert A.route(msg) == (key, path)


def test_results_become_stale_only_when_physics_changes():
    c = example("cylindre_re20")
    s = {"mode": "steady", "converged": True, "cylinder": {"Cd": 2.0, "Cl": 0.0}}
    d = copy.deepcopy(c)
    d["solver"]["max_iter"] = 9999                          # sans effet sur le résultat
    d["output"]["directory"] = "ailleurs"
    assert A.changed_keys(c, d) == []
    d["physics"]["reynolds"] = 40
    assert A.changed_keys(c, d) == ["[physics] reynolds : 20 → 40"]
    root = A.case_tree(d, run_cfg=c, summary=s, findings=[])
    assert root.find("calcul").state == root.find("resultats").state == A.STALE
    assert "reynolds : 20 → 40" in root.find("calcul").messages[0][1]


# ------------------------------------------------------------------ maillage
def values(p):
    return {i.path[-1]: i.value for i in p.items}


def test_three_levels_are_nested():
    """Rapport 2 dans chaque direction à domaine égal : condition du GCI."""
    c = example("naca0012_sa")
    a, b, f = (A.propose_mesh(c, lv) for lv in ("grossier", "normal", "fin"))
    assert f.cells == 4 * b.cells == 16 * a.cells
    va, vb, vf = values(a), values(b), values(f)
    assert va["farfield_radius"] == vb["farfield_radius"] == vf["farfield_radius"] == 30.0
    assert va["first_height"] == pytest.approx(2.2 * vb["first_height"], rel=0.05)
    assert vb["first_height"] == pytest.approx((1 + 1.2 ** 0.5) * vf["first_height"], rel=0.05)
    assert len({A.study_signature(A.apply_proposal(c, p)) for p in (a, b, f)}) == 1
    assert c == example("naca0012_sa")                      # cas d'origine intact


def test_target_depends_on_the_model():
    c = example("naca0012_sa")
    p = A.propose_mesh(c)
    assert p.yplus_max == pytest.approx(1.0, rel=0.05)
    c["physics"]["model"] = "sst"
    assert A.propose_mesh(c).yplus_max == pytest.approx(1.0, rel=0.05)
    c["physics"]["model"] = "ke"                            # k-ε : +4 à +8 % sur λ dès y⁺ = 1
    assert A.propose_mesh(c).yplus_max == pytest.approx(0.5, rel=0.05)
    c["physics"]["model"] = "sst"
    c["solver"]["wall_treatment"] = "wall_function"
    p = A.propose_mesh(c)
    assert p.yplus_mean == pytest.approx(50.0, rel=0.05)
    assert not any("trop mince" in n for n in p.notes)
    c["physics"]["reynolds"] = 5e4                          # δ⁺ trop petit
    assert any("trop mince" in n for n in A.propose_mesh(c).notes)


@pytest.mark.parametrize("name, why", [("sang_carreau_artere", "non newtonien"),
                                       ("convection_naturelle_ra1e5", "naturelle"),
                                       ("sphere_re100_axisym", "révolution"),
                                       ("compressible_plaque_laminaire", "compressible"),
                                       ("plaque_plane_sa", "blocks"),
                                       ("eolienne_disque_actuateur", "paroi")])
def test_no_proposal_outside_of_the_measured_cases(name, why):
    p = A.propose_mesh(example(name))
    assert not p.ok and why in p.why_not and not p.items


def test_every_example_goes_through():
    """Arbre, proposition et diagnostic : aucune exception sur les cas fournis, même avec un résumé réduit."""
    from microrans.mesh2d.builder import load_config
    n = 0
    for f in sorted(examples_dir().glob("*.toml")):
        c = load_config(f)
        if "boundary" not in c:
            continue
        n += 1
        A.next_step(A.case_tree(c, f.parent))
        for lv in A.LEVELS:
            p = A.propose_mesh(c, lv, base_dir=f.parent)
            assert p.ok or p.why_not, f.name
        walls = {k: {"Cd": 0.1, "Cl": 0.0, "yplus_max": 2.0, "yplus_mean": 1.0} for k, b in c["boundary"].items()
                 if isinstance(b, dict) and b.get("type") == "wall"}
        assert A.verdict(A.diagnose(c, steady(c, **walls), base_dir=f.parent, records=[A.study_record(c, steady(c, **walls))]))
    assert n >= 25


def test_hybrid_mesh_around_an_airfoil():
    """Proposé pour un profil (C_d et C_l à 1.4 % près du maillage en O dès le niveau grossier), triangles seuls remplacés."""
    c = {"mesh": {"type": "hybrid"}, "bodies": [{"type": "naca", "code": "2412", "name": "aile"}],
         "physics": {"model": "sa", "reynolds": 2e6, "angle_of_attack": 3.0},
         "boundary": {"aile": {"type": "wall"}, "rectangle": {"type": "farfield", "U": [1.0, 0.0]}}}
    for kind in ("hybrid", "unstructured"):
        c["mesh"]["type"] = kind
        p = A.propose_mesh(c)
        v = {i.path: i.value for i in p.items}
        assert p.ok and v[("mesh", "layers", "first_height")] == pytest.approx(1e-5, rel=0.1) and v[("mesh", "h_surface")] < 0.02
        assert v.get(("mesh", "type"), "hybrid") == "hybrid"
    c["bodies"] = [{"type": "circle", "radius": 0.5, "name": "aile"}]
    assert A.propose_mesh(c).ok


# ------------------------------------------------------------------ trou radial tournant
def test_hole_is_recognized_and_its_mesh_proposed():
    """Exemple du trou tournant : vitesse dans le trou d'après l'entrée, y⁺ proche du calcul (3.80 au maximum, 1.66 en
    moyenne), mailles qui grandissent peu, rapport de finesse 1.3 au moins pour le GCI."""
    from microrans.mesh3d.hole import hole_ratios
    c = example("trou_radial_tournant_3d")
    assert A.hole_velocity(c) == pytest.approx(20.0)
    f = A.wall_flow(c)["hole"]
    assert f.kind == "trou" and f.reynolds == pytest.approx(7692, rel=1e-3)
    mean, ymax = A.expected_yplus(c)["hole"]
    assert ymax == pytest.approx(3.80, rel=0.05) and mean == pytest.approx(1.66, rel=0.05)
    root = A.case_tree(c)
    assert root.find("rotation").value == "3000 tr/min" and root.find("rotation").page == "physique"
    assert [root.find(f"cl.{n}").state for n in ("inlet", "chamber", "plate", "hole", "outlet")] == [A.OK] * 5
    p = {lv: A.propose_mesh(c, lv) for lv in A.LEVELS}
    for q in p.values():
        assert q.ok, q.notes
        m = A.apply_proposal(c, q)["mesh"]
        assert max(r for r, _ in hole_ratios(m).values()) < 1.35
    assert p["normal"].yplus_max == pytest.approx(2.5, rel=0.02)
    assert p["fin"].cells / p["normal"].cells > 1.3 ** 3 and p["normal"].cells / p["grossier"].cells > 1.3 ** 3
    del c["boundary"]["inlet"]["U"]                        # débit imposé à la place de la vitesse
    c["boundary"]["inlet"]["flow_rate"] = 20.0 * 3.14159265 * 0.005 ** 2
    assert A.hole_velocity(c) == pytest.approx(20.0)
    c["solver"]["wall_treatment"] = "wall_function"
    assert not A.propose_mesh(c).ok


def test_rotating_heat_is_flagged():
    """Chaleur turbulente en rotation : fausse contre les mesures de la NASA, à encadrer par deux calculs."""
    c = example("trou_radial_tournant_3d")
    s = steady(c, hole={"Cd": 1.0, "Cl": 0.0, "yplus_max": 2.0, "yplus_mean": 1.0, "heat_flux": -9.9e-3}, head_loss=231.2,
               dimension=3, n_cells=18192)
    f = by_rule(A.diagnose(c, s))["rotation"]
    assert f.state == A.WARN and "62 %" in f.why
    assert f.fix == {("physics", "model_options", "rotation_correction"): False}
    assert A.apply_values(c, f.fix)["physics"]["model_options"]["rotation_correction"] is False
    del c["rotation"]
    assert "rotation" not in by_rule(A.diagnose(c, s))
    r = A.study_record(c, s)
    assert r["values"]["perte de charge"] == 231.2 and r["dim"] == 3


def test_yplus_obtained_is_the_target(tmp_path):
    """Vrai calcul : canal établi, lois de paroi, u_τ exact (bilan de force)."""
    c = {"mesh": {"type": "rectangle", "x0": 0.0, "x1": 0.2, "y0": 0.0, "y1": 2.0, "nx": 2,
                  "ny": 48, "names": {"left": "g", "right": "d", "bottom": "bas",
                                      "top": "haut"}, "periodic": [["g", "d"]]},
         "physics": {"nu": 1 / 2000, "model": "sa", "body_force": [1.0, 0.0],
                     "reference_velocity": 20.0},
         "initial": {"U": [20.0, 0.0]}, "turbulence": {"viscosity_ratio": 50.0},
         "boundary": {"bas": {"type": "wall"}, "haut": {"type": "wall"}},
         "solver": {"wall_treatment": "wall_function", "max_iter": 4000, "tol": 1e-6},
         "output": {"vtk": False, "checkpoint": False}}
    p = A.propose_mesh(c)
    s = run_case(A.apply_proposal(c, p), out_dir=tmp_path, verbose=False, plot=False)
    assert s["converged"]
    assert s["bas"]["yplus_mean"] == pytest.approx(p.yplus_mean, rel=0.02)
    assert 45 < p.yplus_mean < 55


# ------------------------------------------------------------------ diagnostic
def steady(cfg, **kw):
    return {"mode": "steady", "converged": True, "iterations": 500, "n_cells": 6144,
            "reference_velocity": 1.0, "nu": 0.01, **kw}


def by_rule(findings):
    return {f.rule: f for f in findings}


def test_converged_but_unsteady_flow_is_flagged():
    """docs/depannage.md § 4 : cylindre Re = 100 stationnaire, « Convergé », C_d 17 % trop
    bas, sans aucun signal du solveur."""
    c = example("cylindre_re100_urans")
    assert "instationnaire" not in by_rule(A.diagnose(c, {**steady(c), "mode": "transient"}))
    c["solver"]["mode"] = "steady"
    f = A.diagnose(c, steady(c, cylinder={"Cd": 1.104, "Cl": 0.0}))
    assert f[0].rule == "instationnaire" and f[0].state == A.ERROR
    assert f[0].fix[("solver", "mode")] == "transient" and "100" in f[0].measured
    assert A.verdict(f)[0] == A.ERROR
    c["physics"]["reynolds"] = 40
    assert "instationnaire" not in by_rule(A.diagnose(c, steady(c)))


def test_yplus_out_of_range():
    """En parois résolues, le jugement est celui du solveur (report.yplus_warning) : pas deux avis contraires."""
    import numpy as np

    from microrans.fv2d.report import yplus_warning
    c = example("plaque_plane_loi_de_paroi")
    wall = {"plate": {"Cd": 0.00144, "Cl": 0.0, "yplus_max": 50.0, "yplus_mean": 40.0}}
    f = by_rule(A.diagnose(c, steady(c, **wall)))["yplus"]
    assert f.state == A.OK
    c["solver"]["wall_treatment"] = "resolved"
    one = np.ones(4)
    w = yplus_warning("sst", "plate", 50.0 * one, 1e-3 * one, one)
    f = by_rule(A.diagnose(c, steady(c, **wall, warnings=[w])))["yplus"]
    assert f.state == A.ERROR and f.fix == {("solver", "wall_treatment"): "wall_function"}
    c = example("naca0012_sa")                              # sous le seuil de SA (3.5) : rien à corriger
    wall = {"airfoil": {"Cd": 0.012, "Cl": 0.43, "yplus_max": 2.9, "yplus_mean": 1.0}}
    f = by_rule(A.diagnose(c, steady(c, **wall)))["yplus"]
    assert f.state == A.OK and not f.fix


def history(r):
    return [{"iteration": i + 1, "Ux": float(v), "p": float(v) / 2, "continuity": 1.0,
             "probe1_Ux": 5.0} for i, v in enumerate(r)]


def test_residual_trend():
    import numpy as np
    n = np.arange(600)
    falling = A.residual_trend(history(10 ** (-n / 200)), 1e-6)     # 0.5 décade / 100 it
    assert falling.state == "baisse"
    assert falling.decades_per_100 == pytest.approx(-0.5, rel=1e-3)
    assert falling.remaining == pytest.approx(601, abs=3)
    stuck = A.residual_trend(history(1e-3 * (1 + 0.5 * np.sin(n / 7))), 1e-6)
    assert stuck.state == "plateau" and stuck.remaining == np.inf
    assert A.residual_trend(history(10 ** (-n / 5000)), 1e-6).state == "lente"
    c = example("cylindre_re20")
    s = steady(c, converged=False)
    f = by_rule(A.diagnose(c, s, history(10 ** (-n / 200))))["convergence"]
    assert f.state == A.ERROR and "baissent encore" in f.title
    assert f.fix == {("solver", "max_iter"): 700}
    assert "ne baissent plus" in by_rule(A.diagnose(
        c, s, history(1e-3 * (1 + 0.5 * np.sin(n / 7)))))["convergence"].title


def test_domain_error_reproduces_the_measured_values():
    """README § 8 point 6b (NACA 0012 en O) et § 6 (cylindre Re = 20), avec et sans la correction du champ lointain (C59)."""
    for R, cd in ((15, 0.01229), (30, 0.01189), (100, 0.01159)):
        assert A.domain_error("profil", R, False) == pytest.approx(cd / 0.01146 - 1, abs=5e-3)
    for R, cd in ((15, 0.01145), (30, 0.01145), (100, 0.01146)):
        assert abs(cd / 0.01146 - 1) <= A.domain_error("profil", R) <= 0.0101
    for R, off, on in ((20, 2.0776, 2.0288), (40, 2.0349, 2.0113), (80, 2.0170, 2.0054)):
        assert A.domain_error("non profilé", R, False) == pytest.approx(off / 2.004 - 1, abs=1.5e-3)
        assert A.domain_error("non profilé", R) == pytest.approx(on / 2.002 - 1, abs=1.5e-3)
    c = example("naca0012_sa")
    assert A.farfield_corrected(c)
    assert by_rule(A.diagnose(c, steady({})))["domaine"].state == A.OK
    c["boundary"]["farfield"]["vortex"] = "none"
    f = by_rule(A.diagnose(c, steady({})))["domaine"]
    assert f.state == A.WARN and "30" in f.measured and f.go == "maillage.proposition"


def test_mesh_study_gives_the_gci_of_the_readme():
    """Cylindre Re = 20 : 2.0573 / 2.0374 / 2.0327 → ordre 2.08, extrapolé 2.0312, 0.09 %."""
    c = example("cylindre_re20")
    rec = []
    for n, cd in ((48, 2.0573), (96, 2.0374), (192, 2.0327)):
        d = copy.deepcopy(c)
        d["mesh"].update(n_around=n, n_radial=2 * n // 3)
        rec.append(A.study_record(d, steady(d, n_cells=2 * n * n // 3,
                                            cylinder={"Cd": cd, "Cl": 1e-9})))
        f = by_rule(A.diagnose(d, steady(d), records=rec))["gci"]
        assert f.state == (A.OK if n == 192 else A.WARN)
    assert "GCI 0.089 %" in f.measured and "2.0312" in f.measured
    c["physics"]["reynolds"] = 40                           # autre physique : rien à reprendre
    assert "0 maillage" in by_rule(A.diagnose(c, steady(c), records=rec))["gci"].measured


def test_mesh_study_order_above_the_scheme_is_not_reported_as_verified():
    """NACA 0012 SA, 3 finesses proposées (calculs réels, 2026-12-22) : ordre apparent 3.05,
    au-dessus de l'ordre 2 du schéma. Le GCI brut (0.54 %) est optimiste : borné à p = 2."""
    c = example("naca0012_sa")
    rec = []
    for n, cd, cl in ((2496, 0.015438, 0.42397), (9984, 0.012311, 0.43676),
                      (39936, 0.011934, 0.43702)):
        s = steady(c, n_cells=n, airfoil={"Cd": cd, "Cl": cl})
        rec.append(A.study_record(c, s))
    f = by_rule(A.diagnose(c, s, records=rec))["gci"]
    assert f.state == A.WARN and "3.05" in f.measured and "1.3 %" in f.measured
    assert "0.54 %" not in f.measured


def test_every_source_exists():
    """Une règle cite un passage réel de la documentation (« fichier § n »)."""
    text = (ROOT / "microrans" / "assistant.py").read_text(encoding="utf-8")
    found = set(re.findall(r"(README|docs/\w+\.md)(?: § (\d+))?", text))
    assert len(found) > 6
    for name, sec in found:
        doc = (ROOT / ("README.md" if name == "README" else name)).read_text(encoding="utf-8")
        assert not sec or re.search(rf"^##+ {sec}\.", doc, re.M), (name, sec)
