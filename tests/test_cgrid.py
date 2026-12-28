"""Maillage structuré en C autour d'un profil (`[mesh] type = "cgrid"`)."""
import numpy as np
import pytest

from microrans.mesh2d.builder import build_mesh


def _cfg(**mesh):
    return {"mesh": {"type": "cgrid", "n_around": 64, "n_radial": 24, "n_wake": 12,
                     "farfield_radius": 15.0, "first_height": 1e-4, **mesh},
            "bodies": [{"type": "naca", "code": "0012", "name": "airfoil"}]}


def test_cgrid_topology_and_wake_cut():
    m = build_mesh(_cfg())
    assert m.n_cells == (64 + 2 * 12) * 24
    q = m.cell_nodes[:, :4]
    assert np.all(m.cell_nv == 4) and len(np.unique(q)) == len(m.points)
    names = {p.name: p.type for p in m.patches}
    assert names == {"airfoil": "wall", "farfield": "patch"}
    sizes = {p.name: p.size for p in m.patches}
    assert sizes["airfoil"] == 64
    assert sizes["farfield"] == (64 + 2 * 12) + 2 * 24      # bord en C + deux sorties
    # la coupure de sillage (y = 0, x > 1) est faite de faces internes, pas de frontières
    fc = m.face_centers
    cut = (np.abs(fc[:, 1]) < 1e-12) & (fc[:, 0] > 1.0)
    assert cut.sum() == 12 and np.all(np.flatnonzero(cut) < m.n_internal)
    # 1re maille : first_height à la paroi (centre à mi-hauteur)
    from microrans.mesh2d.cgrid import c_grid  # noqa: F401  (module du maillage en C)
    assert m.wall_distance[m.owner[m.patch("airfoil").faces]].min() == pytest.approx(
        0.5e-4, rel=0.05)


def test_cgrid_cells_valid_with_incidence_and_camber():
    for body in ({"type": "naca", "code": "0012", "incidence": 10.0,
                  "rotation_center": [0.25, 0.0], "name": "airfoil"},
                 {"type": "naca", "code": "4412", "trailing_edge": "sharp", "name": "airfoil"}):
        cfg = _cfg()
        cfg["bodies"] = [body]
        m = build_mesh(cfg)
        assert np.all(m.cell_volumes > 0)
        assert m.quality()["non_orthogonality_max_deg"] < 80


def test_cgrid_refuses_blunt_trailing_edge_and_two_bodies():
    cfg = _cfg()
    cfg["bodies"][0]["trailing_edge"] = "open"
    with pytest.raises(ValueError, match="bord de fuite"):
        build_mesh(cfg)
    cfg = _cfg()
    cfg["bodies"] = [{"type": "circle", "center": [0, 0], "radius": 0.5, "name": "c"}]
    with pytest.raises(ValueError, match="bord de fuite"):
        build_mesh(cfg)
    cfg = _cfg()
    cfg["bodies"].append({"type": "circle", "center": [3, 0], "radius": 0.5, "name": "c"})
    with pytest.raises(ValueError, match="exactement un"):
        build_mesh(cfg)


def test_cgrid_keys_validated_and_coarsened():
    from microrans.fv2d.fmg import coarsen_config
    from microrans.fv2d.validate import check_case
    cfg = _cfg(wake_length=20.0)
    cfg.update({"physics": {"reynolds": 1e5, "model": "laminar"},
                "boundary": {"airfoil": {"type": "wall"},
                             "farfield": {"type": "farfield", "U": [1.0, 0.0]}}})
    assert check_case(cfg) == []
    bad = {**cfg, "mesh": {**cfg["mesh"], "n_wake": 0}}
    with pytest.raises(ValueError, match="n_wake"):
        check_case(bad)
    c = coarsen_config(cfg, 1)["mesh"]
    assert (c["n_around"], c["n_radial"], c["n_wake"], c["first_height"]) == (32, 12, 6, 2e-4)


def test_cgrid_troubleshooting_quotes_real_messages():
    """docs/depannage.md cite les vrais messages du maillage en C."""
    from pathlib import Path

    from microrans.fv2d.validate import check_case
    doc = (Path(__file__).resolve().parents[1] / "docs" / "depannage.md").read_text(
        encoding="utf-8")
    cfg = _cfg()
    cfg["bodies"][0]["trailing_edge"] = "open"
    with pytest.raises(ValueError) as blunt:
        build_mesh(cfg)
    two = _cfg()
    two["bodies"].append({"type": "circle", "center": [3, 0], "radius": 0.5, "name": "c"})
    two.update({"physics": {"reynolds": 1e5}, "boundary": {"airfoil": {"type": "wall"}}})
    with pytest.raises(ValueError) as many:
        check_case(two)
    for quote, msg in (("Maillage en C : pas de bord de fuite pointu", str(blunt.value)),
                       ("le maillage en C entoure exactement un profil", str(many.value))):
        assert f"| `{quote}`" in doc and quote in msg


def test_cgrid_with_segregated_solver_warns():
    """SIMPLEC converge très lentement sur un maillage en C : le dire avant le calcul (avant :
    « NON CONVERGÉ » après 3 min, sans conseil)."""
    import copy

    from microrans.cli import examples_dir
    from microrans.fv2d.validate import check_case
    from microrans.mesh2d.builder import load_config
    c = copy.deepcopy(load_config(examples_dir() / "naca0012_sa.toml"))
    c["mesh"].update(type="cgrid", n_wake=16)
    assert check_case(c) == []                                   # "auto" : couplé
    c["solver"]["algorithm"] = "SIMPLEC"
    assert any('algorithm = "coupled"' in w for w in check_case(c))
    c["solver"]["algorithm"] = "coupled"
    assert check_case(c) == []


def test_cgrid_turbulence_converges(tmp_path):
    """Maillage en C : la turbulence ne convergeait pas (ν̃ bloquée vers 1e-4, efforts qui
    oscillent de 0.1 %, « NON CONVERGÉ » après 10 000 itérations), avec SIMPLEC comme avec le
    couplé. Cause (2026-12-22) : sous-relaxation implicite ∝ a_P, soit un pas de pseudo-temps
    ∝ Δy² dans les mailles de 4e-5 du sillage. Relaxation bornée localement
    (relax_turb_cfl) : résidus à 1e-8 en une soixantaine d'itérations."""
    import copy

    from microrans.cli import examples_dir
    from microrans.fv2d.case import run_case
    from microrans.mesh2d.builder import load_config
    c = copy.deepcopy(load_config(examples_dir() / "naca0012_sa.toml"))
    c["mesh"].update(type="cgrid", n_around=64, n_radial=32, first_height=4e-5, n_wake=16)
    c["solver"].pop("monitor_tol", None)
    c["solver"].update(algorithm="coupled", max_iter=150, tol=1e-8)
    s = run_case(c, out_dir=tmp_path, verbose=False, plot=False)
    assert s["converged"] and s["iterations"] < 120, s["iterations"]
    # C60 (points selon la courbure) ; C59 : 0.43613 et 0.012282 ; C55 : 0.42945 et 0.012762 ;
    # maillage fin : 0.4305 et 0.01145. C66 (ν_t aux faces) : avant, 0.43339 et 0.011614 ; première
    # maille 8 fois plus fine : 0.4350 et 0.01111 (avant : 0.4348 et 0.01114)
    assert s["airfoil"]["Cl"] == pytest.approx(0.43481, abs=2e-4)
    assert s["airfoil"]["Cd"] == pytest.approx(0.011265, abs=2e-5)


def test_coupled_converges_with_a_far_boundary(tmp_path):
    """C38 : champ lointain à 100 cordes. Sans la part de la source explicite dans la borne de
    relaxation (SOURCE_RATE), ν̃ s'emballe derrière le bord de fuite : divergence à la 20e
    itération (128 mailles : 28e, 11e à 300 cordes, 20e à α = 14°)."""
    import copy

    from microrans.cli import examples_dir
    from microrans.fv2d.case import run_case
    from microrans.mesh2d.builder import load_config
    c = copy.deepcopy(load_config(examples_dir() / "naca0012_sa.toml"))
    c["mesh"].update(type="cgrid", n_around=96, n_radial=50, n_wake=24, farfield_radius=100.0,
                     first_height=2e-5 * 128 / 96)
    c["solver"].pop("monitor_tol", None)
    c["solver"].update(algorithm="coupled", max_iter=150, tol=1e-7)
    s = run_case(c, out_dir=tmp_path, verbose=False, plot=False)
    assert s["converged"] and s["iterations"] < 100, s["iterations"]
    assert s["airfoil"]["Cl"] == pytest.approx(0.43209, abs=2e-4)     # C59 : 0.43656 ; C65 : 0.43154
