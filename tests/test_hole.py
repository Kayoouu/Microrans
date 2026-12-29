"""Trou rond et sa chambre d'entrée ([mesh] type = "hole"), avec et sans rotation : docs/repere_tournant.md § 3.15."""
import copy
import warnings

import numpy as np
import pytest

from microrans.cli import examples_dir
from microrans.fv2d.fmg import coarsen_config
from microrans.fv2d.solver import Settings, Solver2D
from microrans.fv2d.validate import case_dim, check_case
from microrans.mesh2d.builder import build_mesh, load_config
from microrans.mesh3d.hole import hole_cells, hole_mesh, hole_ratios

CASE = {"mesh": {"type": "hole", "diameter": 0.01, "length": 0.05, "n_side": 4, "n_radial": 4, "nz": 10,
                 "n_chamber": 5, "nz_chamber": 6},
        "physics": {"nu": 1e-4}, "rotation": {"rpm": 3000.0, "axis": [0.0, 1.0, 0.0], "center": [0.0, 0.0, -0.25]},
        "boundary": {"inlet": {"type": "inlet", "U": [0.0, 0.0, 0.1]}, "outlet": {"type": "outlet", "p_mean": 0.0},
                     "hole": {"type": "wall"}, "plate": {"type": "wall"}, "chamber": {"type": "wall"}}}


def _patch(m, name):
    p = next(p for p in m.patches if p.name == name)
    f = slice(p.start, p.start + p.size)
    return m.face_centers[f], m.Sf[f], m.magSf[f]


def test_geometry():
    d, L, Dc, H = 0.01, 0.06, 0.035, 0.015
    m = hole_mesh(d, L, Dc, H, n_side=10, n_radial=6, nz=12, n_chamber=7, nz_chamber=9, first_height=2e-4, first_dz=3e-4)
    k = 4 * 10                                                  # polygone à 40 côtés
    poly = 0.5 * k * np.sin(2 * np.pi / k)                      # aire d'un polygone de rayon 1
    a, A = poly * d ** 2 / 4, poly * Dc ** 2 / 4
    assert m.cell_volumes.sum() == pytest.approx(a * L + A * H, rel=1e-12)
    assert m.cell_volumes.min() > 0
    for name, area, z in (("inlet", A, -H), ("outlet", a, L), ("plate", A - a, 0.0)):
        c, S, mag = _patch(m, name)
        assert mag.sum() == pytest.approx(area, rel=1e-12) and np.abs(c[:, 2] - z).max() < 1e-15
        assert np.all(S[:, 2] * (1 if name != "inlet" else -1) > 0)      # normales sortantes
    for name, r, z0, z1 in (("hole", d / 2, 0.0, L), ("chamber", Dc / 2, -H, 0.0)):
        c, S, mag = _patch(m, name)
        assert mag.sum() == pytest.approx(2 * k * r * np.sin(np.pi / k) * (z1 - z0), rel=1e-12)
        assert np.all((c[:, 2] > z0) & (c[:, 2] < z1)) and np.all(np.sum(S[:, :2] * c[:, :2], axis=1) > 0)
    assert {p.name: p.type for p in m.patches} == {"inlet": "patch", "chamber": "wall", "plate": "wall",
                                                   "hole": "wall", "outlet": "patch"}
    q = m.quality()
    assert q["non_orthogonality_max_deg"] < 35 and q["skewness_max"] < 0.5 and not m.check()
    # première maille : paroi du trou et face percée
    c = m.cell_centers
    r = np.hypot(c[:, 0], c[:, 1])
    assert np.abs(c[:, 2]).min() == pytest.approx(1.5e-4, rel=1e-3)
    assert d / 2 - r[(r < d / 2) & (c[:, 2] > 0)].max() == pytest.approx(1e-4, abs=0.2e-4)


def test_case_file_and_checks():
    w = check_case(copy.deepcopy(CASE))
    assert len(w) == 1 and "beaucoup plus grande" in w[0] and case_dim(CASE) == 3      # maillage grossier exprès
    m = build_mesh(CASE)
    assert m.dim == 3 and m.n_cells == hole_cells(CASE["mesh"]) == 4 * (4 + 16) * 16 + 16 * 5 * 6
    assert hole_cells({}) == hole_mesh().n_cells
    c = coarsen_config(CASE, 1)["mesh"]
    assert (c["n_side"], c["n_radial"], c["nz"], c["nz_chamber"]) == (2, 2, 5, 3)
    assert c["first_height"] == pytest.approx(4e-4)             # défaut 0.01 / 50, doublé
    for key, val, text in (("chamber_diameter", 0.01, "plus grand que le trou"), ("n_side", 1, "n_side"),
                           ("length", -1.0, "length"), ("core", 1.2, "core"), ("extrude", {"nz": 2}, "déjà en 3D")):
        bad = copy.deepcopy(CASE)
        bad["mesh"][key] = val
        with pytest.raises(ValueError, match=text):
            check_case(bad)
    with pytest.raises(ValueError, match="chamber_diameter > diameter, 0 < core < 1 attendu"):
        hole_mesh(1.0, 10.0, 0.5, core=1.0)


def _run(N, n=5, **energy):
    """d = U = 1, Re = 200, paroi du trou chaude ; N = 2Ωd/U, axe y à 25 d de l'entrée."""
    m = hole_mesh(n_side=n, n_radial=n, nz=4 * n, n_chamber=3 * n // 2, nz_chamber=2 * n, first_height=0.25 / n)
    U = _patch(m, "outlet")[2].sum() / _patch(m, "inlet")[2].sum()
    s = Solver2D(m, 1.0 / 200, {"inlet": {"type": "inlet", "U": [0.0, 0.0, U], "T": 0.0}, "plate": {"type": "wall"},
                                "outlet": {"type": "outlet", "p_mean": 0.0}, "hole": {"type": "wall", "T": 1.0},
                                "chamber": {"type": "wall"}}, energy={"Pr": 0.7, **energy}, reference_velocity=1.0,
                 initial_U=(0.0, 0.0, U), body_force=(0.0, 0.0, 0.0), settings=Settings(tol=1e-4, max_iter=400),
                 rotation={"omega": [0.0, N / 2, 0.0], "center": [0.0, 0.0, -25.0]} if N else None)
    assert s.run_steady()
    sl = s.patch_slices["hole"]
    return s, np.abs(s.wall_heat_flux("hole")[1]) * s.fvm.magSb[sl], m.face_centers[m.n_internal:][sl]


def test_flow_against_axisymmetric_and_rotation():
    """Sans rotation : perte de pression et chaleur du même trou en axisymétrique (36 864 mailles, extrapolé :
    2.7927 et 0.57196). Avec : Coriolis −2Ω×U pousse l'écoulement vers −x, où la paroi échange plus."""
    s, q, _ = _run(0.0)
    ports, _ = s.port_report()
    assert ports["inlet"]["p"] - ports["outlet"]["p"] == pytest.approx(2.7927, rel=0.03)
    # bilan de chaleur : débit × (T sortie − T entrée) = chaleur prise à la paroi
    assert ports["outlet"]["flow_rate"] * ports["outlet"]["T"] == pytest.approx(q.sum(), rel=2e-3)
    assert q.sum() == pytest.approx(0.57196, rel=0.03)
    r, qr, x = _run(0.5)
    assert qr.sum() > 1.1 * q.sum()                             # la rotation mélange : plus de chaleur
    far = x[:, 2] > 2.0
    assert qr[far & (x[:, 0] < -0.3)].mean() > 2.0 * qr[far & (x[:, 0] > 0.3)].mean()
    f = r.forces()["hole"]["total"]
    assert f[0] < 0 and abs(f[1]) < 1e-3 * abs(f[0])            # symétrie par rapport au plan y = 0


def test_port_report_exact(tmp_path):
    """Entrées et sorties : écoulement uniforme U dans un canal radial glissant qui tourne, solution exacte
    p − ½Ω²r² = −2ΩU y (Coriolis) : perte de charge nulle, pression totale relevée de ½Ω²(x₂² − x₁²)."""
    from microrans.fv2d.report import summary_text
    from microrans.mesh2d.blocks import rectangle_mesh
    U, w = 2.0, 3.0
    m = rectangle_mesh(1.0, 2.0, -0.1, 0.1, 10, 4)
    b = {"left": {"type": "inlet", "U": [U, 0.0]}, "right": {"type": "outlet", "p_mean": 0.0},
         "top": {"type": "symmetry"}, "bottom": {"type": "symmetry"}}
    s = Solver2D(m, 1e-3, b, rotation={"omega": w}, reference_velocity=U, initial_U=(U, 0.0),
                 settings=Settings(tol=1e-10, max_iter=300))
    s.run_steady()
    ports, loss = s.port_report()
    assert set(ports) == {"left", "right"} and abs(loss) < 1e-6
    a, c = ports["left"], ports["right"]
    assert (a["flow_rate"], c["flow_rate"]) == (pytest.approx(-0.2 * U), pytest.approx(0.2 * U))
    assert c["p_total"] - a["p_total"] == pytest.approx(0.5 * w ** 2 * 3.0, abs=1e-6)
    assert a["p"] == pytest.approx(-0.5 * w ** 2 * 3.0, abs=1e-6)
    text = summary_text({"nu": 1e-3, "ports": ports, "head_loss": loss, "converged": True})
    assert "Entrées et sorties" in text and "p tot. − ½Ω²r²" in text and "T mélange" not in text
    # reprise : le profil de pression de la sortie p_mean est rétabli sans attendre une itération
    from microrans.fv2d.restart import load_checkpoint, save_checkpoint
    r = Solver2D(m, 1e-3, b, rotation={"omega": w}, reference_velocity=U, initial_U=(U, 0.0))
    save_checkpoint(s, tmp_path / "c.npz")
    load_checkpoint(r, tmp_path / "c.npz")
    out = s.patch_slices["right"]
    assert np.ptp(s.p_fixed[out]) > 1.0 and np.allclose(r.p_fixed[out], s.p_fixed[out], atol=1e-6)
    # rotation propre (axisymétrique) : rotation solide u_θ = ωr, p totale = p + ½U² + ½u_θ²
    m = rectangle_mesh(0.0, 1.0, 0.0, 0.5, 8, 16)
    b = {"left": {"type": "inlet", "U": [U, 0.0], "U_theta": "3*y"}, "right": {"type": "outlet"},
         "top": {"type": "symmetry"}, "bottom": {"type": "axis"}}
    s = Solver2D(m, 1e-3, b, axisymmetric=True, swirl=True, reference_velocity=U, initial_U=(U, 0.0))
    a = s.port_report()[0]["left"]
    assert a["flow_rate"] == pytest.approx(-U * np.pi * 0.25)
    assert a["p_total"] - a["p"] == pytest.approx(0.5 * U ** 2 + 0.25 * (w * 0.5) ** 2, rel=2e-3)
    # champ lointain : pas d'écoulement interne, pas de table
    b = {k: {"type": "farfield", "U": [U, 0.0]} for k in b}
    assert Solver2D(rectangle_mesh(1.0, 2.0, -0.1, 0.1, 10, 4), 1e-3, b, reference_velocity=U).port_report() is None


def test_example_outputs(tmp_path):
    """L'exemple fourni, sur un maillage minuscule : figure de température (absente de tous les cas thermiques
    incompressibles jusque-là) et phrase sur la rotation dans le résumé (avant : rotation = {'omega': ...})."""
    from microrans.fv2d.case import run_case
    from microrans.fv2d.report import summary_text
    c = load_config(examples_dir() / "trou_radial_tournant_3d.toml")
    c["mesh"].update(n_side=2, n_radial=4, nz=8, n_chamber=4, nz_chamber=6)
    c["solver"]["max_iter"] = 2
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = run_case(c, out_dir=tmp_path, verbose=False)
    assert (tmp_path / "T.png").exists() and (tmp_path / "U.png").exists()
    text = summary_text(s)
    assert "314.2 rad/s (3000 tr/min) autour de l'axe de direction (0, 1, 0) passant par (0, 0, -0.25)" in text
    assert "rotation =" not in text and "outlet" in text.split("Entrées et sorties")[1]


def test_uneven_cells_are_reported():
    """C72 : l'exemple avait des couronnes 1.7 fois plus larges de l'une à l'autre dans la chambre, sans message."""
    m = {"type": "hole", "diameter": 0.01, "length": 0.05, "chamber_diameter": 0.03, "n_side": 4, "n_radial": 6, "nz": 9,
         "n_chamber": 7, "nz_chamber": 5, "first_height": 1e-4, "first_dz": 3e-4}
    p = build_mesh({"mesh": m}).points
    x = np.unique(p[(np.abs(p[:, 1]) < 1e-12) & (p[:, 0] > 0.005 - 1e-9) & (p[:, 2] == 0.0), 0].round(12))
    z = np.unique(p[:, 2].round(12))
    built = {"n_chamber": np.diff(x), "nz": np.diff(z[z >= 0]), "nz_chamber": np.diff(z[z <= 0])[::-1]}
    got = hole_ratios(m)
    for k, d in built.items():
        assert got[k][0] == pytest.approx(d[1] / d[0], rel=1e-6), k
    for k, (q, n) in got.items():                               # nombre conseillé : rapport ramené à 1.3
        assert hole_ratios({**m, k: n})[k][0] <= 1.3 + 1e-9 < hole_ratios({**m, k: n - 1})[k][0], k

    def notes(**mesh):
        cfg = load_config(examples_dir() / "trou_radial_tournant_3d.toml")
        return [w for w in check_case({**cfg, "mesh": {**cfg["mesh"], **mesh}}) if "beaucoup plus grande" in w]
    assert not notes()
    w = notes(n_chamber=10)
    assert len(w) == 1 and "n_chamber = 10" in w[0] and "1.70 fois ; conseil : 17" in w[0] and "nz_chamber" not in w[0]
    assert "nz = 12" in notes(nz=12)[0]
    assert not [w for w in check_case({**CASE, "mesh": {"type": "hole"}}) if "beaucoup plus grande" in w]      # défauts
