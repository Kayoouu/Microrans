"""Démarrage multigrille, sondes, profils, moyennes temporelles."""
import copy
import csv

import numpy as np
import pytest

from microrans.fv2d import Settings, Solver2D
from microrans.fv2d.case import run_case
from microrans.fv2d.fmg import coarsen_config
from microrans.fv2d.sampling import Sampler, line_points, locate, parse_points
from microrans.mesh2d import Circle, Rectangle, channel_mesh, triangulate


def _cavity(n=32, **output):
    return {"mesh": {"type": "rectangle", "x0": 0.0, "x1": 1.0, "y0": 0.0, "y1": 1.0,
                     "nx": n, "ny": n,
                     "names": {"left": "walls", "right": "walls", "bottom": "walls",
                               "top": "lid"}},
            "physics": {"nu": 0.01, "reference_velocity": 1.0},
            "boundary": {"lid": {"type": "wall", "U": [1.0, 0.0]}, "walls": {"type": "wall"}},
            "solver": {"max_iter": 3000, "tol": 1e-6},
            "output": {"vtk": False, "plots": False, **output}}


def test_coarsen_config():
    c = coarsen_config(_cavity(64), 2)
    assert (c["mesh"]["nx"], c["mesh"]["ny"]) == (16, 16)
    og = {"mesh": {"type": "ogrid", "n_around": 130, "n_radial": 64, "first_height": 1e-3}}
    c = coarsen_config(og, 1)["mesh"]
    assert c["n_around"] % 2 == 0 and c["n_radial"] == 32 and c["first_height"] == 2e-3
    hy = {"mesh": {"type": "hybrid", "h_max": 1.0, "h_surface": 0.05,
                   "layers": {"n": 12, "first_height": 1e-4}}}
    c = coarsen_config(hy, 1)["mesh"]
    assert c["h_max"] == 2.0 and c["layers"]["n"] == 6 and c["layers"]["first_height"] == 2e-4
    bl = {"mesh": {"type": "blocks", "blocks": [{"cells": [40, 21]}]}}
    assert coarsen_config(bl, 1)["mesh"]["blocks"][0]["cells"] == [20, 10]
    assert coarsen_config({"mesh": {"type": "file", "path": "x.msh"}}, 1) is None


def test_fmg_same_solution_fewer_fine_iterations(tmp_path):
    cfg = _cavity(64)
    cfg["solver"]["algorithm"] = "SIMPLEC"          # couplé : 15 itérations, rien à gagner
    ref = run_case(cfg, out_dir=tmp_path / "a", verbose=False, plot=False)
    cfg["solver"]["fmg_levels"] = 2
    s = run_case(cfg, out_dir=tmp_path / "b", verbose=False, plot=False)
    assert [lv["n_cells"] for lv in s["fmg"]["levels"]] == [256, 1024]
    assert s["restart"]["mode"] == "interpolé"
    assert s["iterations"] < 0.7 * ref["iterations"]
    assert s["lid"]["Cd"] == pytest.approx(ref["lid"]["Cd"], rel=1e-4)


def test_locate_matches_matplotlib_on_triangles():
    from matplotlib.path import Path
    m = triangulate(Rectangle(0, 0, 2, 1) - Circle((1.0, 0.5), 0.25), 0.15, max_iter=80)
    rng = np.random.default_rng(0)
    pts = rng.uniform([0, 0], [2, 1], size=(300, 2))
    cell = locate(m, pts)
    inside_body = np.hypot(pts[:, 0] - 1.0, pts[:, 1] - 0.5) < 0.24
    assert np.all(cell[inside_body] == -1)
    for p, c in zip(pts[cell >= 0], cell[cell >= 0]):
        poly = m.points[m.cell_nodes[c, :m.cell_nv[c]]]
        assert Path(poly).contains_point(p, radius=1e-9) or Path(poly).contains_point(
            p, radius=-1e-9)


def test_locate_on_stretched_mesh_finds_every_interior_point():
    """Mailles allongées, colonnes de largeurs différentes : près du bord d'une colonne
    large, les 12 centres les plus proches sont tous dans la colonne étroite voisine. Avant :
    ces points intérieurs étaient déclarés hors du domaine (NaN dans les profils : 123 points
    sur 400 à x = −0.1667 pour plaque_plane_sa)."""
    from microrans.mesh2d import Mesh2D
    x, y = np.array([0.0, 1.0, 2.5, 3.5]), np.linspace(0.0, 0.1, 101)
    n = lambda i, j: i * 101 + j                                         # noqa: E731
    with pytest.warns(UserWarning, match="sans patch"):
        m = Mesh2D(np.array([[a, b] for a in x for b in y]),
                   [[n(i, j), n(i + 1, j), n(i + 1, j + 1), n(i, j + 1)]
                    for i in range(3) for j in range(100)])
    rng = np.random.default_rng(0)
    X = rng.uniform([0.0, 0.0], [3.5, 0.1], (2000, 2))
    c = locate(m, X)
    assert np.all(c >= 0)
    assert np.all(np.abs(X - m.cell_centers[c])[:, 1] <= 0.5e-3 + 1e-12)
    assert np.array_equal(np.searchsorted(x, X[:, 0]), np.searchsorted(x, m.cell_centers[c, 0]))
    assert np.all(locate(m, X + [0.0, 0.2]) == -1) and np.all(locate(m, X - [4.0, 0.0]) == -1)


def test_points_on_faces_and_vertices_average_all_containing_cells():
    """Point sur une face ou un sommet : moyenne des reconstructions de toutes les cellules
    qui le contiennent. Avant : celle d'une seule cellule, choisie par l'arrondi."""
    m = triangulate(Rectangle(0, 0, 1, 1), 0.2, max_iter=80)
    s = Solver2D(m, 0.1, {p.name: {"type": "wall"} for p in m.patches})
    C, ni = m.cell_centers, m.n_internal
    s.p = np.sin(3 * C[:, 0]) * np.cos(2 * C[:, 1])
    g = s.fvm.grad(s.p, s.boundary_p(s.p))

    def rec(c, x):
        return s.p[c] + np.sum(g[c] * (x - C[c]), axis=-1)
    X = m.face_centers[:ni]
    both = rec(m.owner[:ni], X), rec(m.neighbour, X)
    assert np.max(np.abs(both[0] - both[1])) > 1e-3                      # le choix compte
    v = Sampler(s, X).sample(["p"])["p"]
    assert np.allclose(v, 0.5 * (both[0] + both[1]), rtol=0, atol=1e-14)
    ex = [np.mean([rec(c, x) for c in range(m.n_cells) if i in m.cell_nodes[c, :m.cell_nv[c]]])
          for i, x in enumerate(m.points)]
    assert np.allclose(Sampler(s, m.points).sample(["p"])["p"], ex, rtol=0, atol=1e-14)
    # à l'intérieur d'une cellule : valeur de cette cellule, sans changement
    assert np.array_equal(Sampler(s, C).sample(["p"])["p"], s.p)


def _filter(nx=80, ny=12):
    return {"mesh": {"type": "rectangle", "x0": 0.0, "x1": 8.0, "y0": 0.0, "y1": 1.0,
                     "nx": nx, "ny": ny, "names": {"left": "inlet", "right": "outlet",
                                                   "bottom": "wall", "top": "wall"}},
            "physics": {"nu": 0.01, "reference_velocity": 1.0},
            "porous": [{"region": "rectangle", "x0": 3.0, "x1": 4.0, "y0": 0.0, "y1": 1.0,
                        "darcy": 1000.0, "forchheimer": 10.0}],
            "boundary": {"inlet": {"type": "inlet", "flow_rate": 1.0, "profile": "parabolic"},
                         "outlet": {"type": "outlet"}, "wall": {"type": "wall"}},
            "solver": {"max_iter": 2000, "tol": 1e-9},
            "output": {"vtk": False, "plots": False}}


def test_profiles_of_a_symmetric_flow_are_symmetric(tmp_path):
    """Filtre poreux, écoulement symétrique par rapport à y = 0.5 (vérifié aux centres des
    cellules) et ligne posée sur des faces : U_y = 0 sur l'axe (avant : 5.4e-3 |U|max, signe
    au hasard) et profil symétrique à l'entrée du filtre x = 3 (avant : écart de 0.25 entre
    U_x(y) et U_x(1 − y))."""
    _, S = run_case(_filter(), out_dir=tmp_path, verbose=False, plot=False, return_solver=True)
    C = S.mesh.cell_centers
    j = locate(S.mesh, np.column_stack([C[:, 0], 1.0 - C[:, 1]]))
    assert np.max(np.abs(S.U[:, 1] + S.U[j, 1])) < 1e-7
    axis = Sampler(S, line_points((0.0, 0.5), (8.0, 0.5), 200)[1]).sample(["Uy"])["Uy"]
    assert np.max(np.abs(axis)) < 1e-7
    v = Sampler(S, line_points((3.0, 0.0), (3.0, 1.0), 200)[1]).sample(["Ux", "Uy", "p"])
    assert np.max(np.abs(v["Ux"] - v["Ux"][::-1])) < 1e-6
    assert np.max(np.abs(v["Uy"] + v["Uy"][::-1])) < 1e-6
    assert np.max(np.abs(v["p"] - v["p"][::-1])) < 1e-6


def test_radial_velocity_is_zero_on_the_axis():
    """Axe de révolution (et plan de symétrie) : la vitesse normale est nulle. Avant :
    reste de la reconstruction linéaire (3e-4 pour eolienne_disque_actuateur)."""
    m = channel_mesh(2.0, 1.0, 8, 6)
    s = Solver2D(m, 0.1, {"bottom": {"type": "axis"}, "top": {"type": "symmetry"}},
                 axisymmetric=True, body_force=(1.0, 0.0))
    x, r = m.cell_centers.T
    s.U = np.column_stack([1.0 + r ** 2, r * (1 - r) * (x ** 2 - 1.0)])
    _, pts = line_points((0.0, 0.0), (2.0, 0.0), 50)
    for y in (0.0, 1.0):
        v = Sampler(s, pts + [0.0, y]).sample(["Ux", "Uy", "U_mag"])
        assert np.all(v["Uy"] == 0.0) and np.array_equal(v["U_mag"], np.abs(v["Ux"]))
    # à l'intérieur : composante radiale conservée
    assert np.max(np.abs(Sampler(s, pts + [0.0, 0.4]).sample(["Uy"])["Uy"])) > 0.1


def test_line_profile_poiseuille_and_wall_values():
    """Reconstruction φ_P + ∇φ·d : profil parabolique à 0.8 % près avec 16 mailles (erreur
    d'une reconstruction linéaire dans la maille), valeurs de paroi ≈ 0 ; points hors
    domaine = NaN."""
    m = channel_mesh(1.0, 2.0, 2, 16)
    s = Solver2D(m, 0.1, {"bottom": {"type": "wall"}, "top": {"type": "wall"}},
                 body_force=(1.0, 0.0), settings=Settings(relax_U=1.0))
    s.run_steady(max_iter=200, tol=1e-10)
    _, pts = line_points((0.5, 0.0), (0.5, 2.0), 41)
    v = Sampler(s, pts).sample(["Ux", "p"])
    y = pts[:, 1]
    ex = y * (2 - y) / 0.2
    assert np.max(np.abs(v["Ux"] - ex)) < 1e-2 * ex.max()
    assert abs(v["Ux"][0]) < 1e-2 * ex.max() and abs(v["Ux"][-1]) < 1e-2 * ex.max()
    assert np.isnan(Sampler(s, [[0.5, 3.0]]).sample(["Ux"])["Ux"][0])


def test_probes_and_lines_in_case_outputs(tmp_path):
    cfg = _cavity(24, probes="0.5 0.5; 5 5",
                  lines=[{"name": "v", "start": [0.5, 0.0], "end": [0.5, 1.0], "n": 50}])
    cfg["output"]["plots"] = True
    s = run_case(cfg, out_dir=tmp_path, verbose=False, plot=True)
    assert np.isfinite(s["probes"][0]["Ux"]) and np.isnan(s["probes"][1]["Ux"])
    with open(tmp_path / "history.csv", encoding="utf-8") as fh:
        row = list(csv.DictReader(fh))[-1]
    assert float(row["probe1_Ux"]) == pytest.approx(s["probes"][0]["Ux"], rel=1e-6)
    d = np.genfromtxt(tmp_path / "line_v.csv", delimiter=",", names=True)
    assert len(d) == 50 and d["Ux"][-1] == pytest.approx(1.0, abs=0.02)
    assert (tmp_path / "line_v.png").exists()
    assert parse_points("1, 2; 3 4").tolist() == [[1, 2], [3, 4]]
    import json                                    # résumé écrit après sondes et profils
    saved = json.loads((tmp_path / "summary.json").read_text(encoding="utf-8"))
    assert "probes" in saved and "lines" in saved


def test_time_averages_and_exact_restart(tmp_path):
    cfg = _cavity(16, average_from=0.5, checkpoint_minutes=0)
    cfg["solver"].update(mode="transient", dt=0.05, t_end=2.0)
    _, a = run_case(copy.deepcopy(cfg), out_dir=tmp_path / "a", verbose=False, plot=False,
                    return_solver=True)
    c1 = copy.deepcopy(cfg)
    c1["solver"]["t_end"] = 1.2
    run_case(c1, out_dir=tmp_path / "b", verbose=False, plot=False)
    c2 = copy.deepcopy(cfg)
    c2["initial"] = {"restart": str(tmp_path / "b" / "checkpoint.npz")}
    _, b = run_case(c2, out_dir=tmp_path / "c", verbose=False, plot=False, return_solver=True)
    ma, mb = a.mean_fields(), b.mean_fields()
    assert a.averager.weight == pytest.approx(1.5)
    assert set(ma) == {"Ux_mean", "Ux_rms", "Uy_mean", "Uy_rms", "p_mean", "p_rms"}
    for k in ma:
        assert np.array_equal(ma[k], mb[k])
    # démarrage de la cavité : le champ évolue, donc les fluctuations ne sont pas nulles
    assert ma["Ux_rms"].max() > 1e-3


def test_animation_gif(tmp_path):
    from PIL import Image
    cfg = _cavity(12, animate="vorticity", animate_every=2)
    cfg["solver"].update(mode="transient", dt=0.05, t_end=0.5)
    s = run_case(cfg, out_dir=tmp_path, verbose=False, plot=False)
    with Image.open(s["animation"]) as im:
        assert im.n_frames == 5                      # pas 2, 4, 6, 8, 10
    cfg["output"]["animate"] = "inconnue"
    with pytest.raises(ValueError, match="grandeur inconnue"):
        run_case(cfg, out_dir=tmp_path / "b", verbose=False, plot=False)


def test_summary_is_strict_json_when_strouhal_undefined(tmp_path):
    """Audit M8 : calcul instationnaire trop court -> "strouhal": NaN dans summary.json
    (JSON invalide pour d'autres outils). Attendu : null."""
    import json
    from microrans.tomlio import loads as toml_loads
    from pathlib import Path

    from microrans.fv2d.case import run_case
    ex = Path(__file__).resolve().parent.parent / "microrans" / "examples" / "cavite_re100.toml"
    cfg = toml_loads(ex.read_text(encoding="utf-8"))
    cfg["mesh"].update(nx=6, ny=6)
    cfg["solver"].update(mode="transient", dt=0.01, t_end=0.05)
    cfg["output"] = {"plots": False, "vtk": False}
    run_case(cfg, out_dir=tmp_path, verbose=False, plot=False)

    def refuse(c):
        raise ValueError(f"constante non standard {c}")
    s = json.loads((tmp_path / "summary.json").read_text(encoding="utf-8"),
                   parse_constant=refuse)
    assert s["lid"]["strouhal"] is None and s["lid"]["periods_used"] == 0


def test_unknown_force_patch_refused_before_iterations(tmp_path):
    """C14 (audit 2) : une frontière absente de [output] forces faisait échouer le calcul
    à la fin, par une « erreur interne », après tout le temps de calcul."""
    cfg = _cavity(8, forces=["couvercle"])
    with pytest.raises(ValueError, match=r"inconnue\(s\) : couvercle ; frontières du "
                                         r"maillage : .*lid"):
        run_case(cfg, out_dir=tmp_path, verbose=False, plot=False)
    assert not (tmp_path / "history.csv").exists()


def test_interpolation_from_single_layer_3d_source():
    """C23 (audit 2 approfondi) : source 3D d'une seule couche (niveau grossier du
    multigrille d'un cas extrudé sur 2 couches) : la triangulation 3D de points coplanaires
    échouait (erreur de Qhull). La direction sans étendue est écartée : interpolation dans
    le plan, exacte pour un champ linéaire en x, y."""
    from microrans.fv2d.restart import _interpolator
    g = np.linspace(0.0, 1.0, 6)
    X, Y = np.meshgrid(g, g)
    src = np.column_stack([X.ravel(), Y.ravel(), np.full(X.size, 0.25)])
    dst = np.array([[0.31, 0.47, 0.1], [0.72, 0.15, 0.4], [0.5, 0.5, 0.25]])
    f = _interpolator(src, dst)
    v = 2.0 * src[:, 0] - 3.0 * src[:, 1] + 1.0
    assert np.allclose(f(v), 2.0 * dst[:, 0] - 3.0 * dst[:, 1] + 1.0, atol=1e-12)


def test_fmg_on_two_layer_extrusion(tmp_path):
    """C23 : démarrage multigrille d'un cas extrudé sur 2 couches (niveau grossier : 1
    couche) ; avant : erreur de Qhull à l'interpolation."""
    cfg = _cavity(16, plots=False)
    cfg["mesh"]["extrude"] = {"z1": 0.2, "nz": 2,
                              "patch_types": {"back": "symmetry", "front": "symmetry"}}
    cfg["boundary"].update(back={"type": "symmetry"}, front={"type": "symmetry"})
    cfg["boundary"]["lid"]["U"] = [1.0, 0.0, 0.0]
    cfg["solver"].update(fmg_levels=1, max_iter=50)
    s = run_case(cfg, out_dir=tmp_path, verbose=False, plot=False)
    assert s["fmg"]["levels"][0]["n_cells"] == 64 and s["dimension"] == 3
