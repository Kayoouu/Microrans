"""C61 : instationnaire implicite stable à grand ν Δt/h² (mailles fines de paroi) et à grand Courant,
même limite que le calcul stationnaire ; oscillations d'un pas à l'autre signalées."""
import copy

import numpy as np
import pytest

from microrans.cli import examples_dir
from microrans.fv2d.case import run_case
from microrans.fv2d.solver import Settings, Solver2D
from microrans.mesh2d import rectangle_mesh
from microrans.mesh2d.builder import load_config

WALL = {"type": "wall"}


def _stirred_cavity(n, grading, nu, **st):
    """Cavité brassée par une force tournante constante, mailles serrées dans un coin."""
    m = rectangle_mesh(0, 1, 0, 1, n, n, grading=(grading, grading))
    s = Solver2D(m, nu, {p.name: WALL for p in m.patches}, reference_velocity=1.0,
                 settings=Settings(**st))

    def force(face=False):
        x, y = (m.face_centers[:m.n_internal] if face else m.cell_centers).T
        return 2.0 * np.column_stack([np.sin(np.pi * x) ** 2 * np.sin(2 * np.pi * y),
                                      -np.sin(2 * np.pi * x) * np.sin(np.pi * y) ** 2])
    s.cell_force, s._has_force = force, lambda: True
    return s


@pytest.mark.parametrize("scheme", ["euler", "backward", "crankNicolson"])
@pytest.mark.parametrize("n_outer", [1, 2])
def test_thin_wall_cells_reach_the_steady_solution(scheme, n_outer):
    """ν Δt/h² = 660 dans le coin. Avant C61 (p' avec le coefficient V/a_P) : |U| × 10⁴ ou
    divergence, dès les premiers pas ; avec la seule projection incrémentale, sans terme
    rotationnel, la pression de paroi est encore fausse après 40 pas."""
    ref = _stirred_cavity(24, 8.0, 0.1)
    assert ref.run_steady(max_iter=500, tol=1e-9)
    s = _stirred_cavity(24, 8.0, 0.1, time_scheme=scheme, n_outer=n_outer)
    s.run_transient(1.0, 40.0)
    assert np.max(np.abs(s.U - ref.U)) < 1e-3 * np.max(np.abs(ref.U))
    dp = (s.p - s.p.mean()) - (ref.p - ref.p.mean())
    assert np.max(np.abs(dp)) < 5e-3 * np.ptp(ref.p)
    assert not s.oscillates()


def _cylinder(**solver):
    c = copy.deepcopy(load_config(examples_dir() / "cylindre_re20.toml"))
    c["mesh"].update(n_around=48, n_radial=32)
    for k in ("monitor_tol", "max_iter", "tol"):
        c["solver"].pop(k, None)
    c["solver"].update(solver)
    c["output"] = {"forces": ["cylinder"], "vtk": False, "checkpoint": False}
    return c


@pytest.mark.parametrize("scheme", ["backward", "crankNicolson"])
def test_cylinder_drag_at_large_time_step(tmp_path, scheme):
    """Cylindre Re = 20, Δt = 1 (Courant ≈ 15) : même C_d qu'en stationnaire. Avant C61 : 12 en
    BDF2 (96 × 64, Δt = 0.5), divergence en Crank-Nicolson."""
    ref = run_case(_cylinder(max_iter=500), out_dir=tmp_path / "s", verbose=False, plot=False)
    s = run_case(_cylinder(mode="transient", time_scheme=scheme, dt=1.0, t_end=100.0, n_outer=1),
                 out_dir=tmp_path / "t", verbose=False, plot=False)
    assert s["cylinder"]["Cd"] == pytest.approx(ref["cylinder"]["Cd"], rel=5e-3)
    assert not s.get("warnings")


def _hybrid():
    return {"mesh": {"type": "hybrid", "h_max": 2.0, "h_surface": 0.12, "growth": 0.4,
                     "layers": {"n": 8, "first_height": 0.01, "ratio": 1.2}},
            "domain": {"type": "rectangle", "x0": -4.0, "x1": 8.0, "y0": -4.0, "y1": 4.0,
                       "names": {"left": "in", "right": "out", "bottom": "bas", "top": "haut"}},
            "bodies": [{"type": "circle", "center": [0.0, 0.0], "radius": 0.5, "name": "cyl"}],
            "physics": {"reynolds": 20, "reference_velocity": 1.0, "reference_length": 1.0},
            "initial": {"U": [1.0, 0.0]},
            "boundary": {"cyl": WALL, "in": {"type": "inlet", "U": [1.0, 0.0]},
                         "out": {"type": "outlet"}, "bas": {"type": "symmetry"},
                         "haut": {"type": "symmetry"}},
            "solver": {"mode": "transient", "time_scheme": "crankNicolson",
                       "dt": 0.1, "t_end": 10.0, "n_outer": 1},
            "output": {"forces": ["cyl"], "vtk": False, "checkpoint": False}}


def test_crank_nicolson_on_non_orthogonal_mesh(tmp_path):
    """Maillage hybride : θ = 0.5 amplifie la correction non orthogonale explicite. θ automatique :
    stable, même C_d qu'en BDF2."""
    c = _hybrid()
    s = run_case(c, out_dir=tmp_path / "a", verbose=False, plot=False)
    c["solver"].update(time_scheme="backward")
    ref = run_case(c, out_dir=tmp_path / "b", verbose=False, plot=False)
    assert s["cyl"]["Cd"] == pytest.approx(ref["cyl"]["Cd"], rel=5e-3)
    assert not s.get("warnings") and not ref.get("warnings")


def test_step_to_step_oscillations_are_reported(tmp_path):
    """Crank-Nicolson pur à Courant ≈ 15 : efforts absurdes, sans arrêt ni message avant C61."""
    c = _cylinder(mode="transient", time_scheme="crankNicolson", cn_theta=0.5, dt=1.0,
                  t_end=100.0, n_outer=1)
    with pytest.warns(UserWarning, match="change de sens à chaque pas"):
        s = run_case(c, out_dir=tmp_path, verbose=False, plot=False)
    assert any("change de sens à chaque pas" in w for w in s["warnings"])


@pytest.mark.parametrize("kappa", [1 / 3, 0.0, -1.0])
def test_automatic_weight_follows_the_stability_analysis(kappa):
    """θ automatique : aucune onde amplifiée, 1 à 3 itérations externes, tout ν Δt/h² ; pas plus de
    0.07 au-dessus du nécessaire (κ ≥ 0). Première version de C61, « 0.5 jusqu'à Courant 2 » :
    cylindre 192 × 128 à Courant 1.85, C_d ± 0.5 après t = 5."""
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "audit"))
    import c25_stabilite_theta as c25
    for courant in (0.8, 1.25, 1.85, 3.0, 8.0, 40.0):
        th = c25.solver_theta(courant, kappa)
        def worst(theta):
            return max(c25.growth(courant, kappa, no, d, theta=theta, n=61)
                       for no in (1, 2, 3) for d in (0.0, 1.0, 100.0))
        assert worst(th) < 1e-9
        assert th == 0.5 or kappa < 0 or worst(th - 0.07) > 0 or th - 0.07 < 0.5


def test_automatic_scheme_avoids_crank_nicolson_at_large_courant():
    m = rectangle_mesh(0, 1, 0, 1, 32, 32)
    for dt, name in ((0.06, "crankNicolson"), (0.5, "backward")):       # Courant ≈ 1.9 et 16
        s = Solver2D(m, 0.02, {p.name: WALL if p.name != "top" else {"type": "wall", "U": [1.0, 0.0]}
                               for p in m.patches}, initial_U=(1.0, 0.0),
                     settings=Settings(time_scheme="auto"))
        assert s.auto_time_scheme(dt) == name


@pytest.mark.parametrize("stop", [0.25, 1.5])
def test_exact_restart_keeps_the_automatic_scheme(tmp_path, stop):
    """time_scheme = "auto" choisi au départ (fluide au repos : Crank-Nicolson), Courant de 6
    ensuite : sans mémoire du schéma, une reprise choisirait BDF2. Le départ amorti (deux pas) n'est
    pas refait, et il est continué après un arrêt au 1er pas."""
    c = {"mesh": {"type": "rectangle", "nx": 24, "ny": 24, "names": {"top": "lid"},
                  "x0": 0.0, "x1": 1.0, "y0": 0.0, "y1": 1.0},
         "physics": {"nu": 0.02, "reference_velocity": 1.0},
         "boundary": {"lid": {"type": "wall", "U": [1.0, 0.0]}, "left": WALL, "right": WALL,
                      "bottom": WALL},
         "solver": {"mode": "transient", "time_scheme": "auto", "dt": 0.25, "t_end": 3.0},
         "output": {"vtk": False}}
    _, a = run_case(c, out_dir=tmp_path / "a", verbose=False, plot=False, return_solver=True)
    c["solver"]["t_end"] = stop
    run_case(c, out_dir=tmp_path / "b", verbose=False, plot=False)
    c["solver"]["t_end"] = 3.0
    c["initial"] = {"restart": str(tmp_path / "b" / "checkpoint.npz")}
    _, b = run_case(c, out_dir=tmp_path / "c", verbose=False, plot=False, return_solver=True)
    assert a.settings.time_scheme == b.settings.time_scheme == "crankNicolson"
    assert np.array_equal(a.U, b.U) and np.array_equal(a.p, b.p)
