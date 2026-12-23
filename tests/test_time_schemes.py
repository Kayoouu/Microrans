"""Schémas en temps 2D : ordre de convergence, précision, pas adaptatif, choix automatique."""
import warnings

import numpy as np
import pytest

from microrans.fv2d import Settings, Solver2D
from microrans.mesh2d import Mesh2D, channel_mesh, rectangle_mesh
from microrans.reference import womersley_channel

NU, AMP, OM = 0.02, 2.0, 2 * np.pi
WALLS = {"bottom": {"type": "wall"}, "top": {"type": "wall"}}


def _womersley(scheme, steps, ny=16):
    """Canal pulsé (Womersley) : pression uniforme → erreur de pure intégration en temps."""
    m = channel_mesh(4.0, 2.0, 2, ny)          # Δx grand : Courant axial faible
    s = Solver2D(m, NU, WALLS, settings=Settings(time_scheme=scheme), reference_velocity=1.0,
                 body_force=lambda t: (1.0 + AMP * np.sin(OM * t), 0.0))
    s.U[:, 0] = womersley_channel(m.cell_centers[:, 1], 0.0, 1.0, AMP, OM, NU)
    s.F_i = np.sum(s.fvm.interp(s.U) * s.fvm.Si, axis=1)
    s.run_transient(1.0 / steps, 1.0)
    return s.U[:, 0].copy()


@pytest.mark.parametrize("scheme,order", [("euler", 1), ("backward", 2), ("crankNicolson", 2),
                                          ("rk2", 2), ("rk3", 3), ("rk4", 4), ("ab2", 2)])
def test_temporal_order_womersley(scheme, order):
    ref = _womersley(scheme, 640)
    e1 = np.max(np.abs(_womersley(scheme, 40) - ref))
    e2 = np.max(np.abs(_womersley(scheme, 80) - ref))
    assert np.log2(e1 / e2) == pytest.approx(order, abs=0.3)


L2PI = 2 * np.pi
U0 = np.array([1.0, 0.5])


def _tgv_exact(C, t, nu):
    F = np.exp(-2 * nu * t)
    x, y = C[:, 0] - U0[0] * t, C[:, 1] - U0[1] * t
    return np.column_stack([U0[0] - np.cos(x) * np.sin(y) * F, U0[1] + np.sin(x) * np.cos(y) * F])


def _tgv_solver(n, nu=0.01, **kw):
    m = rectangle_mesh(0, L2PI, 0, L2PI, n, n, names={"left": "L", "right": "R",
                                                      "bottom": "B", "top": "T"},
                       periodic=[("L", "R"), ("B", "T")])
    s = Solver2D(m, nu, {}, settings=Settings(**kw), reference_velocity=1.0)
    s.U = _tgv_exact(m.cell_centers, 0.0, nu)
    s.F_i = np.sum(s.fvm.interp(s.U) * s.fvm.Si, axis=1)
    return s


@pytest.mark.parametrize("scheme,tol", [("backward", 0.02), ("crankNicolson", 0.02),
                                        ("rk3", 0.0115), ("rk4", 0.0115)])
def test_convected_taylor_green_vortex(scheme, tol):
    """Tourbillon advecté (solution exacte par invariance galiléenne), Courant ≈ 1. L'erreur
    spatiale seule vaut 0.0113, quel que soit le schéma (BDF2, Δt = 0.005 : 0.01127)."""
    s = _tgv_solver(32, time_scheme=scheme)
    s.run_transient(0.08, 2.0)
    err = np.max(np.abs(s.U - _tgv_exact(s.mesh.cell_centers, 2.0, 0.01)))
    assert err < tol
    # flux aux faces à divergence nulle (projection / PISO)
    assert np.max(np.abs(s.fvm.div(s.F_i, s.F_b))) < 1e-8


def test_adaptive_time_step_respects_courant():
    s = _tgv_solver(24, time_scheme="rk3", adjust_dt=True, max_co=0.8)
    hist = s.run_transient(1.0, 1.0)                    # Δt initial démesuré : corrigé
    assert s.time == pytest.approx(1.0)
    assert max(h["Co"] for h in hist) < 0.8 * 1.05
    assert all(np.isfinite(h["Co"]) for h in hist)


def test_explicit_scheme_warns_beyond_stability_limit():
    s = _tgv_solver(16, time_scheme="rk4")
    with pytest.warns(UserWarning, match="stabilité"):
        with warnings.catch_warnings():
            warnings.simplefilter("default")
            try:
                s.run_transient(0.5, 0.5)
            except FloatingPointError:
                pass


def test_auto_scheme_choice():
    # tourbillon laminaire : limite convective → RK3 explicite
    s = _tgv_solver(16, time_scheme="auto")
    s.run_transient(0.05, 0.1)
    assert s.settings.time_scheme == "rk3"
    # paroi très raffinée : limite de diffusion → implicite (Crank-Nicolson en laminaire)
    m = channel_mesh(1.0, 2.0, 2, 64, first_height=1e-4)
    s = Solver2D(m, 1e-3, WALLS, body_force=(1.0, 0.0), initial_U=(1.0, 0.0),
                 settings=Settings(time_scheme="auto"))
    s.run_transient(0.05, 0.1)
    assert s.settings.time_scheme == "crankNicolson"
    # avec un modèle de turbulence : BDF2 (L-stable)
    s = Solver2D(m, 1e-3, WALLS, model="sa", body_force=(1.0, 0.0), initial_U=(1.0, 0.0),
                 settings=Settings(time_scheme="auto"))
    s.run_transient(0.05, 0.1)
    assert s.settings.time_scheme == "backward"


# ---------------------------------------------------------------- C54 : état final, ordre
WALL = {"type": "wall"}


def _elbow(triangles=False, **st):
    """Coude : entrée à gauche, sortie (p = 0) en haut ; a_P varie beaucoup d'une maille à
    l'autre."""
    m = rectangle_mesh(0, 1, 0, 1, 12, 12, names={"left": "in", "right": "R", "bottom": "B",
                                                  "top": "out"})
    if triangles:                                # quadrangles coupés : faces asymétriques
        P = np.stack(np.meshgrid(*2 * [np.linspace(0, 1, 13)], indexing="ij"), -1)
        P[1:-1, 1:-1] += np.random.default_rng(1).uniform(-0.015, 0.015, (11, 11, 2))
        k = np.arange(13 * 13).reshape(13, 13)
        q = np.stack([k[:-1, :-1], k[1:, :-1], k[1:, 1:], k[:-1, 1:]], -1).reshape(-1, 4)
        edges = {"in": k[0], "R": k[-1], "B": k[:, 0], "out": k[:, -1]}
        m = Mesh2D(P.reshape(-1, 2), np.concatenate([q[:, [0, 1, 2]], q[:, [0, 2, 3]]]),
                   {n: np.stack([e[:-1], e[1:]], -1) for n, e in edges.items()},
                   {n: "patch" for n in edges})
    return Solver2D(m, 0.02, {"in": {"type": "inlet", "U": ["6*y*(1-y)", 0.0]}, "R": WALL,
                              "B": WALL, "out": {"type": "outlet", "p": 0.0}},
                    settings=Settings(**st), reference_velocity=1.0)


@pytest.fixture(scope="module")
def steady_elbow():
    s = _elbow(algorithm="coupled")
    s.run_steady(max_iter=500, tol=1e-10)
    assert s.converged
    return s


@pytest.mark.parametrize("scheme", ["euler", "backward", "crankNicolson"])
@pytest.mark.parametrize("dt", [0.1, 0.01])
def test_steady_solution_is_a_fixed_point_whatever_the_time_step(steady_elbow, scheme, dt):
    """Un état stationnaire convergé ne bouge pas en instationnaire. Avant C54 (terme en temps
    dans le coefficient de Rhie-Chow interpolé), il dérivait de 1 à 3 %, selon Δt."""
    s = _elbow(time_scheme=scheme, n_outer=3)
    for k in ("U", "p", "F_i", "F_b"):
        setattr(s, k, getattr(steady_elbow, k).copy())
    s.run_transient(dt, 20 * dt)
    assert np.max(np.abs(s.U - steady_elbow.U)) < 1e-7
    assert np.max(np.abs(s.p - steady_elbow.p)) < 1e-7


@pytest.mark.parametrize("triangles", [False, True])
def test_steady_solution_is_a_fixed_point_of_explicit_schemes(triangles):
    s0 = _elbow(triangles, algorithm="coupled")
    s0.run_steady(max_iter=500, tol=1e-10)
    for scheme in ("rk3", "ab2"):
        s = _elbow(triangles, time_scheme=scheme)
        for k in ("U", "p", "F_i", "F_b"):
            setattr(s, k, getattr(s0, k).copy())
        s.run_transient(0.002, 0.1)
        assert np.max(np.abs(s.U - s0.U)) < 1e-7, scheme
        assert np.max(np.abs(s.p - s0.p)) < 1e-7, scheme


def _forced_cavity(model, m, **st):
    names = [p.name for p in m.patches]
    s = Solver2D(m, 0.01 if model == "laminar" else 1e-4, {k: WALL for k in names}, model=model, reference_velocity=1.0,
                 settings=Settings(**st))

    def force(face=False):
        x, y = (m.face_centers[:m.n_internal] if face else m.cell_centers).T
        a = 2.0 + 0.5 * (1.0 - np.cos(2.0 * np.pi * getattr(s, "_t_eval", 0.0)))
        return a * np.column_stack([np.sin(np.pi * x) ** 2 * np.sin(2 * np.pi * y),
                                    -np.sin(2 * np.pi * x) * np.sin(np.pi * y) ** 2])
    s.cell_force, s._has_force = force, lambda: True
    return s


@pytest.mark.parametrize("model", ["laminar", "sa", "sst"])
def test_bdf2_second_order_with_pressure_gradients_and_turbulence(model):
    """Force modulée dans le temps à partir d'un état stationnaire : écarts entre Δt successifs
    d'ordre 2 pour tous les champs. Avant C54 : 0.5 à 1 (Rhie-Chow ; ν_t résolu une seule fois
    par pas)."""
    m = rectangle_mesh(0, 1, 0, 1, 12, 12)
    s0 = _forced_cavity(model, m)
    s0.run_steady(max_iter=2000, tol=1e-9)
    assert model == "laminar" or s0.nut.max() > 50 * s0.nu
    out = []
    for steps in (10, 20, 40):
        s = _forced_cavity(model, m, time_scheme="backward", n_outer=2)
        for k in ("U", "p", "F_i", "F_b", "nut"):
            setattr(s, k, getattr(s0, k).copy())
        s.state = {k: v.copy() for k, v in s0.state.items()}
        s.run_transient(0.5 / steps, 0.5)
        out.append({"U": s.U.copy(), **{k: v.copy() for k, v in s.state.items()}})
    for k in out[0]:
        d = [np.sqrt(np.mean((a[k] - b[k]) ** 2)) for a, b in zip(out, out[1:])]
        assert np.log2(d[0] / d[1]) > 1.6, (k, d)
