"""Précision à maillage donné (C55) : dissipation de Rhie-Chow réduite, convection κ = 1/3,
frottement d'ordre 2 aux parois. Références : Botella et Peyret (1998), solutions exactes."""
import sys
from pathlib import Path

import numpy as np
import pytest

from microrans.fv2d import Settings, Solver2D
from microrans.mesh2d import rectangle_mesh
from test_time_schemes import _elbow

WALL = {"type": "wall"}
OLD = dict(convection_U="linearUpwind", convection_T="linearUpwind", rhie_chow=1.0, wall_order=1)


def _u_min(n, **st):
    """Minimum de u sur l'axe vertical, cavité entraînée à Re = 1000 (n pair)."""
    m = rectangle_mesh(0, 1, 0, 1, n, n)
    bcs = {p.name: dict(WALL, U=[1.0, 0.0]) if p.name == "top" else WALL for p in m.patches}
    s = Solver2D(m, 1e-3, bcs, settings=Settings(algorithm="coupled", **st),
                 reference_velocity=1.0)
    s.run_steady(max_iter=300, tol=1e-6)
    assert s.converged
    x, y = m.cell_centers.T
    near = np.abs(x - 0.5) < 0.6 / n                       # deux colonnes de part et d'autre
    ys = np.unique(np.round(y[near], 9))
    u = np.array([s.U[near & (np.abs(y - v) < 1e-6), 0].mean() for v in ys])
    i = int(np.argmin(u))
    c = np.polyfit(ys[i - 1:i + 2] - ys[i], u[i - 1:i + 2], 2)
    return c[2] - c[1] ** 2 / (4 * c[0])


def test_cavity_re1000_error_smaller_than_with_the_former_schemes():
    """48² : u_min à 2.7 % de la référence, 3.3 % avec les anciens schémas ; sans la
    convection κ, 0.4 %."""
    err = {k: abs(_u_min(48, **st) / -0.3885698 - 1)
           for k, st in dict(new={}, wall=dict(convection_kappa=0.0), old=OLD).items()}
    assert err["wall"] < 0.007 and err["new"] < 0.029 and err["old"] > 0.031, err


@pytest.mark.parametrize("triangles", [False, True])
def test_every_algorithm_gives_the_same_solution(triangles):
    """Couplé, SIMPLEC et RK3 : même état stationnaire avec χ < 1 (terme lissé par r₀)."""
    a = _elbow(triangles, algorithm="coupled")
    a.run_steady(max_iter=500, tol=1e-10)
    chi = np.unique(np.asarray(a.chi))
    assert a.converged and chi.tolist() == [1.0 if triangles else 0.25]
    b = _elbow(triangles, algorithm="SIMPLEC")
    b.run_steady(max_iter=2000, tol=1e-9)
    c = _elbow(triangles, time_scheme="rk3")
    for k in ("U", "p", "F_i", "F_b"):
        setattr(c, k, getattr(a, k).copy())
    c.run_transient(0.002, 0.1)
    assert np.max(np.abs(b.U - a.U)) < 1e-7 and np.max(np.abs(c.U - a.U)) < 1e-7


def test_mixed_mesh_reduces_dissipation_only_in_quadrangles():
    from microrans.mesh2d import Mesh2D
    P = np.array([[0, 0], [1, 0], [2, 0], [0, 1], [1, 1], [2, 1]], float)
    m = Mesh2D(P, [[0, 1, 4, 3], [1, 2, 5], [1, 5, 4]], {"w": np.array(
        [[0, 1], [1, 2], [2, 5], [5, 4], [4, 3], [3, 0]])}, {"w": "wall"})
    s = Solver2D(m, 0.1, {"w": WALL}, reference_velocity=1.0)
    assert sorted(np.asarray(s.chi).tolist()) == [0.25, 1.0, 1.0]
    # aucune face entre deux quadrangles : linearUpwind partout
    assert np.max(s.fvm.kappa) == 0.0


def test_kappa_scheme_only_between_quadrangles_or_hexahedra():
    """Sur tétraèdres, κ = 1/3 triplait à quintuplait le nombre d'itérations et l'erreur (Poiseuille,
    Re = 1000, 7 810 tétraèdres : 9.9e-3 en 264 itérations ; κ = 1/3 : 5.3e-2, non convergé)."""
    from microrans.cli import examples_dir
    from microrans.mesh2d.builder import build_mesh, load_config
    c = load_config(examples_dir() / "mesh_cylindre_hybride.toml")
    c["mesh"].update(h_max=4.0, h_surface=0.3, refinements=[],
                     layers={"n": 3, "first_height": 0.05, "ratio": 1.2})
    m = build_mesh(c)
    s = Solver2D(m, 0.1, {p.name: WALL for p in m.patches}, reference_velocity=1.0)
    f = s.fvm
    quads = (m.cell_nv[f.P] == 4) & (m.cell_nv[f.N] == 4)
    assert quads.any() and not quads.all()
    assert np.array_equal(np.asarray(f.kappa), np.where(quads, 1.0 / 3.0, 0.0))


def test_kappa_scheme_is_third_order_and_exact_values():
    """κ = 1/3 : valeur de face exacte pour les moyennes de cellule d'un polynôme de degré 2 ;
    κ = 0 : linearUpwind, au bit près."""
    m = rectangle_mesh(0, 1, 0, 1, 20, 3)
    s = Solver2D(m, 0.1, {p.name: WALL for p in m.patches}, reference_velocity=1.0)
    f, h = s.fvm, 0.05
    x = m.cell_centers[:, 0]
    phi = x ** 2 + h ** 2 / 12                             # moyenne de x² sur la cellule
    F = 1.0 * f.Si[:, 0]
    xf = m.face_centers[:m.n_internal, 0]
    inner = (F > 0) & (xf > 2.5 * h) & (xf < 1 - 2.5 * h)
    grad = f.grad(phi, m.face_centers[m.n_internal:, 0] ** 2)
    got = {}
    for scheme, kap in (("kappa", 1 / 3), ("kappa", 0.0), ("linearUpwind", 0.0)):
        f.kappa = kap
        z = np.zeros(f.nb)
        _, up, lo, rhs = f.assemble(F, z, np.zeros(f.ni), z, (z, z, z, z), grad_phi=grad,
                                    scheme=scheme, phi=phi)
        got[scheme, kap] = rhs
    # Σ F φ_f des seules corrections : φ_f − φ_amont
    corr = np.zeros(f.nc)
    d = F * (xf ** 2 - phi[f.P])
    np.add.at(corr, f.P, -d)
    np.add.at(corr, f.N, d)
    cells = (x > 3 * h) & (x < 1 - 3 * h)
    assert inner.any() and np.allclose(got["kappa", 1 / 3][cells], corr[cells], atol=1e-14)
    assert np.array_equal(got["kappa", 0.0], got["linearUpwind", 0.0])


def test_wall_friction_second_order_in_the_equation_and_in_the_output():
    """Poiseuille, 8 mailles : débit exact à l'arrondi près (ordre 1 : 3.1 % de trop), et
    frottement affiché = bilan des forces (f h/2) dans les deux cas."""
    m = rectangle_mesh(0, 1, 0, 1, 4, 8, periodic=[("left", "right")])
    out = {}
    for order in (1, 2):
        s = Solver2D(m, 0.1, {"bottom": WALL, "top": WALL}, body_force=(1.2, 0.0),
                     reference_velocity=1.0,
                     settings=Settings(algorithm="coupled", wall_order=order))
        s.run_steady(max_iter=500, tol=1e-9)
        assert s.converged
        out[order] = abs(float(np.sum(s.U[:, 0] * s.fvm.V)) - 1.0)      # exact : f h²/12ν = 1
        tau = np.concatenate([np.abs(s.wall_shear(p)[1]) for p in ("bottom", "top")])
        assert np.allclose(tau, 0.6, rtol=1e-6)
    assert out[2] < 1e-7 and out[1] == pytest.approx(1 / 32, rel=1e-4), out


def test_pressure_filter_keeps_simplec_as_fast_as_before(monkeypatch):
    """Cavité cubique 12³ : la dissipation de Rhie-Chow réduite laissait des oscillations de
    pression que SIMPLEC amortissait lentement (16³ : 262 itérations, 83 avec l'ancien
    schéma, 88 avec le filtre). Même solution avec et sans filtre."""
    from microrans.mesh3d import box_mesh
    m = box_mesh(0, 1, 0, 1, 0, 1, 12, 12, 12)
    bcs = {p.name: dict(WALL, U=[1.0, 0.0, 0.0]) if p.name == "top" else WALL for p in m.patches}
    runs = []
    for on in (True, False):
        if not on:
            monkeypatch.setattr(Solver2D, "_damp_oscillations", lambda s, dp, *a: 0.0 * dp)
        s = Solver2D(m, 0.01, bcs, reference_velocity=1.0)
        s.run_steady(max_iter=1000, tol=1e-6)
        assert s.converged
        runs.append(s)
    a, b = runs
    assert a.iterations < 0.6 * b.iterations, (a.iterations, b.iterations)
    assert np.max(np.abs(a.U - b.U)) < 1e-5


@pytest.mark.parametrize("scheme", ["crankNicolson", "backward"])
def test_second_order_wall_keeps_implicit_schemes_stable(scheme):
    """Démarrage d'un canal, une itération externe par pas, ν Δt/d² = 50 à la paroi : le terme
    d'ordre 2, s'il est en retard d'un pas (sans sa part implicite 0.75/d), fait diverger
    Crank-Nicolson (cylindre Re = 100 : à t = 1.4)."""
    from microrans.mesh2d import channel_mesh
    m = channel_mesh(1.0, 2.0, 2, 32, first_height=0.02)
    s = Solver2D(m, 0.01, {"bottom": WALL, "top": WALL}, body_force=(0.02, 0.0),
                 reference_velocity=1.0, settings=Settings(time_scheme=scheme, n_outer=1))
    s.run_transient(0.5, 60.0)
    y = m.cell_centers[:, 1]
    exact = sum(32 / (np.pi * k) ** 3 * np.sin(np.pi * k * y / 2)
                * (1 - np.exp(-0.01 * (np.pi * k / 2) ** 2 * 60.0)) for k in range(1, 60, 2))
    assert np.max(np.abs(s.U[:, 0] - exact)) < 3e-3


@pytest.mark.parametrize("model", ["kw", "sa"])
def test_turbulence_equations_second_order_on_a_curved_mesh(model):
    """Solution manufacturée avec sources calculées à part (tools/audit/c24), maillage courbe.
    Avant C56 : k-ω ne convergeait pas (ordre 0.3 entre 32 et 64 mailles), ν̃ d'ordre 0.9."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools" / "audit"))
    import c24_manufacturees_turbulence_3d as c24
    e = []
    for n in (16, 32):
        ok, _, err = c24.turbulent(model, "courbe", n, "linearUpwind")
        assert ok
        e.append(err)
    for var in ("U", "k", "omega") if model == "kw" else ("U", "nu_tilde"):
        assert np.log2(e[0][var] / e[1][var]) > 1.7, var
