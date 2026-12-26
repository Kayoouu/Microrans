"""Compressible : faibles Mach, champ lointain d'un sillage, corps épais en supersonique (C62)."""
import numpy as np
import pytest


def _case(body, mach, solver=None, n=48, radius=40.0, re=None, alpha=0.0, h=None):
    circle = body == "cylinder"
    visc = {"viscosity": "inviscid"} if re is None else {"viscosity": "constant", "reynolds": re,
                                                         "prandtl": 0.72}
    b = {"type": "circle", "center": [0.0, 0.0], "radius": 0.5} if circle else {
        "type": "naca", "code": "0012", "chord": 1.0}
    return {
        "mesh": {"type": "ogrid", "n_around": n, "n_radial": 2 * n // 3, "farfield_radius": radius,
                 "first_height": h or (0.96 if circle else 0.384) / n / 2},
        "bodies": [{**b, "name": "corps"}],
        "physics": {"compressible": True, "reference_length": 1.0, "angle_of_attack": alpha},
        "flow": {"mach": mach, "pressure": 101325.0, "temperature": 288.15, **visc},
        "boundary": {"corps": {"type": "slip_wall" if re is None else "wall"},
                     "farfield": {"type": "farfield"}},
        "solver": {"mode": "steady", "steady_scheme": "implicit", "cfl": 5.0, "cfl_max": 1000.0,
                   "max_iter": 1500, "tol": 1e-6, **(solver or {})}}


def _run(cfg):
    from microrans.fv2d.compressible_case import build_compressible_solver
    s = build_compressible_solver(cfg, ".")
    ok = s.run_steady()
    F = sum(f["total"] for f in s.forces().values())
    q, e = 0.5 * s.fs.rho * s.fs.speed ** 2, np.array([s.fs.u, s.fs.v]) / s.fs.speed
    return s, ok, float(F @ e / q), float(F @ [-e[1], e[0]] / q)


@pytest.mark.parametrize("flux", ["roe", "hllc"])
def test_spurious_drag_does_not_grow_at_low_mach(flux):
    """NACA 0012 en fluide parfait, 1.25°, 64 × 42 : traînée exacte nulle."""
    cd = {}
    for mach in (0.1, 0.4):
        _, ok, cd[mach], _ = _run(_case("naca", mach, {"flux": flux, "venkat_k": 0.3}, n=64,
                                        alpha=1.25))
        assert ok
    assert 0.0 < cd[0.1] < cd[0.4] < 1e-3            # avant C62 : 7.1e-3 et 2.1e-3


def test_wake_leaves_through_the_far_field():
    """Cylindre Re = 20, M = 0.4 : C_d entre R = 80 et 20, +2.9 % avant C62 (invariants de Riemann
    aux faces où sort le sillage), +0.4 % avec la pression imposée."""
    (_, ok1, near, _), (_, ok2, far, _) = (
        _run(_case("cylinder", 0.4, n=48, radius=r, re=20.0)) for r in (20.0, 80.0))
    assert ok1 and ok2
    assert near == pytest.approx(far, rel=8e-3)


def test_low_mach_cylinder_matches_the_incompressible_solver():
    """Même maillage, Re = 20, M = 0.1 : 2.034 contre 2.023 en incompressible (avant C62 : 2.263)."""
    from microrans.fv2d.case import build_solver
    cfg = _case("cylinder", 0.1, n=48, re=20.0)
    _, ok, cd, _ = _run(cfg)
    inc = build_solver({**cfg, "physics": {"reynolds": 20.0, "reference_velocity": 1.0,
                                           "reference_length": 1.0, "model": "laminar"},
                        "initial": {"U": [1.0, 0.0]}, "solver": {"max_iter": 500, "tol": 1e-6},
                        "boundary": {"corps": {"type": "wall"},
                                     "farfield": {"type": "farfield", "U": [1.0, 0.0]}}}, ".")
    inc.run_steady()
    assert ok and cd == pytest.approx(2.0 * inc.forces()["corps"]["total"][0], rel=0.012)


@pytest.mark.parametrize("mach", [-6.0, -3.0, -0.5, -0.01, 0.01, 0.5, 3.0])
def test_wall_pressure_is_the_exact_riemann_solution(mach):
    """Paroi = état miroir : pression p* du problème de Riemann exact, jamais négative."""
    from microrans.fv2d.compressible import wall_pressure
    from microrans.fv2d.gasdynamics import riemann_star
    r, p, g = 1.3, 2.0, 1.4
    q = mach * np.sqrt(g * p / r)
    W = np.array([[r], [q], [0.0], [p]])
    got = float(wall_pressure(W, W[1], g)[0])
    if mach <= -2.0 / (g - 1.0):
        assert got == 0.0                                 # vide
    else:
        assert got == pytest.approx(riemann_star((r, q, p), (r, -q, p))[0], rel=1e-8)


@pytest.mark.parametrize("mach, flux, pitot", [(2.0, "roe", 5.640), (3.0, "roe", 12.061),
                                               (3.0, "hllc", 12.061)])
def test_supersonic_cylinder_starts_and_finds_the_pitot_pressure(mach, flux, pitot):
    """Cylindre complet, fluide parfait : « état non physique » dès les premières itérations avant C62
    (paroi arrière : 2.84 p avec Roe, −1.8 p avec HLLC, au lieu de 0.028 p à M = 2). Pression d'arrêt :
    Rayleigh ; à M = 3 sans shock_fix : 12.4 (Roe) et 12.6 (HLLC, pas convergé), C_l = −0.006 et −0.005."""
    s, _, _, cl = _run(_case("cylinder", mach, {"flux": flux, "cfl": 2.0, "cfl_max": 50.0,
                                                "max_iter": 1500}, n=64, radius=6.0, h=0.02))
    assert s.converged
    assert s.boundary_p()[s.is_wall].max() / s.fs.p == pytest.approx(pitot, rel=0.01)
    assert abs(cl) < 1e-4


def test_implicit_step_survives_a_strong_expansion():
    """Même cas à M = 6 : quelques mailles gardent leur état et le CFL baisse, au lieu d'un arrêt."""
    s, _, cd, _ = _run(_case("cylinder", 6.0, {"cfl": 5.0, "cfl_max": 1000.0, "max_iter": 1500},
                             n=64, radius=6.0, h=0.02))
    assert s.converged and np.all(s.primitive()[[0, 3]] > 0.0)
    assert cd == pytest.approx(1.271, rel=0.01)


def test_explicit_supersonic_start_behind_a_body():
    """Schéma explicite, ordre 1 : sans pression de paroi exacte, arrêt au 3e pas (Roe, M = 2)."""
    s, _, _, _ = _run(_case("cylinder", 2.0, {"steady_scheme": "rk3", "cfl": 0.8, "max_iter": 100,
                                         "first_order_iter": 100},
                            n=64, radius=6.0, h=0.02))
    assert s.iterations == 100


def test_shock_fix_leaves_a_transonic_airfoil_alone():
    """Au-dessous d'un saut de pression de 2 (choc droit à M = 1.65), aucun effet, même pendant le
    démarrage. Avec un saut compté d'une face à l'autre (seuil 1.5), l'exemple transsonique sans limiteur
    (192 × 64) ne convergeait plus : 4 000 itérations contre 442 avant C62."""
    from microrans.cli import examples_dir
    from microrans.fv2d.compressible_case import build_compressible_solver
    from microrans.mesh2d.builder import load_config
    cfg = load_config(examples_dir() / "compressible_naca0012_transsonique.toml")
    cfg["solver"].update(limiter="none", max_iter=800, monitor_tol=None)
    s = build_compressible_solver(cfg, examples_dir())
    assert s.run_steady()
    W = s.primitive()
    F = np.ones((4, len(s.P)))
    s._blend_hll(F, W[3], W[:, s.P], W[:, s.N])
    assert np.all(F == 1.0)
