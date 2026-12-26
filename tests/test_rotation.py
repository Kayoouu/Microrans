"""Repère tournant ([rotation], fv2d/rotation.py) : solutions exactes, équivalence avec le repère fixe."""
import numpy as np
import pytest

from microrans.fv2d.solver import Settings, Solver2D
from microrans.fv2d.validate import check_case
from microrans.mesh2d.builder import build_mesh


def _rect(n, periodic=False, **bounds):
    b = {"x0": 0.0, "x1": 1.0, "y0": 0.0, "y1": 1.0, **bounds}
    return build_mesh({"mesh": {"type": "rectangle", **b, "nx": n, "ny": n, **(
        {"periodic": [["left", "right"], ["bottom", "top"]]} if periodic else {})}})


def _box(n, periodic, length=1.0):
    return build_mesh({"mesh": {"type": "box", "x0": 0.0, "x1": length if n[0] > 2 else 1.0, "y0": 0.0,
                                "y1": length if n[1] > 2 else 1.0, "z0": 0.0,
                                "z1": length if n[2] > 2 else 1.0, "nx": n[0], "ny": n[1], "nz": n[2],
                                "periodic": periodic}})


SIDES = (["left", "right"], ["bottom", "top"], ["back", "front"])


@pytest.mark.parametrize("dim, omega", [(2, 1.3), (3, [1.0, -2.0, 0.7])])
def test_block_inverse_is_exact(dim, omega):
    mesh = _rect(3) if dim == 2 else _box((2, 2, 2), [])
    s = Solver2D(mesh, 0.1, {p.name: {"type": "wall"} for p in mesh.patches}, body_force=(0.0,) * dim,
                 initial_U=(0.0,) * dim, rotation={"omega": omega})
    rng = np.random.default_rng(0)
    d, r, V = 1.0 + rng.random((mesh.n_cells, dim)), rng.random((mesh.n_cells, dim)), s.fvm.V
    x = s.rot.block_diagonal(list(d.T), V)(r)
    np.testing.assert_allclose(d * x - V[:, None] * s.rot.coriolis(x), r, atol=1e-13)


@pytest.mark.parametrize("dim, omega", [(2, 30.0), (3, [10.0, -20.0, 20.0])])
def test_fluid_turning_with_the_box_feels_only_the_centrifugal_pressure(dim, omega):
    """Fluide au repos dans le repère tournant : U = 0 et p = ½|Ω×r|² + cte, à l'arrondi près (aucune
    erreur de maillage, même à forte rotation) ; efforts sur les parois : ceux de cette pression."""
    mesh = _rect(6) if dim == 2 else _box((4, 4, 4), [])
    c = [0.2, -0.3, 0.4][:dim]
    s = Solver2D(mesh, 0.01, {p.name: {"type": "wall"} for p in mesh.patches}, body_force=(0.0,) * dim,
                 initial_U=(0.0,) * dim, rotation={"omega": omega, "center": c})
    s.run_steady(max_iter=5)
    assert np.abs(s.U).max() < 1e-12
    w = np.array([0.0, 0.0, omega]) if dim == 2 else np.array(omega)

    def exact(X):
        r = np.zeros((len(X), 3))
        r[:, :dim] = X - c
        return 0.5 * np.sum(np.cross(w, r) ** 2, axis=1)
    np.testing.assert_allclose(s.static_p(), exact(mesh.cell_centers), rtol=1e-12)
    Sb = s.fvm.Sb
    for name, f in s.forces().items():
        sl = s.patch_slices[name]
        pb = exact(mesh.face_centers[mesh.n_internal:][sl])
        np.testing.assert_allclose(f["total"], np.sum(pb[:, None] * Sb[sl], axis=0), atol=1e-9)


def _taylor_couette(n, rotating):
    """Cylindre intérieur (r = 0.5) à Ω = 1, extérieur (r = 1) fixe, ν = 0.1."""
    c = [0.3, -0.2]
    mesh = build_mesh({"mesh": {"type": "ogrid", "n_around": n, "n_radial": n // 4, "farfield_radius": 1.0,
                                "first_height": 2.0 / n},
                       "bodies": [{"type": "circle", "center": c, "radius": 0.5, "name": "int"}]})
    ext = next(p.name for p in mesh.patches if p.name != "int")
    if rotating:
        b, k = {"int": {"type": "wall"}, ext: {"type": "wall", "frame": "absolute"}}, {
            "rotation": {"omega": 1.0, "center": c}}
    else:
        b, k = {"int": {"type": "wall", "U": ["-(y + 0.2)", "x - 0.3"]}, ext: {"type": "wall"}}, {}
    s = Solver2D(mesh, 0.1, b, settings=Settings(tol=1e-9, max_iter=200), reference_velocity=0.5, **k)
    assert s.run_steady()
    X = mesh.cell_centers - c
    r = np.hypot(*X.T)
    v = (1.0 / r - r) / 3.0
    p = (r ** 2 / 2.0 - 2.0 * np.log(r) - 0.5 / r ** 2) / 9.0
    U = s.U + (s.rot.frame_velocity(mesh.cell_centers) if rotating else 0.0)
    dp = (s.static_p() if rotating else s.p) - p
    V = mesh.cell_volumes
    dp -= np.sum(dp * V) / np.sum(V)
    return (np.abs(U - np.stack([-X[:, 1], X[:, 0]], axis=1) * (v / r)[:, None]).max() / 0.5,
            np.abs(dp).max() / np.ptp(p), -s.moment("int", c) / (-4.0 * np.pi * 0.1 / 3.0) - 1.0)


@pytest.mark.parametrize("rotating", [False, True])
def test_taylor_couette_second_order_velocity_and_pressure(rotating):
    """Même solution exacte dans les deux repères. Pression : d'ordre 1 (5.5 et 12.8 % à 64 mailles)
    tant que la condition à la paroi ignorait l'accélération centripète d'une paroi courbe mobile."""
    (u1, p1, _), (u2, p2, torque) = _taylor_couette(32, rotating), _taylor_couette(64, rotating)
    assert u2 < 0.005 and u2 < 0.3 * u1
    assert p2 < 0.02 and p2 < 0.3 * p1
    assert abs(torque) < 0.03


def _ekman(n, axis, **settings):
    """Paroi à 0, symétrie à H = 6 δ, Ω = 1 et ν = 1 (δ = 1) ; force 2ΩG équilibrant un vent G = 1."""
    i, j = (axis + 1) % 3, (axis + 2) % 3
    size = [2, 2, 2]
    size[axis] = n
    mesh = _box(size, [SIDES[a] for a in range(3) if a != axis], length=6.0)
    omega, force = np.eye(3)[axis], 2.0 * np.eye(3)[j]
    lo, hi = SIDES[axis]
    s = Solver2D(mesh, 1.0, {lo: {"type": "wall"}, hi: {"type": "symmetry"}}, body_force=tuple(force),
                 initial_U=(0.0,) * 3, rotation={"omega": list(omega)}, reference_velocity=1.0,
                 settings=Settings(tol=1e-8, max_iter=300, **settings))
    z, q = mesh.cell_centers[:, axis], np.sqrt(2j)
    W = 1.0 - np.cosh(q * (6.0 - z)) / np.cosh(6.0 * q)
    return s, lo, i, j, W, q * np.tanh(6.0 * q)


@pytest.mark.parametrize("axis", [0, 1, 2])
def test_ekman_layer(axis):
    """Couche d'Ekman : spirale de vitesse et frottement (module et direction)."""
    err = []
    for n in (24, 48):
        s, lo, i, j, W, tau = _ekman(n, axis, pseudo_dt=100.0)
        assert s.run_steady()
        err.append(np.abs(s.U[:, i] + 1j * s.U[:, j] - W).max())
        F = s.forces()[lo]["viscous"]
        assert abs((F[i] + 1j * F[j]) / tau - 1.0) < 0.004
    assert err[1] < 0.0012 and err[1] < 0.35 * err[0]


@pytest.mark.parametrize("scheme, order", [("euler", 0.85), ("backward", 1.8), ("crankNicolson", 1.9),
                                           ("rk2", 1.9), ("rk3", 2.9), ("rk4", 3.9), ("ab2", 1.9)])
def test_inertial_oscillation_keeps_the_order_of_each_scheme(scheme, order):
    """Écoulement uniforme, domaine périodique : la vitesse relative tourne à −2Ω."""
    w, T, err = np.array([1.0, 2.0, 2.0]) / 3.0, 2.0, []
    u0 = np.cross(w, [1.0, 0.0, 0.0])
    u0 /= np.linalg.norm(u0)
    for n in (20, 40):
        s = Solver2D(_box((3, 3, 3), list(SIDES)), 0.01, {}, body_force=(0.0,) * 3, initial_U=tuple(u0),
                     rotation={"omega": list(w)}, reference_velocity=1.0,
                     settings=Settings(time_scheme=scheme))
        s.run_transient(T / n, T)
        err.append(np.abs(s.U - u0 * np.cos(2 * T) + np.cross(w, u0) * np.sin(2 * T)).max())
    assert np.log2(err[0] / err[1]) > order


@pytest.mark.parametrize("algorithm", ["coupled", "SIMPLEC"])
def test_closed_2d_flow_does_not_depend_on_the_rotation(algorithm):
    """2D fermé, masse volumique constante : Coriolis dérive d'un potentiel (2Ωψ), seule la pression
    change. L'écart restant est l'erreur de maillage, d'ordre 2."""
    gap = []
    for n in (16, 32):
        U = []
        for omega in (0.0, 1.0):
            mesh = _rect(n)
            s = Solver2D(mesh, 0.01, {p.name: {"type": "wall", "U": [float(p.name == "top"), 0.0]}
                                      for p in mesh.patches},
                         rotation={"omega": omega, "center": [0.5, 0.5]} if omega else None,
                         settings=Settings(algorithm=algorithm, tol=1e-7, max_iter=1000))
            assert s.run_steady()
            U.append(s.U)
        gap.append(np.abs(U[1] - U[0]).max())
    assert gap[1] < 0.006 and gap[1] < 0.3 * gap[0]


def test_imposed_pressures_are_static_and_relative():
    """Canal tournant, débit imposé : p = 0 (statique) sur toute la sortie, bien que r y varie."""
    mesh = _rect(16, x1=4.0)
    s = Solver2D(mesh, 0.05, {"left": {"type": "inlet", "U": [1.0, 0.0]}, "right": {"type": "outlet"},
                              "bottom": {"type": "wall"}, "top": {"type": "wall"}},
                 rotation={"omega": 2.0, "center": [-3.0, 0.5]}, settings=Settings(tol=1e-7, max_iter=300))
    assert s.run_steady()
    np.testing.assert_allclose(s.static_p_b()[s.patch_slices["right"]], 0.0, atol=1e-12)
    # le fluide est poussé vers la sortie : la pression d'entrée tombe d'environ ½Ω²(r₂² − r₁²) = 80
    assert s.static_p_b()[s.patch_slices["left"]].mean() == pytest.approx(-80.0, rel=0.15)


def _case(**extra):
    side = {"type": "wall"}
    return {"mesh": {"type": "rectangle", "x0": 0.0, "x1": 1.0, "y0": 0.0, "y1": 1.0, "nx": 4, "ny": 4},
            "physics": {"nu": 0.1}, "rotation": {"omega": 1.0},
            "boundary": {k: dict(side) for k in ("left", "right", "bottom", "top")}, **extra}


@pytest.mark.parametrize("change, message", [
    ({"rotation": {"omega": [0.0, 1.0, 0.0]}}, "l'axe est z"),
    ({"rotation": {"omega": 1.0, "rpm": 3.0}}, "l'un des deux"),
    ({"rotation": {"omega": 1.0, "center": [0.0]}}, "2 coordonnées"),
    ({"physics": {"nu": 0.1, "axisymmetric": True}}, "axisymétrique"),
    ({"rotation": {}, "boundary": {"left": {"type": "wall", "frame": "absolute"}}}, "sans objet"),
])
def test_impossible_rotations_are_refused_before_the_run(change, message):
    with pytest.raises(ValueError, match=message.replace("[", r"\[")):
        check_case(_case(**change))


def test_absolute_frame_is_for_imposed_velocities_only():
    cfg = _case()
    cfg["boundary"]["right"] = {"type": "outlet", "frame": "absolute"}
    with pytest.raises(ValueError, match="vitesse U imposée"):
        check_case(cfg)
    cfg["boundary"]["right"] = {"type": "farfield", "U": [1.0, 0.0]}
    with pytest.raises(ValueError, match="uniforme"):
        check_case(cfg)


def test_case_file_with_rpm_writes_static_and_reduced_pressure(tmp_path):
    from microrans.fv2d.case import run_case
    cfg = _case(rotation={"rpm": 60.0, "center": [0.5, 0.5]}, solver={"max_iter": 20})
    cfg["boundary"]["top"]["frame"] = "absolute"
    summary, s = run_case(cfg, out_dir=tmp_path, verbose=False, plot=False, return_solver=True)
    assert summary["rotation"]["omega"] == pytest.approx([0.0, 0.0, 2.0 * np.pi])
    f = s.fields()
    X = s.mesh.cell_centers - 0.5
    np.testing.assert_allclose(f["p"] - f["p_reduced"], 0.5 * (2 * np.pi) ** 2 * np.sum(X ** 2, axis=1))
    np.testing.assert_allclose(f["U_absolute"] - f["U"], 2 * np.pi * np.stack([-X[:, 1], X[:, 0]], axis=1))
    # paroi du haut fixe dans le repère absolu : vitesse relative −Ω×r
    top = s.patch_slices["top"]
    np.testing.assert_allclose(s.U_fixed[top][:, 0], np.pi, rtol=1e-12)
    assert "p_reduced" in (tmp_path / "fields.vtk").read_bytes().decode("latin1")


def _settles(make, t_end, scheme, tol=1e-6):
    """Écart, après un long calcul en temps à Δt adaptatif, avec la solution stationnaire du même cas."""
    ref, s = make(tol=1e-9, max_iter=3000), make(time_scheme=scheme, adjust_dt=True)
    assert ref.run_steady()
    s.run_transient(0.001, t_end)
    walls = s.kindP != 0                                       # parois, plans de symétrie, entrées
    assert np.abs(s.F_b[walls] - np.sum(s.U_fixed * s.fvm.Sb, axis=1)[walls]).max() < 1e-12   # étanche
    assert np.abs(s.U - ref.U).max() < tol * np.abs(ref.U).max()


@pytest.mark.parametrize("scheme", ["rk3", "ab2"])
def test_explicit_schemes_settle_on_the_rotating_steady_flow(scheme):
    """C63 : le gradient de pression f·n imposé à la paroi n'était pas équilibré par la force dans la
    projection explicite ; les parois fuyaient (cavité tournante : vitesse fausse de 25 %)."""
    mesh = _rect(12)
    _settles(lambda **o: Solver2D(mesh, 0.05, {p.name: {"type": "wall", "U": [float(p.name == "top"), 0.0]}
                                               for p in mesh.patches}, rotation={"omega": 2.0},
                                  settings=Settings(**o)), 12.0, scheme)


@pytest.mark.parametrize("scheme", ["rk3", "ab2"])
def test_explicit_schemes_settle_on_steady_natural_convection(scheme):
    """Même défaut sans rotation (C63) : Ra = 1e4, vitesse fausse de 31 %, flux de chaleur de +5.6 % en
    RK3 (jusqu'à +31 % selon T_ref), sans message."""
    mesh = _rect(12)
    b = {"left": {"type": "wall", "T": 0.5}, "right": {"type": "wall", "T": -0.5}, "top": {"type": "wall"},
         "bottom": {"type": "wall"}}
    _settles(lambda **o: Solver2D(mesh, 0.05, b, reference_velocity=1.0, energy={
        "Pr": 0.71, "beta": 1.0, "gravity": [0.0, -5.0], "T_ref": 0.3, "T0": 0.0},
        settings=Settings(**o)), 25.0, scheme)


def test_explicit_schemes_settle_with_a_tilted_porous_zone():
    """Même défaut (C63), zone poreuse anisotrope inclinée : débit à travers les plans de symétrie."""
    mesh = _rect(12, x1=2.0)
    b = {"left": {"type": "inlet", "U": [1.0, 0.0]}, "right": {"type": "outlet"},
         "bottom": {"type": "symmetry"}, "top": {"type": "symmetry"}}
    _settles(lambda **o: Solver2D(mesh, 0.05, b, porous=[{"x0": 0.5, "x1": 1.5, "y0": 0.0, "y1": 1.0,
                                                          "darcy": [40.0, 400.0], "angle": 45.0}],
                                  settings=Settings(**o)), 6.0, "rk3")


@pytest.mark.parametrize("scheme", ["rk1", "rk3"])
def test_adaptive_explicit_step_is_stable_next_to_the_axis(scheme):
    """C63 : Δt adaptatif sans le terme −ν u_r/r² ; axisymétrique, disque tournant : divergence."""
    mesh = _rect(16)
    b = {"left": {"type": "wall", "omega": 1.0}, "right": {"type": "wall"}, "top": {"type": "wall"},
         "bottom": {"type": "axis"}}
    _settles(lambda **o: Solver2D(mesh, 0.02, b, axisymmetric=True, swirl=True, reference_velocity=1.0,
                                  settings=Settings(**o)), 50.0, scheme)


def test_rotation_with_a_turbulence_model_is_flagged():
    cfg = _case(physics={"nu": 1e-4, "model": "sst"})
    assert any("ignore la rotation" in w for w in check_case(cfg))
    assert not any("rotation" in w for w in check_case(_case()))


def test_rotating_run_restarts_exactly(tmp_path):
    """Calcul en temps repris à mi-chemin : mêmes champs que d'une traite."""
    from microrans.fv2d.case import run_case

    def run(name, t_end, **initial):
        cfg = _case(rotation={"omega": 3.0}, solver={"mode": "transient", "dt": 0.02, "t_end": t_end},
                    initial=initial)
        cfg["boundary"]["top"]["U"] = [1.0, 0.0]
        return run_case(cfg, out_dir=tmp_path / name, verbose=False, plot=False, return_solver=True)[1]
    whole, half = run("a", 0.4), run("b", 0.2)
    end = run("c", 0.4, restart=str(tmp_path / "b" / "checkpoint.npz"))
    assert np.abs(half.U - whole.U).max() > 1e-4 and end.time == pytest.approx(0.4)
    assert (end.time_steps, whole.time_steps) == (10, 20)
    np.testing.assert_allclose(end.U, whole.U, atol=1e-13)
    np.testing.assert_allclose(end.static_p(), whole.static_p(), atol=1e-12)
