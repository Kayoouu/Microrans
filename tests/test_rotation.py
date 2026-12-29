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


@pytest.mark.parametrize("algorithm, omega", [("coupled", 1.0), ("coupled", 100.0), ("SIMPLEC", 1.0)])
def test_closed_2d_flow_does_not_depend_on_the_rotation(algorithm, omega):
    """2D fermé, masse volumique constante : Coriolis dérive d'un potentiel (2Ωψ), seule la pression
    change, exactement. Avec −2Ω×U des mailles (C63) : écart de 0.5 % à Ω = 1, 34 % à Ω = 100."""
    U = []
    for w in (0.0, omega):
        mesh = _rect(32)
        s = Solver2D(mesh, 0.01, {p.name: {"type": "wall", "U": [float(p.name == "top"), 0.0]}
                                  for p in mesh.patches},
                     rotation={"omega": w, "center": [0.5, 0.5]} if w else None,
                     settings=Settings(algorithm=algorithm, tol=1e-8, max_iter=1000))
        assert s.run_steady()
        U.append(s.U)
    assert np.abs(U[1] - U[0]).max() < 1e-6
    assert algorithm == "SIMPLEC" or s.iterations < 40


@pytest.mark.parametrize("dim, omega", [(2, 10.0), (3, 20.0)])
def test_simplec_converges_with_strong_rotation(dim, omega):
    """Pseudo-pas de temps borné par 1 / 2Ω : 630 et 403 itérations. Sans la borne, 1 500 ne suffisaient
    pas. SIMPLEC est le seul algorithme stationnaire en 3D."""
    box = {"x0": 0.0, "x1": 1.0, "y0": 0.0, "y1": 1.0, "nx": 16, "ny": 16, "type": "rectangle"}
    walls = {"top": {"type": "wall", "U": [1.0, 0.0]}}
    walls |= {k: {"type": "wall"} for k in ("left", "right", "bottom")}
    rot = {"omega": omega, "center": [0.5, 0.5]}
    if dim == 3:
        box |= {"type": "box", "x1": 4.0, "ny": 8, "z0": 0.0, "z1": 1.0, "nz": 8}
        walls = {k: {"type": "wall"} for k in ("bottom", "top", "back", "front")}
        walls |= {"left": {"type": "inlet", "U": [1.0, 0.0, 0.0]}, "right": {"type": "outlet", "p_mean": 0.0}}
        rot = {"omega": [0.0, omega, 0.0], "center": [-20.0, 0.5, 0.5]}
    s = Solver2D(build_mesh({"mesh": box}), 0.01, walls, rotation=rot,
                 settings=Settings(algorithm="SIMPLEC", tol=1e-6, max_iter=1000))
    assert s.run_steady()


@pytest.mark.parametrize("algorithm", ["coupled", "SIMPLEC"])
def test_mean_pressure_outlet_does_not_disturb_the_rotating_channel(algorithm):
    """Canal tournant, entrée et sortie : même vitesse qu'à l'arrêt (2D) si la sortie n'impose que la
    moyenne de p ; avec p uniforme, la sortie est déformée de 0.6 (Ω D / U = 0.5)."""
    mesh, U = build_mesh({"mesh": {"type": "rectangle", "x0": 0.0, "x1": 4.0, "y0": 0.0, "y1": 1.0,
                                   "nx": 32, "ny": 12}}), []
    for w, p in ((0.0, "p"), (0.5, "p_mean"), (0.5, "p")):
        s = Solver2D(mesh, 0.05, {"left": {"type": "inlet", "U": [1.0, 0.0]}, "right": {"type": "outlet", p: 7.0},
                                  "bottom": {"type": "wall"}, "top": {"type": "wall"}},
                     rotation={"omega": w, "center": [-20.0, 0.5]} if w else None,
                     settings=Settings(algorithm=algorithm, tol=1e-8, max_iter=1500))
        assert s.run_steady()
        U.append(s.U)
        if p == "p_mean":
            sl = s.patch_slices["right"]
            assert np.average(s.static_p_b()[sl], weights=s.fvm.magSb[sl]) == pytest.approx(7.0, abs=1e-6)
            assert np.ptp(s.static_p_b()[sl]) > 0.5
    assert np.abs(U[1] - U[0]).max() < 1e-4
    assert np.abs(U[2] - U[0]).max() > 0.3


@pytest.mark.parametrize("algorithm", ["coupled", "SIMPLEC"])
def test_outlet_pressure_level_changes_nothing(algorithm):
    """p = 1e5 en sortie (sans rotation) : arrêt sur une erreur avant C64, le champ partait de 0."""
    U = []
    for p in (0.0, 1.0e5):
        mesh = _rect(12, x1=4.0)
        s = Solver2D(mesh, 0.05, {"left": {"type": "inlet", "U": [1.0, 0.0]}, "right": {"type": "outlet", "p": p},
                                  "bottom": {"type": "wall"}, "top": {"type": "wall"}},
                     settings=Settings(algorithm=algorithm, tol=1e-6))
        assert s.run_steady()
        U.append((s.iterations, s.U))
    assert U[0][0] == U[1][0]
    np.testing.assert_allclose(U[1][1], U[0][1], atol=1e-8)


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


def test_models_that_ignore_the_rotation_are_flagged():
    for physics, flagged in (({"model": "kw"}, True), ({"model": "ke"}, True), ({"model": "sst"}, False),
                             ({"model": "sst", "model_options": {"rotation_correction": False}}, True),
                             ({"model": "sa"}, False), ({}, False)):
        cfg = _case(physics={"nu": 1e-4, **physics})
        assert any("ignore la rotation" in w for w in check_case(cfg)) == flagged, physics


def test_uniform_outlet_pressure_is_flagged_in_rotation():
    cfg = _case()
    cfg["boundary"]["right"] = {"type": "outlet", "p": 0.0}
    assert any("p_mean" in w for w in check_case(cfg))
    cfg["boundary"]["right"] = {"type": "outlet", "p_mean": 0.0}
    assert not any("p_mean" in w for w in check_case(cfg))


@pytest.mark.parametrize("sec, change, message", [
    ("mesh", {"radius": -1.0}, "radius"), ("mesh", {"n_side": 1}, "n_side"), ("mesh", {"core": 1.0}, "core"),
    ("mesh", {"center": [1.0]}, "center"), ("boundary", {"p_mean": "abc"}, "p_mean"),
    ("boundary", {"p_mean": float("nan")}, "p_mean"), ("boundary", {"p": "abc"}, "p = 'abc'"),
    ("options", {"rotation_correction": "oui"}, "true ou false")])
def test_impossible_values_of_the_new_keys_are_refused_before_the_run(sec, change, message):
    cfg = {"mesh": {"type": "disk", "extrude": {"z0": 0.0, "z1": 2.0, "nz": 4}},
           "physics": {"nu": 1e-3, "model": "sst"}, "rotation": {"omega": [0.0, 1.0, 0.0]},
           "boundary": {"wall": {"type": "wall"}, "back": {"type": "inlet", "U": [0.0, 0.0, 1.0]},
                        "front": {"type": "outlet", "p_mean": 0.0}}}
    assert check_case(cfg) == []
    if sec == "mesh":
        cfg["mesh"].update(change)
    elif sec == "boundary":
        cfg["boundary"]["front"] = {"type": "outlet", **change}
    else:
        cfg["physics"]["model_options"] = change
    with pytest.raises(ValueError, match=message):
        check_case(cfg)


def test_disk_mesh_area_quality_and_coarsening():
    from microrans.fv2d.fmg import coarsen_config
    cfg = {"mesh": {"type": "disk", "radius": 2.0, "center": [1.0, -3.0], "n_side": 8, "n_radial": 10,
                    "first_height": 0.01, "name": "trou"}}
    m = build_mesh(cfg)
    assert m.n_cells == 8 * 8 + 4 * 8 * 10 and [p.name for p in m.patches] == ["trou"]
    polygon = 0.5 * 32 * np.sin(2 * np.pi / 32) * 4.0          # 32 points sur le cercle, à peu près réguliers
    assert m.cell_volumes.sum() == pytest.approx(polygon, rel=2e-3)
    np.testing.assert_allclose(np.average(m.cell_centers, axis=0, weights=m.cell_volumes), [1.0, -3.0], atol=1e-12)
    h = np.sort(m.wall_distance)[:32]                           # centres des 32 mailles de paroi
    np.testing.assert_allclose(h, 0.005, rtol=0.25)
    cos = np.sum(m.d_PN * m.nf[:m.n_internal], axis=1) / np.linalg.norm(m.d_PN, axis=1)
    assert np.degrees(np.arccos(cos.min())) < 25.0
    assert coarsen_config(cfg, 1)["mesh"]["n_side"] == 4


# ---------------------------------------------------------------- conduite circulaire (laminaire)
@pytest.mark.parametrize("kl, re, ratio, tol", [(1e3, 100.0, 1.05115, 0.003), (1e5, 1000.0, 1.98836, 0.025)])
def test_rotating_pipe_laminar_friction(kl, re, ratio, tol):
    """Conduite (rayon 1) tournant autour d'un axe perpendiculaire, laminaire établi : frottement rapporté à
    Poiseuille, `ratio`, calculé par un code spectral indépendant (tools/validation/conduite_tournante.py) ;
    Ito et Nanbu (1971), mesures : 1.09 et 1.99. K_l = Re Ω d² / ν."""
    from microrans.mesh2d.disk import disk_mesh
    from microrans.mesh3d import extrude
    nu = 2.0 / re
    mesh = extrude(disk_mesh(1.0, 8, 8, first_height=0.02), 0.0, 0.2, 1, periodic=[("back", "front")])
    s = Solver2D(mesh, nu, {"wall": {"type": "wall"}}, rotation={"omega": [0.0, kl / re * nu / 4.0, 0.0]},
                 body_force=(0.0, 0.0, 8.0 * nu * ratio), initial_U=(0.0, 0.0, 1.0), reference_velocity=1.0,
                 settings=Settings(tol=1e-6, max_iter=1000))
    assert s.run_steady()
    V = mesh.cell_volumes
    assert np.sum(s.U[:, 2] * V) / np.sum(V) == pytest.approx(1.0, abs=tol)


# ---------------------------------------------------------------- turbulence : correction de Spalart-Shur
@pytest.mark.parametrize("omega", [0.0, 0.7])
def test_rotation_factor_matches_the_formula_in_both_frames(omega):
    """Écoulement circulaire u_θ = a r + b / r (repère fixe). s = ½(u' − u/r), w = ½(u' + u/r) :
    S² = 4s², W² = 4w², 2 W_ik S_jk DS_ij/Dt = 8 w s² u/r. Vu d'un repère tournant : même valeur."""
    c, a, b = np.array([0.3, -0.2]), 1.0, 0.2
    mesh = build_mesh({"mesh": {"type": "ogrid", "n_around": 96, "n_radial": 24, "farfield_radius": 1.0,
                                "first_height": 0.02},
                       "bodies": [{"type": "circle", "center": list(c), "radius": 0.5, "name": "int"}]})
    r2 = "((x - 0.3)**2 + (y + 0.2)**2)"
    wall = [f"-(y + 0.2)*({a - omega} + {b}/{r2})", f"(x - 0.3)*({a - omega} + {b}/{r2})"]
    s = Solver2D(mesh, 0.1, {p.name: {"type": "wall", "U": wall} for p in mesh.patches}, reference_velocity=1.0,
                 rotation={"omega": omega, "center": list(c)} if omega else None)
    X = mesh.cell_centers - c
    r = np.hypot(*X.T)
    s.U = np.stack([-X[:, 1], X[:, 0]], axis=1) * (a - omega + b / r ** 2)[:, None]
    s.F_i, s.F_b = s.face_flux(s.U), np.sum(s.U_fixed * s.fvm.Sb, axis=1)
    f = s.flow().rotation_factor(lambda s2, w2: 0.0 * s2 + 1.0, 2.0)
    sh, w, q = -b / r ** 2, a, a + b / r ** 2
    star = np.abs(sh) / np.abs(w)
    exact = 4.0 * star / (1.0 + star) * (1.0 - np.arctan(2.0 * 8.0 * w * sh ** 2 * q)) - 1.0
    inside = (r > 0.56) & (r < 0.94)
    assert np.abs(f - exact)[inside].max() < 0.02 * np.ptp(exact)


def _turbulent_channel(model, f, ny=48, **options):
    """Canal (demi-hauteur 1) à Re_b = 20 000, 2Ωh/U = 0.45, poussé par la force f ; frottement (u_τ) des
    parois instable (basse) et stable (haute) rapporté à 0.05 (canal fixe : u_τ = 0.0500 U)."""
    from microrans.mesh2d import channel_mesh
    nu = 1.0 / 20000.0
    mesh = channel_mesh(2.0, 2.0, 2, ny, first_height=0.5 * nu / 0.05)
    s = Solver2D(mesh, nu, {"bottom": {"type": "wall"}, "top": {"type": "wall"}}, model=model,
                 model_options=options, rotation={"omega": 0.225}, body_force=(f, 0.0), initial_U=(1.0, 0.0),
                 reference_velocity=1.0, settings=Settings(tol=1e-6))
    assert s.run_steady()
    F = s.forces()
    tau = [abs(F[k]["viscous"][0]) / 2.0 for k in ("bottom", "top")]
    assert sum(tau) == pytest.approx(2.0 * f, rel=2e-3)     # C64 : 7 % d'écart, Coriolis poussait le fluide
    V = mesh.cell_volumes
    return [np.sqrt(t) / 0.05 for t in tau], np.sum(s.U[:, 0] * V) / np.sum(V)


def test_sst_in_a_rotating_channel_against_dns():
    """Simulation directe (Brethouwer 2017) à ce débit : 0.988 et 0.594. Mesuré ici : 0.92 et 0.575 (SST),
    0.79 et 0.385 (SA). Sans la correction, SST ne voit pas la rotation : deux parois identiques."""
    (low, high), Ub = _turbulent_channel("sst", 0.00148)
    assert Ub == pytest.approx(1.0, abs=0.02)
    assert low == pytest.approx(0.988, rel=0.09) and high == pytest.approx(0.594, rel=0.06)
    (low, high), _ = _turbulent_channel("sst", 0.0025, rotation_correction=False)
    assert low == pytest.approx(high, rel=1e-3)


def test_sa_correction_has_the_right_sign_in_a_rotating_channel():
    (low, high), Ub = _turbulent_channel("sa", 0.00097)
    assert Ub == pytest.approx(1.0, abs=0.03)
    assert 1.5 < low / high < 2.5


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


# ---------------------------------------------------------------- thermique et flottabilité centrifuge
def _triangles(h, **domain):
    return build_mesh({"mesh": {"type": "unstructured", "h_max": h, "h_surface": h}, "domain": {
        "type": "rectangle", "x0": 0.0, "x1": 1.0, "y0": 0.0, "y1": 1.0, **domain}})


@pytest.mark.parametrize("omega", [10.0, 100.0])
def test_closed_flow_on_triangles_does_not_depend_on_the_rotation(omega):
    """C65 : sur maillage asymétrique, Coriolis et le gradient de pression n'avaient pas le même opérateur ;
    vitesse fausse de 5 % à Ω = 10, de 50 % à Ω = 100, sans message."""
    U, mesh = [], _triangles(0.1)
    for w in (0.0, omega):
        s = Solver2D(mesh, 0.01, {p.name: {"type": "wall", "U": ["4*x*(1-x)*(y > 0.999)", 0.0]} for p in mesh.patches},
                     rotation={"omega": w, "center": [0.5, 0.5]} if w else None, reference_velocity=1.0,
                     settings=Settings(algorithm="coupled", tol=1e-9, max_iter=200))
        assert s.run_steady()
        U.append(s.U)
    assert np.abs(U[1] - U[0]).max() < 1e-7


@pytest.mark.parametrize("dim, triangles", [(2, False), (2, True), (3, False)])
def test_uniform_temperature_in_rotation_only_changes_the_pressure(dim, triangles):
    """T uniforme ≠ T_ref : la flottabilité centrifuge dérive d'un potentiel, le fluide reste au repos ;
    p = (1 − β(T − T_ref)) ½|Ω×r|² + cte."""
    mesh = _triangles(0.2) if triangles else _rect(6) if dim == 2 else _box((4, 4, 4), [])
    omega = 30.0 if dim == 2 else [1.0, -2.0, 2.0]
    s = Solver2D(mesh, 0.01 if dim == 2 else 0.03, {p.name: {"type": "wall", "T": 2.0} for p in mesh.patches},
                 body_force=(0.0,) * dim, initial_U=(0.0,) * dim, rotation={"omega": omega}, reference_velocity=1.0,
                 energy={"beta": 0.1, "T0": 2.0}, settings=Settings(
                     algorithm="coupled" if dim == 2 else "SIMPLEC", max_iter=150, tol=1e-30))
    s.run_steady()
    assert np.abs(s.U).max() < 1e-8
    p = s.static_p() - 0.8 * s.rot.potential(mesh.cell_centers)
    assert np.ptp(p) < 1e-6 * np.ptp(s.static_p())


@pytest.mark.parametrize("dim", [2, 3])
def test_far_from_the_axis_centrifugal_buoyancy_is_gravity(dim):
    """Cavité chauffée latéralement à R = 1000 L de l'axe, Ω²R = g : même Nusselt qu'avec la pesanteur."""
    bdt, Nu = 0.025, []                       # Ω²R = 40 : bien distinct de la pesanteur par défaut (9.81)
    mesh = _rect(16) if dim == 2 else _box((16, 16, 2), [["back", "front"]])
    for rot in (False, True):
        c = [0.5, 1000.5] if dim == 2 else [0.5, 1000.5, 0.5]
        w = np.sqrt(40.0 / 1000.0)
        g = {} if rot else {"gravity": (0.0, -40.0, 0.0)[:dim]}
        s = Solver2D(mesh, np.sqrt(0.71e-4), {"left": {"type": "wall", "T": 1.0}, "right": {"type": "wall", "T": 0.0},
                                              "bottom": {"type": "wall"}, "top": {"type": "wall"}},
                     body_force=(0.0,) * dim, initial_U=(0.0,) * dim,
                     energy={"Pr": 0.71, "beta": bdt, "T_ref": 0.5, **g}, reference_velocity=1.0,
                     rotation={"omega": w if dim == 2 else [0.0, 0.0, w], "center": c} if rot else None,
                     settings=Settings(tol=1e-7, max_iter=2000))
        assert s.run_steady()
        Nu.append(s.wall_heat_flux("left")[1].mean() / (s.nu / 0.71))
    assert abs(Nu[0]) == pytest.approx(2.24, rel=0.03)
    assert Nu[1] == pytest.approx(Nu[0], rel=2e-3)


@pytest.mark.parametrize("scheme", ["backward", "rk3"])
def test_time_schemes_settle_on_steady_centrifugal_convection(scheme):
    mesh = _rect(12)
    b = {"left": {"type": "wall", "T": 0.5}, "right": {"type": "wall", "T": -0.5}, "top": {"type": "wall"},
         "bottom": {"type": "wall"}}
    _settles(lambda **o: Solver2D(mesh, 0.05, b, reference_velocity=1.0, energy={"Pr": 0.71, "beta": 0.1},
                                  rotation={"omega": 3.0, "center": [0.5, 3.0]}, settings=Settings(**o)), 15.0, scheme)


def test_centrifugal_compression_heats_the_fluid():
    """Canal radial adiabatique de r = 1 à 2 : c_p T − ½|Ω×r|² se conserve, ΔT = Ω²(r2² − r1²) / 2 c_p."""
    mesh = _rect(10, x0=1.0, x1=2.0, y0=-0.1, y1=0.1)
    s = Solver2D(mesh, 1e-3, {"left": {"type": "inlet", "U": [1.0, 0.0], "T": 5.0},
                              "right": {"type": "outlet", "p_mean": 0.0}, "bottom": {"type": "wall"},
                              "top": {"type": "wall"}}, rotation={"omega": 10.0},
                 energy={"Pr": 1000.0, "cp": 50.0}, reference_velocity=1.0, settings=Settings(tol=1e-7))
    assert s.run_steady()
    F = s.F_b[s.patch_slices["right"]]
    assert F @ s.boundary_T(s.T)[s.patch_slices["right"]] / F.sum() - 5.0 == pytest.approx(2.9988, abs=5e-4)


@pytest.mark.parametrize("source, flow, temp", [(-0.1, 1.16603, -0.82299), (0.1, 0.36499, None)])
def test_heated_rotating_pipe_against_a_spectral_code(source, flow, temp):
    """Conduite radiale (Re ≈ 200, 2Ωd/U ≈ 0.5, R = 25 d), chaleur uniforme, paroi à T = 0 : débit et
    température de mélange d'un code spectral indépendant (tools/validation/thermique_tournante.py).
    Sans flottabilité, le débit serait 0.844 dans les deux cas."""
    from microrans.mesh2d.disk import disk_mesh
    from microrans.mesh3d import extrude
    nu = 0.01
    m = extrude(disk_mesh(1.0, 8, 8, first_height=0.04), 0.0, 0.2, 1, periodic=[("back", "front")])
    z0 = 0.1 - 0.5 * float(m.shift[np.abs(m.shift[:, 2]) > 0][0, 2])    # accélération moyenne à R = 50
    s = Solver2D(m, nu, {"wall": {"type": "wall", "T": 0.0}}, body_force=(0.0, 0.0, 0.104),
                 rotation={"omega": [0.0, 0.25, 0.0], "center": [0.0, 0.0, z0 - 50.0]}, initial_U=(0.0, 0.0, 1.0),
                 reference_velocity=1.0, energy={"Pr": 0.7, "beta": 0.02, "source": source},
                 settings=Settings(tol=1e-6, max_iter=2000))
    assert s.run_steady()
    V = m.cell_volumes / m.cell_volumes.sum()
    d = V @ s.U[:, 2]
    assert d == pytest.approx(flow, rel=0.025)
    assert temp is None or (V @ (s.U[:, 2] * s.T)) / d == pytest.approx(temp, rel=0.01)


@pytest.mark.parametrize("change, message", [
    ({"energy": {"beta": 0.01, "gravity": [0.0, -9.81]}}, "parallèle à l'axe"),
    ({"energy": {"cp": 0.0}}, "cp"), ({"energy": {"cp": "air"}}, "cp")])
def test_impossible_thermal_keys_in_rotation_are_refused(change, message):
    with pytest.raises(ValueError, match=message):
        check_case(_case(**change))
    check_case(_case(energy={"beta": 0.01, "cp": 1005.0}))
    check_case(_case(energy={"gravity": [0.0, -9.81]}))                 # sans β : pas de flottabilité


def test_what_the_rotating_thermal_model_neglects_is_said(tmp_path):
    from microrans.fv2d.case import run_case
    from microrans.fv2d.unused import unused
    hot = {"energy": {"beta": 0.003, "T_ref": 300.0, "T0": 300.0}, "rotation": {"omega": 1000.0, "center": [0.5, -0.5]},
           "solver": {"max_iter": 2}}
    cfg = _case(**hot)
    cfg["boundary"]["top"]["T"] = 400.0
    text = " ".join(run_case(cfg, out_dir=tmp_path, verbose=False, plot=False)["warnings"])
    assert "cp absent" in text and "Boussinesq" in text
    cfg["energy"]["cp"] = 1005.0
    text = " ".join(run_case(cfg, out_dir=tmp_path, verbose=False, plot=False)["warnings"])
    assert "cp absent" not in text and "masse volumique supposée constante" in text
    cfg.pop("rotation")
    assert any("[energy] cp" in w for w in unused(cfg, "incompressible", 2))


def _strong_rotation(**settings):
    """Canal plan SST, 2Ωh/U = 0.9, Re_b = 20 000 : f_r1 fait passer la production de 0 à 1.25 fois sa valeur au cœur."""
    from microrans.mesh2d.blocks import channel_mesh
    nu = 1.0 / 20000.0
    m = channel_mesh(2.0, 2.0, 2, 64, first_height=0.5 * nu / 0.05)
    return Solver2D(m, nu, {"bottom": {"type": "wall"}, "top": {"type": "wall"}}, model="sst", body_force=(0.000789, 0.0),
                    initial_U=(1.0, 0.0), rotation={"omega": 0.45}, reference_velocity=1.0,
                    settings=Settings(tol=1e-6, max_iter=1000, **settings))


def test_a_run_that_goes_round_in_circles_lowers_its_relaxation(tmp_path):
    """Avec relax_U = 1 et relax_turb = 0.5 (choix automatiques), les résidus tournent sans fin vers 5e-4 ; baissées
    pendant le calcul, ils convergent (698 itérations). Une valeur donnée par l'utilisateur n'est jamais changée."""
    s = _strong_rotation()
    assert s.run_steady()
    fixed = _strong_rotation(relax_U=1.0, relax_turb=0.5)
    fixed.run_steady(max_iter=300)
    assert (fixed.settings.relax_U, fixed.settings.relax_turb) == (1.0, 0.5)
    from microrans.fv2d.restart import load_checkpoint, save_checkpoint
    r = _strong_rotation()
    load_checkpoint(r, save_checkpoint(s, tmp_path / "c.npz"))
    assert (r.relax_cuts, r.settings.relax_U, r.settings.relax_turb) == (1, 0.9, s.settings.relax_turb)


def test_a_slow_but_steady_convergence_keeps_its_relaxation():
    """Canal périodique en SIMPLEC : la convergence est lente mais en ligne droite. Une sous-relaxation plus forte
    l'allongerait."""
    from microrans.mesh2d.blocks import channel_mesh
    s = Solver2D(channel_mesh(2.0, 2.0, 2, 32, first_height=2e-3), 1.0 / 395.0, {k: {"type": "wall"} for k in ("bottom", "top")},
                 model="sst", body_force=(1.0, 0.0), settings=Settings(algorithm="SIMPLEC", tol=1e-7, max_iter=600))
    s.run_steady()
    assert s.iterations > 300 and s.relax_cuts == 0


# ---------------------------------------------------------------- turbulence produite par la flottabilité (G_k, C68)
@pytest.mark.parametrize("rotating", [False, True])
def test_buoyant_production_matches_its_formula(rotating):
    """Champs linéaires : u_i'T' = −C_θ k/ε (⅔ k δ_ij − 2 ν_t S_ij) ∂_jT, G_k = −β g_i u_i'T' ; g = ω² r en rotation.
    Fluide chaud au-dessus : G_k < 0 (la stratification stable amortit la turbulence)."""
    G, dT, nut, k, w = np.array([[0.3, 0.8], [-0.5, -0.3]]), np.array([0.2, 0.7]), 0.05, 0.4, 3.0
    mesh = _rect(8)
    s = Solver2D(mesh, 0.01, {p.name: {"type": "wall", "T": 0.0} for p in mesh.patches}, model="sst",
                 model_options={"buoyancy_production": True}, reference_velocity=1.0,
                 energy={"Pr": 0.71, "beta": 0.6, "gravity": [0.0, 0.0] if rotating else [0.0, -5.0]},
                 rotation={"omega": 2.0, "center": [0.3, -1.0]} if rotating else None)
    X = mesh.cell_centers
    s.U, s.T = X @ G.T, X @ dT
    one = np.ones(mesh.n_cells)
    got = s.flow().buoyancy_production(k * one, w * one, nut * one, 0.09, 0.3)
    flux = -0.3 / (0.09 * w) * (2.0 / 3.0 * k * np.eye(2) - nut * (G + G.T)) @ dT
    g = 4.0 * (X - [0.3, -1.0]) if rotating else np.array([[0.0, -5.0]])
    inside = np.abs(X - 0.5).max(axis=1) < 0.35
    assert got[inside] == pytest.approx((-0.6 * (g @ flux) * one)[inside], rel=1e-10)
    assert rotating or got[inside].max() < 0.0


def test_buoyant_production_is_optional_and_independent_of_the_units():
    def run(f, **options):
        mesh = _rect(12)
        s = Solver2D(mesh, 1e-4 * f, {"left": {"type": "wall", "T": 1.0}, "right": {"type": "wall", "T": 0.0},
                                      "top": {"type": "wall", "U": [f, 0.0]}, "bottom": {"type": "wall"}},
                     model="sst", model_options=options, reference_velocity=f,
                     rotation={"omega": f, "center": [0.5, 3.0]}, energy={"Pr": 0.71, "beta": 0.5, "gravity": [0.0, 0.0]},
                     settings=Settings(max_iter=25))
        s.run_steady()
        return s
    a, b, off, default = (run(1.0, buoyancy_production=True), run(4.0, buoyancy_production=True),
                          run(1.0, buoyancy_production=False), run(1.0))
    assert np.array_equal(a.T, b.T) and np.array_equal(16.0 * a.state["k"], b.state["k"])
    assert np.array_equal(off.T, default.T) and np.abs(a.state["k"] - off.state["k"]).max() > 1e-3 * off.state["k"].max()
