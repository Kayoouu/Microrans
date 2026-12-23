"""Parois tournantes : couple et frottement contre l'écoulement de Taylor-Couette (solution
exacte, newtonien et loi puissance) ; C45 et C46 de docs/audit_utilisateur.md."""
import csv

import numpy as np
import pytest

from microrans.fv2d.case import run_case

RI, RO, OM = 0.5, 1.0, 1.0


def _exact(K, n):
    """Couple par unité de longueur entre cylindres, intérieur tournant à OM, loi τ = K γ̇ⁿ."""
    C = K * (2 * OM / (n * (RI ** (-2 / n) - RO ** (-2 / n)))) ** n
    return 2 * np.pi * C, lambda r: r * (n / 2) * (C / K) ** (1 / n) * (
        r ** (-2 / n) - RO ** (-2 / n))


def _fluid(K, n):
    ph = {"reference_velocity": 0.5, "reference_length": 0.5}
    if n == 1.0:
        return {**ph, "nu": K}
    return {**ph, "viscosity": {"model": "power_law", "K": K, "n": n}}


def _plane(tmp_path, n=1.0, extrude=None):
    c = {"mesh": {"type": "ogrid", "n_around": 64, "n_radial": 16, "farfield_radius": RO,
                  "first_height": (RO - RI) / 16},
         "bodies": [{"type": "circle", "radius": RI, "name": "cyl"}], "physics": _fluid(0.1, n),
         "boundary": {"cyl": {"type": "wall", "U": ["-y", "x"]}, "farfield": {"type": "wall"}},
         "solver": {"max_iter": 200, "tol": 1e-8}}
    if extrude:
        c["mesh"]["extrude"] = extrude
        c["boundary"]["cyl"]["U"].append(0.0)
        c["boundary"].update(back={"type": "symmetry"}, front={"type": "symmetry"})
    return run_case(c, out_dir=tmp_path, verbose=False, plot=False, return_solver=True)


@pytest.mark.parametrize("n", [1.0, 0.5, 1.5])
def test_torque_of_a_rotating_cylinder(tmp_path, n):
    """Avant : ν ∂U/∂n seul, couple −36 % (n = 1), et « non convergé » (effort net nul)."""
    T, u = _exact(0.1, n)
    s, sol = _plane(tmp_path, n)
    assert s["converged"]
    r = np.hypot(*sol.mesh.cell_centers.T)
    x, y = sol.mesh.cell_centers.T
    ut = (x * sol.U[:, 1] - y * sol.U[:, 0]) / r
    assert np.abs(ut - u(r)).max() < 0.01                 # vitesse de paroi 0.5
    assert sol.moment("cyl") == pytest.approx(T, rel=0.035)      # convention horaire
    assert sol.moment("farfield") == pytest.approx(-T, rel=0.035)
    # wall_cyl.csv : mêmes efforts, frottement tangentiel τ = T / (2π R²)
    with open(tmp_path / "wall_cyl.csv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    tau = np.array([abs(float(q["tau_w"])) for q in rows])
    assert tau.mean() == pytest.approx(T / (2 * np.pi * RI ** 2), rel=0.035)


@pytest.mark.parametrize("n", [1.0, 0.5, 1.5])
def test_swirl_torque_non_newtonian(tmp_path, n):
    """Rotation propre et loi puissance : ν de paroi au cisaillement de u_θ et terme ∂ν/∂r
    (avant : couple × 480 pour n = 0.5, ÷ 100 pour n = 1.5, « convergé » ; n = 1 : témoin)."""
    T, u = _exact(0.1, n)
    c = {"mesh": {"type": "rectangle", "x0": 0.0, "x1": 0.1, "y0": RI, "y1": RO, "nx": 2, "ny": 32,
                  "names": {"left": "z0", "right": "z1", "bottom": "in", "top": "out"}},
         "physics": {**_fluid(0.1, n), "axisymmetric": True, "swirl": True},
         "boundary": {"z0": {"type": "symmetry"}, "z1": {"type": "symmetry"},
                      "in": {"type": "wall", "omega": OM}, "out": {"type": "wall"}},
         "solver": {"max_iter": 300, "tol": 1e-8}}
    s, sol = run_case(c, out_dir=tmp_path, verbose=False, plot=False, return_solver=True)
    assert s["converged"]
    assert np.abs(sol.scalars["U_theta"] - u(sol.mesh.cell_centers[:, 1])).max() < 0.003
    assert sol.torque("in") / 0.1 == pytest.approx(-T, rel=0.005)
    assert sol.torque("out") / 0.1 == pytest.approx(T, rel=0.005)


def test_torque_same_in_3d(tmp_path):
    flat = _plane(tmp_path)[1].moment("cyl")
    sol = _plane(tmp_path, extrude={"z0": 0.0, "z1": 0.2, "nz": 2})[1]
    assert sol.moment("cyl") / 0.2 == pytest.approx(flat, rel=1e-6)


def test_wall_function_sees_the_swirl_velocity():
    """Loi de paroi : vitesse relative totale, u_θ comprise (avant : axiale seule, frottement
    laminaire sur une paroi qui tourne dans un fluide au repos axial)."""
    from microrans.fv2d import Settings, Solver2D
    from microrans.mesh2d import rectangle_mesh
    m = rectangle_mesh(0.0, 1.0, 0.5, 1.0, 2, 8, names={"left": "z0", "right": "z1",
                                                        "bottom": "in", "top": "out"})
    s = Solver2D(m, 1e-5, model="sst", reference_velocity=1.0, axisymmetric=True, swirl=True,
                 settings=Settings(wall_treatment="wall_function"),
                 boundaries={"z0": {"type": "symmetry"}, "z1": {"type": "symmetry"},
                             "in": {"type": "wall", "omega": 2.0}, "out": {"type": "wall"}})
    s._update_wall_function()
    sl = s.patch_slices["in"]
    np.testing.assert_allclose(s.u_tau_wall[sl], s._spalding_u_tau(np.ones(2), s.fvm.dperp[sl]))
    assert s.nu_wall[sl].min() > 5 * s.nu
