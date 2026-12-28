"""Loi de paroi thermique (Kader 1981 ; C47) et relaxation de la température passive."""
import numpy as np
import pytest

from microrans.fv2d import Settings, Solver2D
from microrans.mesh2d import channel_mesh

RE_TAU = 2000.0


def _channel(wall, Pr=0.71, y1=50.0, ny=24, treatment="wall_function", source=1.0, top=None,
             **kw):
    """Canal périodique Re_τ = 2000, 1re cellule à y⁺ = y1 ; source de chaleur uniforme évacuée
    par les parois."""
    m = channel_mesh(1.0, 2.0, 2, ny, first_height=2 * y1 / RE_TAU)
    s = Solver2D(m, 1 / RE_TAU, {"bottom": {"type": "wall", **wall},
                                 "top": {"type": "wall", **(top or wall)}},
                 model="sst", body_force=(1.0, 0.0), initial_U=(20.0, 0.0),
                 turbulence_inflow={"intensity": 0.05, "viscosity_ratio": 50.0},
                 energy={"Pr": Pr, "source": source},
                 settings=Settings(wall_treatment=treatment), **kw)
    return s, s.run_steady(max_iter=1000, tol=1e-8)


def _bulk(s, f):
    w = s.U[:, 0] * s.mesh.cell_volumes
    return float(np.sum(w * f) / np.sum(w))


def _gnielinski(s, Pr):
    Re = 4 * _bulk(s, np.ones(s.mesh.n_cells)) * np.average(
        s.U[:, 0], weights=s.mesh.cell_volumes) * RE_TAU          # D_h = 4 h
    f8 = (0.79 * np.log(Re) - 1.64) ** -2 / 8
    return f8 * (Re - 1000) * Pr / (1 + 12.7 * np.sqrt(f8) * (Pr ** (2 / 3) - 1))


@pytest.mark.parametrize("Pr", [0.71, 7.0])
@pytest.mark.parametrize("y1", [30.0, 80.0])
def test_wall_function_heat_flux(Pr, y1):
    """Nusselt à y⁺ = 30 et 80 contre Gnielinski (±10 %). Avant : diffusivité moléculaire à la
    paroi, Nusselt jusqu'à 10 fois trop faible, « convergé » et sans message."""
    s, ok = _channel({"T": 0.0}, Pr, y1)
    assert ok
    assert np.mean(s.wall_heat_flux("bottom")[1]) == pytest.approx(-1.0, rel=1e-4)
    Nu = 4 * RE_TAU * Pr / _bulk(s, s.T)                          # q = 1
    assert Nu == pytest.approx(_gnielinski(s, Pr), rel=0.10)


def test_wall_function_imposed_flux_gives_the_matching_wall_temperature():
    """Flux q = −1 en bas, T = 0 en haut, source 1 : solution symétrique, donc T = 0 en bas
    aussi si la température de paroi vient de la même loi que le flux."""
    s, ok = _channel({"q": -1.0}, top={"T": 0.0})
    Tw, q = s.wall_heat_flux("bottom")
    assert ok
    np.testing.assert_allclose(q, -1.0, rtol=1e-10)
    assert np.abs(Tw).max() < 1e-3 * _bulk(s, s.T)
    y = s.mesh.cell_centers[:, 1]
    np.testing.assert_allclose(np.sort(s.T[y < 1.0]), np.sort(s.T[y > 1.0]), rtol=1e-3)


def test_scalar_and_temperature_share_the_wall_law():
    s, _ = _channel({"T": 0.0, "scalars": {"c": 0.0}},
                    scalars={"c": {"diffusivity": 1 / RE_TAU / 0.71, "Sc_t": "kays-crawford",
                                    "source": 1.0}})
    np.testing.assert_allclose(s.scalars["c"], s.T, rtol=1e-4)
    f = s.scalar_fluxes("c")
    assert f["bottom"]["flux"] + f["top"]["flux"] == pytest.approx(f["source_total"], rel=1e-4)


def test_passive_temperature_does_not_slow_convergence():
    """Sans flottabilité, relax_T = 1 (avant : 0.9, 2 049 itérations au lieu de 197)."""
    s, ok = _channel({"T": 0.0}, y1=0.5, ny=48, treatment="resolved")
    assert ok and s.iterations < 300


# ---------------------------------------------------------------- flux affichés = flux des équations
def _box_triangles(h):
    from microrans.mesh2d import Rectangle, triangulate
    noms = dict(left="g", right="d", bottom="b", top="h")
    return triangulate(Rectangle(0, 0, 2.0, 1.0, names=noms), h, [])


def test_displayed_heat_flux_is_the_imposed_one_on_triangles():
    """q affiché 0.050 à 0.102 pour 0.05 imposé, et non nul sur la paroi adiabatique, de C37 à
    C50 : T_paroi au centre de la face mêlée à la distance du pied de la perpendiculaire."""
    m, w = _box_triangles(0.15), {"type": "wall"}
    s = Solver2D(m, 0.01, {"g": {**w, "T": 0.0}, "d": {**w, "T": 1.0}, "b": {**w, "q": 0.05},
                           "h": w}, energy={"Pr": 0.7, "beta": 0.0})
    s.run_steady(max_iter=200, tol=1e-10)
    q = {p: s.wall_heat_flux(p)[1] for p in "gdbh"}
    assert np.allclose(q["b"], 0.05, rtol=1e-12) and np.abs(q["h"]).max() < 1e-15
    total = sum(np.sum(q[p] * s.fvm.magSb[s.patch_slices[p]]) for p in "gdbh")
    assert abs(total) < 1e-9


def test_temperature_and_flux_formulas_balance_on_triangles():
    """T et q en formules (refusées avant C50) ; paroi à T variable : le flux affiché, avec le
    complément de l'équation, équilibre exactement celui des autres parois."""
    m, w = _box_triangles(0.15), {"type": "wall"}
    s = Solver2D(m, 0.01, {"g": w, "d": w, "b": {**w, "q": "0.05*x"}, "h": {**w, "T": "x"}},
                 energy={"Pr": 0.7, "beta": 0.0})
    s.run_steady(max_iter=300, tol=1e-10)
    total = {p: np.sum(s.wall_heat_flux(p)[1] * s.fvm.magSb[s.patch_slices[p]]) for p in "bh"}
    assert abs(total["b"] - 0.1) < 1e-12 and abs(total["b"] + total["h"]) < 1e-9
