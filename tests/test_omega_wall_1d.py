"""Canal 1D : ω transporté sous la forme g = 1/√ω et ν_t aux faces en puissance de y (C71), comme en 2D (C66)."""
import numpy as np
import pytest

from microrans.cases import PulsatingForcing, run_rans_channel
from microrans.grid import channel_grid
from microrans.models import get_model
from microrans.solver import (TIME_SCHEMES_1D, explicit_dt_limit, model_diffusivities, solve_steady,
                              solve_unsteady)

RE = 395.0


@pytest.mark.parametrize("model", ["sst", "kw"])
def test_flow_rate_does_not_depend_on_the_first_node(model):
    """96 mailles, 1er noeud à y⁺ = 0.8 : débit du maillage fin à 0.5 % (avant : + 1.9 %)."""
    fine = run_rans_channel(model, RE, 384, 0.1).solution
    assert run_rans_channel(model, RE, 96, 0.8).solution.bulk_velocity == pytest.approx(fine.bulk_velocity, rel=5e-3)
    y, w = fine.grid.wall_distance, fine.state["omega"]      # sous-couche visqueuse : ω = 6ν/(β y²)
    r = w * getattr(fine.model, "beta1", 0.0708) * y * y / (6.0 * fine.nu)
    assert r[(y > 0.0) & (y * RE < 2.0)] == pytest.approx(1.0, abs=0.01)


def test_flow_rate_with_a_first_node_at_y_plus_5():
    """ν_t aux faces en puissance de y : débit de SA à 3 % (moyenne des deux noeuds : − 4.9 %)."""
    fine = run_rans_channel("sa", RE, 384, 0.1).solution.bulk_velocity
    assert run_rans_channel("sa", RE, 40, 5.0).solution.bulk_velocity == pytest.approx(fine, rel=0.03)


def test_same_flow_rate_as_the_2d_solver():
    from microrans.fv2d.solver import Settings, Solver2D
    from microrans.mesh2d.blocks import channel_mesh
    n, y1 = 96, 0.8                               # 2D : centre de la 1re maille à y₁ (1D : 1er noeud)
    mesh = channel_mesh(0.2, 2.0, 2, n, first_height=2.0 * y1 / RE)
    s = Solver2D(mesh, 1.0 / RE, {"bottom": {"type": "wall"}, "top": {"type": "wall"}}, model="kw",
                 body_force=(1.0, 0.0), reference_velocity=17.5, initial_U=(17.5, 0.0),
                 settings=Settings(max_iter=3000, tol=1e-7))
    assert s.run_steady()
    V = np.asarray(s.fvm.V)
    assert run_rans_channel("kw", RE, n, y1).solution.bulk_velocity == pytest.approx(
        V @ s.U[:, 0] / V.sum(), rel=2e-3)


@pytest.fixture(scope="module")
def channel():
    g = channel_grid(48, RE, 1.5)
    m = get_model("kw", g, 1.0 / RE)
    return g, m, solve_steady(m, g, 1.0 / RE, tol=1e-12)


@pytest.mark.parametrize("scheme", TIME_SCHEMES_1D)
def test_every_time_scheme_keeps_the_steady_solution(channel, scheme):
    """Implicites et explicites résolvent la même équation discrète que le calcul stationnaire."""
    g, m, st = channel
    dt = 0.01
    if scheme.startswith(("rk", "ab")):
        dt = 0.9 * explicit_dt_limit(g, *model_diffusivities(m, g, st.nu, st.U, st.state), scheme=scheme)
    end = solve_unsteady(m, g, st.nu, PulsatingForcing(1.0, 0.0, 1.0), st, t_end=20 * dt, dt=dt,
                         scheme=scheme).final
    assert np.abs(end.U - st.U).max() < 1e-7 * st.U.max()
    assert end.state["omega"] == pytest.approx(st.state["omega"], rel=1e-6)


def pulsed(channel, scheme, steps):
    """U et √(βω) y (≈ constant près de la paroi) après 0.2 h/u_τ de canal pulsé."""
    g, m, st = channel
    r = solve_unsteady(m, g, st.nu, PulsatingForcing(1.0, 10.0, 3.95), st, t_end=0.2, dt=0.2 / steps, scheme=scheme,
                       inner_tol=1e-13, max_inner=200).final
    return np.concatenate([r.U / 20.0, np.sqrt(m.beta * r.state["omega"][1:-1]) * g.wall_distance[1:-1]])


@pytest.fixture(scope="module")
def pulsed_reference(channel):
    return pulsed(channel, "sdirk3", 512)


@pytest.mark.parametrize("scheme,order,steps", [("euler", 1, 16), ("bdf2", 2, 16), ("cn", 2, 16), ("sdirk2", 2, 16),
                                                ("sdirk3", 3, 16), ("rk3", 3, 400)])
def test_temporal_order_with_a_transported_omega(channel, pulsed_reference, scheme, order, steps):
    """Canal turbulent pulsé, k-ω : l'ordre du schéma, sur U et sur ω, contre SDIRK3 à pas fin."""
    e = [np.abs(pulsed(channel, scheme, n) - pulsed_reference).max() for n in (steps, 2 * steps)]
    assert np.log2(e[0] / e[1]) == pytest.approx(order, abs=0.4)
