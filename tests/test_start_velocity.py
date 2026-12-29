"""C73 : sans [initial] U, un calcul stationnaire part de la vitesse du champ lointain, pas du repos."""
import copy

import numpy as np

from microrans.fv2d.case import build_solver

CYL = {"mesh": {"type": "ogrid", "n_around": 24, "n_radial": 12, "first_height": 0.05, "farfield_radius": 10.0},
       "bodies": [{"type": "circle", "radius": 0.5, "name": "cyl"}],
       "physics": {"model": "laminar", "reynolds": 20.0, "angle_of_attack": 30.0},
       "boundary": {"cyl": {"type": "wall"}, "farfield": {"type": "farfield", "U": [2.0, 0.0]}}}


def start(**sections):
    return np.asarray(build_solver({**copy.deepcopy(CYL), **sections}).U)


def test_default_start_is_the_far_field():
    assert np.allclose(start(), [2.0 * np.cos(np.pi / 6), 1.0])                     # incidence comprise
    assert np.all(start(initial={"U": [0.0, 0.0]}) == 0.0)                          # demandé : respecté
    assert np.allclose(start(initial={"perturbation": 0.0})[:, 1], 1.0)
    # instationnaire : l'état initial fait partie du problème posé
    assert np.all(start(solver={"mode": "unsteady", "dt": 0.1, "t_end": 0.1}) == 0.0)


def test_hybrid_airfoil_starts_without_huge_velocities():
    """NACA 2412, 3°, Re = 2e6, maillage grossier de l'assistant : parti du repos, |U| atteignait 100 fois l'amont."""
    from microrans import assistant
    c = {"mesh": {"type": "hybrid"}, "bodies": [{"type": "naca", "code": "2412", "name": "aile"}],
         "physics": {"model": "sa", "reynolds": 2e6, "angle_of_attack": 3.0},
         "boundary": {"aile": {"type": "wall"}, "rectangle": {"type": "farfield", "U": [1.0, 0.0]}}}
    for i in assistant.propose_mesh(c, "grossier").items:
        d = c
        for k in i.path[:-1]:
            d = d.setdefault(k, {})
        d[i.path[-1]] = i.value
    s = build_solver(c)
    top = []
    s.run_steady(max_iter=6, tol=1e-12, callback=lambda s, n: top.append(float(np.abs(np.asarray(s.U)).max())))
    assert len(top) == 6 and max(top) < 5.0
