"""C40 : k, ε et ω restent positifs sur maillage non orthogonal. La correction non orthogonale,
explicite, rendait ω et ε négatifs près des parois ; ramenés au plancher, ils faisaient exploser
ν_t : k-ω et k-ε divergeaient autour du NACA de l'exemple."""
import copy

import numpy as np
import pytest

from microrans.cli import examples_dir
from microrans.fv2d.case import run_case
from microrans.fv2d.fvm import FVM
from microrans.mesh2d.builder import build_mesh, load_config


def naca(n):
    c = copy.deepcopy(load_config(examples_dir() / "naca0012_sa.toml"))
    c["mesh"].update(n_around=n, n_radial=n // 2, first_height=2e-5 * 128 / n)
    return c


def test_monotone_diffusion_same_equation_positive_coefficients():
    """Même équation que la correction explicite bornée à 0.5 (même A·φ − b), mais matrice à
    coefficients hors diagonale ≤ 0 et second membre nul : φ ≥ 0."""
    f = FVM(build_mesh(naca(48)))
    assert not f.orthogonal
    d = f.mesh.wall_distance
    phi = 1.0 / d ** 2                                       # comme ω près d'une paroi
    zero, one = np.zeros(f.nb), np.ones(f.nb)
    bc = (one, zero, zero, zero)                             # gradient nul
    g = f.grad(phi, phi[f.Pb])
    F, G = np.zeros(f.ni), np.ones(f.ni)
    r, rhs = [], []
    for monotone in (False, True):
        D, up, lo, b = f.assemble(F, zero, G, one, bc, grad_phi=g, phi=phi, nonorth_limit=0.5,
                                  monotone=monotone)
        r.append(f.matrix(D, up, lo) @ phi - b)
        rhs.append(b)
    assert rhs[0].min() < 0.0 and not np.any(rhs[1])
    assert up.max() <= 0.0 and lo.max() <= 0.0
    assert r[1] == pytest.approx(r[0], abs=1e-9 * np.abs(r[0]).max())


@pytest.mark.parametrize("modele,n,Cl,Cd", [("ke", 48, 0.3927, 0.02255), ("kw", 96, 0.4259, 0.01278)])
def test_two_equation_models_converge_around_an_airfoil(tmp_path, modele, n, Cl, Cd):
    c = naca(n)
    c["physics"]["model"] = modele
    c["solver"].update(algorithm="coupled", max_iter=700, tol=1e-6)
    c["solver"].pop("monitor_tol", None)
    s = run_case(c, out_dir=tmp_path, verbose=False, plot=False)
    assert s["converged"]
    assert s["airfoil"]["Cl"] == pytest.approx(Cl, abs=2e-3)
    assert s["airfoil"]["Cd"] == pytest.approx(Cd, rel=1e-2)
