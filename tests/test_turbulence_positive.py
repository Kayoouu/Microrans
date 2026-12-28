"""C40 : k, ε et ω restent positifs sur maillage non orthogonal. La correction non orthogonale,
explicite, rendait ω et ε négatifs près des parois ; ramenés au plancher, ils faisaient exploser
ν_t : k-ω et k-ε divergeaient autour du NACA de l'exemple."""
import copy

import numpy as np
import pytest

from microrans.cli import examples_dir
from microrans.fv2d.case import run_case
from microrans.fv2d import solver
from microrans.fv2d.fvm import FVM
from microrans.mesh2d.builder import build_mesh, load_config


def naca(n):
    c = copy.deepcopy(load_config(examples_dir() / "naca0012_sa.toml"))
    c["mesh"].update(n_around=n, n_radial=n // 2, first_height=2e-5 * 128 / n)
    return c


def _positive_diffusion(phi_of):
    """(matrice, second membre) avec et sans l'option monotone, champ phi, maillage en O."""
    f = FVM(build_mesh(naca(48)))
    assert not f.orthogonal
    phi = phi_of(f.mesh)
    zero, one = np.zeros(f.nb), np.ones(f.nb)
    g = f.grad(phi, phi[f.Pb])
    out = []
    for monotone in (False, True):                           # gradient nul aux frontières
        D, up, lo, b = f.assemble(np.zeros(f.ni), zero, np.ones(f.ni), one,
                                  (one, zero, zero, zero), grad_phi=g, phi=phi, monotone=monotone)
        out.append((f.matrix(D, up, lo), b, up, lo))
    return phi, out


def test_monotone_diffusion_keeps_positive():
    """φ = 1/d², comme ω près d'une paroi : matrice à coefficients hors diagonale ≤ 0 et second
    membre ≥ 0, donc φ ≥ 0 ; la correction explicite donne des seconds membres négatifs."""
    _, ((_, b0, _, _), (_, b1, up, lo)) = _positive_diffusion(
        lambda m: 1.0 / m.wall_distance ** 2)
    assert b0.min() < 0.0
    assert b1.min() >= 0.0 and up.max() <= 0.0 and lo.max() <= 0.0


def test_monotone_diffusion_not_truncated_on_a_smooth_field():
    """Champ régulier passant par des extremums : mêmes équations que la correction complète
    (C56 : bornée à la moitié du flux direct, elle était tronquée là où φ_N ≈ φ_P ; écart 9 %,
    contre 1 %)."""
    phi, ((A0, b0, _, _), (A1, b1, _, _)) = _positive_diffusion(
        lambda m: 2.0 + np.sin(m.cell_centers[:, 0] / 8) * np.cos(m.cell_centers[:, 1] / 8))
    r0, r1 = A0 @ phi - b0, A1 @ phi - b1
    assert np.abs(r1 - r0).sum() < 0.02 * np.abs(r0).sum()


# première maille plus fine : k-ε (4 fois) 0.4324 et 0.01271, k-ω (4 et 16 fois) 0.4362 / 0.4360 et 0.01283 /
# 0.01282 ; avant C66 : 0.4280 et 0.01416 (4 fois : 0.01288), 0.4351 et 0.01158 (0.01204, 0.01225)
@pytest.mark.parametrize("modele,n,Cl,Cd", [("ke", 64, 0.4310, 0.01321), ("kw", 96, 0.4367, 0.01279)])
def test_two_equation_models_converge_around_an_airfoil(tmp_path, modele, n, Cl, Cd):
    c = naca(n)
    c["physics"]["model"] = modele
    c["solver"].update(algorithm="coupled", max_iter=700, tol=1e-6)
    c["solver"].pop("monitor_tol", None)
    s = run_case(c, out_dir=tmp_path, verbose=False, plot=False)
    assert s["converged"]
    assert s["airfoil"]["Cl"] == pytest.approx(Cl, abs=2e-3)
    assert s["airfoil"]["Cd"] == pytest.approx(Cd, rel=1e-2)


@pytest.mark.parametrize("modele", ["kw", "sst"])
def test_turbulence_solved_with_a_relative_accuracy_in_every_cell(tmp_path, modele):
    """C58 : la tolérance du solveur linéaire portait sur la norme globale, dominée par les mailles
    de paroi (ω = 1e7 contre 1 au bord de la couche limite). ω y était faux de 83 à 97 % et
    tombait à son plancher ; ν_t = k/ω montait à 1e6 ν au démarrage. Même équation, solveur
    itératif contre solveur direct : moins de 3 % dans la pire maille."""
    c = naca(64)
    c["physics"]["model"] = modele
    c["solver"].update(algorithm="coupled", max_iter=5)
    _, s = run_case(c, out_dir=tmp_path, verbose=False, plot=False, return_solver=True)
    start = {k: v.copy() for k, v in s.state.items()}
    omega = {}
    for solveur in ("direct", "auto"):
        for k, v in start.items():
            s.state[k][:] = v
        s.settings.solver_turb = solveur
        s._turbulence(relax=s.settings.relax_turb)
        omega[solveur] = s.state["omega"].copy()
    assert np.abs(omega["auto"] / omega["direct"] - 1.0).max() < 0.1


def test_k_epsilon_started_from_sst(tmp_path, monkeypatch):
    """C58 : la solution k-ε autour d'un profil dépendait du champ de départ (64 mailles, départs
    uniformes : C_d de 0.0107 à 0.0154, ou pas de convergence). Depuis SST, elle ne dépend plus de
    la longueur du départ (C_d égaux à 1e-7 près pour 80 à 200 itérations)."""
    c = naca(48)
    c["physics"]["model"] = "ke"
    c["solver"].update(algorithm="coupled", max_iter=500, tol=1e-6)
    c["solver"].pop("monitor_tol", None)
    Cd = []
    for n in (80, 160):
        monkeypatch.setattr(solver, "SST_START", n, raising=False)
        s = run_case(c, out_dir=tmp_path, verbose=False, plot=False)
        assert s["converged"]
        Cd.append(s["airfoil"]["Cd"])
    assert Cd[1] == pytest.approx(Cd[0], rel=1e-4)
    assert Cd[0] == pytest.approx(0.01396, rel=0.01)          # C59 : 0.01746 ; C65 : 0.01569 ; 128 mailles : 0.01238
