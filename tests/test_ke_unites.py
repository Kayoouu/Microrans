"""C39 : k-ε, plaque plane. Planchers de k et ε en valeur absolue : solution turbulente ou
laminaire selon les unités ; départ peu turbulent : solution laminaire « convergée » sans
message."""
import copy

import numpy as np
import pytest

from microrans.cli import examples_dir
from microrans.fv2d.case import run_case
from microrans.fv2d.solver import Solver2D
from microrans.mesh2d.builder import load_config
from microrans.models.k_epsilon import LaunderSharmaKE


def plaque(tmp_path, U=1.0, L=1.0, max_iter=1000, **kw):
    """Exemple plaque_plane_sa en k-ε, 960 mailles, même Reynolds (5e6 par unité de longueur)."""
    c = copy.deepcopy(load_config(examples_dir() / "plaque_plane_sa.toml"))
    m = c["mesh"]
    m["vertices"] = [[L * x, L * y] for x, y in m["vertices"]]
    m["blocks"][0]["cells"], m["blocks"][1]["cells"] = [6, 32], [24, 32]
    c["physics"].update(model="ke", nu=2e-7 * U * L, reference_velocity=U, reference_length=L)
    c["initial"]["U"], c["boundary"]["inlet"]["U"] = [U, 0.0], [U, 0.0]
    c["solver"].update(max_iter=max_iter, tol=1e-6)
    return run_case(c, out_dir=tmp_path, verbose=False, plot=False, **kw)


def test_flat_plate_turbulent_and_independent_of_units(tmp_path):
    ref = plaque(tmp_path)
    # laminaire : 0.00083 ; avant C69 : 0.006237 ; 4 fois plus de mailles en hauteur : 0.005744 (avant : 0.005787)
    assert ref["plate"]["Cd"] == pytest.approx(0.005822, rel=5e-3)
    assert ref["converged"] and ref["nut_ratio_max"] > 100
    for kw in ({"U": 100.0}, {"L": 1e-3}):
        s = plaque(tmp_path, **kw)
        assert s["iterations"] == ref["iterations"]
        assert s["plate"]["Cd"] == pytest.approx(ref["plate"]["Cd"], rel=1e-7)


@pytest.mark.parametrize("U", [1 / 256, 256.0])
def test_coupled_iterations_do_not_depend_on_the_velocity_unit(tmp_path, U):
    """C41 : la norme du résidu du système couplé additionnait U²·L (quantité de mouvement) et
    U·L (continuité) ; 5 itérations à U = 1 et U = 100 différaient de 4e-4. Puissances de 4
    (racine de ω) : mêmes arrondis, sur tout processeur si aucune puissance non entière ni cube `**` ne
    s'y glisse (à U = 100, amplifiés à 2e-7 par les 100 itérations de SST du départ)."""
    s = [plaque(tmp_path, U=u, max_iter=5, return_solver=True)[1] for u in (1.0, U)]
    assert s[1].settings.algorithm == "coupled"
    assert np.abs(s[1].U / U - s[0].U).max() < 1e-10
    assert np.abs(s[1].p / U ** 2 - s[0].p).max() < 1e-10


def test_extinct_turbulence_is_reported(tmp_path, monkeypatch):
    monkeypatch.setattr(Solver2D, "start_from_sst", lambda self, *a: None)
    s = plaque(tmp_path)
    assert s["converged"] and s["plate"]["Cd"] < 0.001
    assert any("turbulence éteinte" in w for w in s["warnings"])


def test_floors_scale_with_the_case():
    class G:
        wall_distance = np.ones(3)
    f = LaunderSharmaKE(G(), 1e-6).scaled_floors(1.0)
    assert f == pytest.approx(LaunderSharmaKE.floors)
    U, L = 40.0, 0.02                                  # mêmes nombres sans dimension
    g = LaunderSharmaKE(G(), 1e-6 * U * L).scaled_floors(U)
    assert g["k"] == pytest.approx(f["k"] * U ** 2)
    assert g["eps"] == pytest.approx(f["eps"] * U ** 3 / L)
