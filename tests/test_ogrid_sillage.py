"""C36 : maillage en O autour d'un profil, le sillage doit se raffiner avec le maillage."""
import numpy as np
import pytest

from microrans.fv2d.case import run_case
from microrans.mesh2d.geometry import NACA4, Circle
from microrans.mesh2d.ogrid import o_grid
from microrans.mesh2d.unstructured import inflation_layers


def _rangees_sillage(n):
    """Rangées de mailles qui coupent le cercle de rayon 0.1 corde autour du bord de fuite, dans
    un secteur de ± 45° vers l'aval."""
    m = o_grid(NACA4("0012", name="profil"), n, n // 2, 30.0, 2.56e-3 / n)
    X = m.points.reshape(n, n // 2 + 1, 2) - [1.0, 0.0]
    r = np.linalg.norm(X, axis=2)
    k = np.argmin(np.abs(r - 0.1), axis=1)
    p = X[np.arange(n), k]
    return int(np.sum((np.abs(r[np.arange(n), k] - 0.1) < 0.05) & (np.abs(p[:, 1]) < p[:, 0])))


def test_wake_rows_grow_with_n():
    """Avant : 5 rangées environ, quel que soit n (lissage des normales sur 5 points)."""
    a, b, c = (_rangees_sillage(n) for n in (64, 128, 256))
    assert b >= 1.7 * a and c >= 1.7 * b


def test_cylinder_mesh_unchanged_by_smoothing():
    """Sur un cercle, les normales lissées sont les normales : même maillage qu'avant."""
    body = Circle((0, 0), 0.5)
    a, b = o_grid(body, 96, 48, 20.0, 1e-3), o_grid(body, 96, 48, 20.0, 1e-3, normal_smoothing=5)
    assert np.max(np.abs(a.points - b.points)) < 1e-13


def test_ogrid_lift_agrees_with_other_mesh_families(tmp_path):
    """NACA 2412, α = 4°, Re = 100 : C_l 0.246 en maillage en C, 0.248 à 0.250 sur quatre maillages
    en triangles ou hybrides. Avant, en O : 0.291 à 64 points, 0.287 à 128 comme à 256."""
    cfg = {"mesh": {"type": "ogrid", "n_around": 128, "n_radial": 80, "farfield_radius": 100.0,
                    "first_height": 2e-3},
           "bodies": [{"type": "naca", "code": "2412", "incidence": 4.0,
                       "rotation_center": [0.25, 0.0], "name": "profil"}],
           "physics": {"reynolds": 100, "reference_velocity": 1.0, "reference_length": 1.0,
                       "model": "laminar"},
           "initial": {"U": [1.0, 0.0]},
           "boundary": {"profil": {"type": "wall"},
                        "farfield": {"type": "farfield", "U": [1.0, 0.0]}},
           "solver": {"mode": "steady", "algorithm": "coupled", "max_iter": 100}}
    s = run_case(cfg, out_dir=tmp_path, verbose=False, plot=False)
    assert s["converged"]
    assert s["profil"]["Cl"] == pytest.approx(0.248, abs=0.006)
    assert s["profil"]["Cd"] == pytest.approx(0.426, abs=0.004)


@pytest.mark.parametrize("h", [0.016, 0.004])
def test_hybrid_layers_fan_follows_surface_angle(h):
    """Couches du maillage hybride au bord de fuite : au plus 2 × surface_angle entre deux
    lignes. Avant : 39° quel que soit le pas (0.016 comme 0.002)."""
    X, _ = inflation_layers(NACA4("2412", name="profil"), 10, 1e-4, 1.2, h, surface_angle=6.0)
    d = X[:, -1] - X[:, 0]
    d /= np.linalg.norm(d, axis=1)[:, None]
    ang = np.degrees(np.arccos(np.clip(np.sum(d * np.roll(d, -1, axis=0), axis=1), -1, 1)))
    assert ang.max() <= 12.0 + 1e-6
