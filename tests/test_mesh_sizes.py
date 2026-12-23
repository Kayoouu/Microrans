"""Mailleur en triangles / hybride : tailles demandées respectées dans un grand domaine (C33),
mailles des corps adaptées à la courbure, pas de triangles plats au bord (C34)."""
import numpy as np
import pytest

from microrans.fv2d.fmg import coarsen_config
from microrans.fv2d.validate import check_case
from microrans.mesh2d.builder import build_mesh
from microrans.mesh2d.geometry import NACA4, Circle, Rectangle
from microrans.mesh2d.unstructured import hybrid_mesh, triangle_quality, triangulate


def _square(L, x=0.0, y=0.0):
    return Rectangle(x - L / 2, y - L / 2, x + L / 2, y + L / 2)


def _size(mesh, near):
    """Côté du triangle équilatéral de même aire, triangles à moins de `near` de l'origine."""
    r = np.linalg.norm(mesh.cell_centers, axis=1)
    ok = (mesh.cell_nv == 3) & (r < near)
    return np.sqrt(mesh.cell_volumes[ok] / 0.433), r[ok]


def test_hybrid_sizes_near_body_in_large_domain():
    """C33 : la plus petite taille était cherchée par 20 000 points au hasard dans TOUT le
    domaine ; dans un domaine de 300 m, presque aucun ne tombait près d'un corps de 1 m."""
    body = Circle((0, 0), 0.5, "corps").as_wall()
    m = hybrid_mesh(_square(300), [body], h_max=15.0, h_surface=0.05, n_layers=10,
                    first_height=5e-3, growth=0.2, max_iter=60)
    s, r = _size(m, 2.0)
    assert np.max(s / (0.06 + 0.2 * np.abs(r - 0.63))) < 1.4   # avant : 2.1


def test_refinement_zone_seen_in_large_domain():
    zone = Circle((0, 0), 0.3)
    m = triangulate(_square(300), 15.0, [{"shape": zone, "h": 0.05, "growth": 0.2}],
                    max_iter=60)
    s, r = _size(m, 1.0)
    assert len(s) > 1000                           # avant : 168 mailles au lieu de 1 900
    assert np.max(s / (0.05 + 0.2 * np.abs(r - 0.3))) < 1.4   # avant : 5.8


def test_no_flat_triangles_far_from_origin():
    """C34 : reprojection sur le bord faussée par l'arrondi des coordonnées (ici, des
    coordonnées géographiques) : des triangles plats restaient collés au bord."""
    m = triangulate(_square(10, 1.0e6, 6.5e6), 0.7)
    assert triangle_quality(m).min() > 0.1
    assert m.cell_volumes.sum() == pytest.approx(100.0, rel=1e-6)


def _turns(c):
    t = np.roll(c, -1, axis=0) - c
    a = np.arctan2(t[:, 1], t[:, 0])
    return np.degrees(np.abs((a - np.roll(a, 1) + np.pi) % (2 * np.pi) - np.pi)), \
        np.linalg.norm(t, axis=1)


@pytest.mark.parametrize("angle", [6.0, 12.0])
def test_surface_curve_follows_curvature(angle):
    """Au pas constant 0.016 (rayon du nez d'un NACA 2412), deux mailles voisines du bord
    d'attaque font 50° entre elles : C_d + 28 à + 49 % (Re 2e6, SA)."""
    from microrans.mesh2d.unstructured import surface_curve
    body = NACA4("2412", name="airfoil")
    const, _ = _turns(surface_curve(body, 0.016, 0.0, 0.15))
    turn, L = _turns(surface_curve(body, 0.016, angle, 0.15))
    assert np.sort(const)[-2] > 30.0               # le plus grand virage est le bord de fuite
    assert np.sort(turn)[-2] < 1.25 * angle
    assert L.max() < 0.0161
    assert np.max(np.maximum(L / np.roll(L, 1), np.roll(L, 1) / L)) < 1.35
    te = surface_curve(body, 0.016, angle, 0.15)[np.argmax(turn)]
    assert te == pytest.approx([1.0, 0.0], abs=2e-3)


def test_surface_curve_unchanged_on_smooth_bodies():
    """Corps assez peu courbé pour h_surface : exactement le maillage d'avant."""
    from microrans.mesh2d.unstructured import surface_curve, surface_refinement
    body = Circle((0, 0), 0.5)
    assert np.array_equal(surface_curve(body, 0.05, 6.0, 0.2), body.boundary_curve(h=0.05))
    assert "curve" not in surface_refinement(body, 0.05, 6.0, 0.2)


def test_triangles_refined_at_nose():
    cfg = {"mesh": {"type": "unstructured", "h_max": 2.0, "h_surface": 0.05, "growth": 0.2},
           "domain": {"type": "rectangle", "x0": -5, "x1": 6, "y0": -5, "y1": 5},
           "bodies": [{"type": "naca", "code": "2412", "name": "airfoil"}]}
    n = {}
    for a in (0.0, 6.0):
        cfg["mesh"]["surface_angle"] = a
        m = build_mesh(cfg)
        f = m.patch("airfoil").faces if hasattr(m.patch("airfoil"), "faces") else \
            np.arange(m.patch("airfoil").start, m.patch("airfoil").start + m.patch("airfoil").size)
        n[a] = int(np.sum(m.face_centers[f][:, 0] < 0.05))
        assert triangle_quality(m).min() > 0.15
    assert n[6.0] >= 3 * n[0.0]


def test_surface_angle_key():
    cfg = {"mesh": {"type": "hybrid", "h_surface": 0.02},
           "bodies": [{"type": "naca", "code": "0012", "name": "airfoil"}]}
    assert coarsen_config(cfg, 1)["mesh"]["surface_angle"] == 12.0
    cfg["mesh"]["surface_angle"] = -1.0
    with pytest.raises(ValueError, match="surface_angle"):
        check_case(cfg, mesh_only=True)


def test_cell_geometry_far_from_origin():
    """C35 : aires et centres calculés sur les coordonnées absolues : domaine de 1 m en
    (1000, 6500), mailles de 0.02 : centres faux de 44 % de la maille, sans aucun message."""
    from microrans.mesh2d.blocks import rectangle_mesh
    ref = rectangle_mesh(0, 1, 0, 1, 50, 50)
    m = rectangle_mesh(1000.0, 1001.0, 6500.0, 6501.0, 50, 50)
    assert m.cell_volumes == pytest.approx(ref.cell_volumes, rel=1e-8)
    assert np.max(np.abs(m.cell_centers - [1000.0, 6500.0] - ref.cell_centers)) < 1e-8
