"""C60 : points de maillage sur un corps (courbe lisse entre les points d'un fichier, mailles
resserrées selon la courbure et vers le bord de fuite) ; couches normales trop espacées."""
import numpy as np
import pytest

from microrans.fv2d.validate import check_case
from microrans.mesh2d.builder import build_mesh
from microrans.mesh2d.geometry import NACA4, Ellipse, Polygon, naca4_points, shape_from_dict


def _dat(path, pts):
    path.write_text("profil\n" + "".join(f"{x:.6f} {y:.6f}\n" for x, y in pts), encoding="utf-8")
    return str(path)


def _sizes(p):
    return np.linalg.norm(np.roll(p, -1, axis=0) - p, axis=1)


def _wall(mesh, name="airfoil"):
    return mesh.points[np.unique(mesh.patch_face_nodes(name))]


@pytest.mark.parametrize("kind", ["ogrid", "cgrid"])
def test_airfoil_from_a_file_is_meshed_like_the_generated_one(tmp_path, kind):
    """Avant : pas constant et cordes entre les points du fichier, une maille de 0.016 au bord
    d'attaque (rayon de courbure 0.0158) ; C_d deux fois trop grand à 10°."""
    path = _dat(tmp_path / "p.dat", naca4_points("0012", 1.0, 100))
    m = {"type": kind, "n_around": 128, "n_radial": 16, "farfield_radius": 15.0,
         "first_height": 1e-3}
    a = build_mesh({"mesh": m, "bodies": [{"type": "naca", "name": "airfoil"}]})
    b = build_mesh({"mesh": m, "bodies": [{"type": "file", "path": path, "name": "airfoil"}]})
    pa, pb = _wall(a), _wall(b)
    assert len(pa) == len(pb) == 128
    exact = Polygon(naca4_points("0012", 1.0, 4000))
    assert np.abs(exact.sdf(pb)).max() < 1.5e-4              # cordes : 2.5e-4 ; courbe : 7e-5
    for p in (pa, pb):
        nose = p[np.argsort(p[:, 0])[:3]]                   # bord d'attaque et ses deux voisins
        assert np.linalg.norm(nose - nose[0], axis=1).max() < 0.0035
        te = p[np.argsort(-p[:, 0])[:3]]
        assert np.linalg.norm(te - te[0], axis=1).max() < 0.001


def test_points_of_simple_shapes(tmp_path):
    from microrans.mesh2d.surface_points import distribute_points, smooth_contour
    # cercle donné par 24 points : cercle à 2e-5 près, pas constant
    t = np.linspace(0, 2 * np.pi, 24, endpoint=False)
    c = smooth_contour(np.column_stack([np.cos(t), np.sin(t)]))
    assert np.abs(np.hypot(*c.T) - 1.0).max() < 2e-5
    s = _sizes(distribute_points(c, 64))
    assert len(s) == 64 and s.max() / s.min() < 1.01
    # polygones : sommets et côtés inchangés, pas constant
    square = np.array([[0, 0], [1, 0], [1, 1], [0, 1.0]])
    assert np.allclose(_sizes(distribute_points(square, 64)), 1 / 16)
    a = np.arange(8) * np.pi / 4
    octagon = Polygon(np.column_stack([np.cos(a), np.sin(a)]))
    assert np.abs(octagon.sdf(smooth_contour(octagon.boundary_curve(n=200)))).max() < 1e-12
    # losange de 4 points : pas de courbe ; ses deux pointes de 169° resserrées
    diamond = np.array([[0, 0], [0.5, -0.05], [1, 0], [0.5, 0.05]])
    assert np.array_equal(smooth_contour(diamond), diamond)
    s = _sizes(distribute_points(diamond, 64))
    assert s.min() < 0.3 * s.max() and len(s) == 64
    # ellipse 8:1 : quatre fois plus fin aux bouts
    s = _sizes(Ellipse(a=1.0, b=0.125).mesh_curve(128))
    assert 3.0 < s.max() / s.min() < 12.0
    # bord de fuite épais : resserré, le culot garde ses deux coins
    p = NACA4("0012", trailing_edge="open").mesh_curve(128)
    assert len(p) == 128 and (np.isclose(p[:, 0], 1.0)).sum() == 2
    assert np.sort(_sizes(p))[:2].max() < 0.001


def test_uniform_points_and_straight_segments_on_request(tmp_path):
    path = _dat(tmp_path / "p.dat", naca4_points("0012", 1.0, 100))
    raw = shape_from_dict({"type": "file", "path": path, "smooth": False})
    assert len(raw.points) == 98                              # les points du fichier, sans ajout
    assert len(shape_from_dict({"type": "file", "path": path}).points) > 150
    cfg = {"mesh": {"type": "ogrid", "n_around": 64, "n_radial": 8, "surface_points": "uniform"},
           "bodies": [{"type": "naca", "name": "airfoil"}]}
    m = build_mesh(cfg)
    s = np.linalg.norm(np.diff(m.points[m.patch_face_nodes("airfoil")], axis=1), axis=2)
    assert s.max() / s.min() < 1.06                           # corde / arc au bord d'attaque
    cfg["mesh"]["surface_points"] = "cosinus"
    with pytest.raises(ValueError, match="surface_points.*auto, uniform"):
        check_case(cfg, mesh_only=True)
    w = check_case({"mesh": {"type": "ogrid"}, "bodies": [
        {"type": "file", "path": "p.dxf", "name": "a", "smooth": True}]}, mesh_only=True)
    assert any("smooth : sans effet pour un fichier DXF" in x for x in w)


def test_fast_growing_layers_are_reported():
    cfg = {"mesh": {"type": "cgrid", "n_radial": 64, "first_height": 4e-6, "farfield_radius": 100.0},
           "bodies": [{"type": "naca", "name": "airfoil"}],
           "physics": {"model": "sa", "nu": 1e-6},
           "boundary": {"airfoil": {"type": "wall"}, "farfield": {"type": "farfield", "U": [1.0, 0.0]}}}

    def layers(**mesh):
        w = check_case(dict(cfg, mesh=dict(cfg["mesh"], **mesh)))
        return [x for x in w if "chaque couche est" in x]
    assert len(layers()) == 1 and "1.28 fois" in layers()[0] and "n_radial = 85" in layers()[0]
    assert not layers(n_radial=85) and not layers(farfield_radius=15.0, first_height=2e-5)
    cfg["physics"]["model"] = "laminar"
    assert not layers()


def test_airfoil_in_percent_of_chord_is_explained(tmp_path):
    """Profil en % de corde (100) : « cellules retournées » avant. Corde de 10 : C_l = 4.58, sans
    un mot sur la longueur de référence restée à 1."""
    from microrans.fv2d.case import run_case
    path = _dat(tmp_path / "p.dat", 100.0 * naca4_points("0012", 1.0, 100))
    body = {"type": "file", "path": path, "name": "airfoil"}
    for kind in ("ogrid", "cgrid"):
        with pytest.raises(ValueError, match="le corps dépasse le champ lointain.*scale"):
            build_mesh({"mesh": {"type": kind, "farfield_radius": 30.0}, "bodies": [body]})
    c = {"mesh": {"type": "ogrid", "n_around": 48, "n_radial": 16, "first_height": 0.02,
                  "farfield_radius": 100.0}, "bodies": [dict(body, scale=0.1)],
         "physics": {"nu": 0.1}, "solver": {"max_iter": 3},
         "boundary": {"airfoil": {"type": "wall"}, "farfield": {"type": "farfield", "U": [1.0, 0.0]}}}
    comp = {"physics": {"compressible": True}, "flow": {"mach": 0.3, "pressure": 1e5, "temperature": 300.0},
            "boundary": {"airfoil": {"type": "slip_wall"}, "farfield": {"type": "farfield"}}}
    for case in (c, dict(c, **comp)):
        def notes(**ph):
            s = run_case(dict(case, physics=dict(case["physics"], **ph)), out_dir=tmp_path / "s",
                         verbose=False, plot=False)
            return [w for w in s.get("warnings", []) if "longueur de référence" in w]
        assert len(notes()) == 1 and "mesure 10," in notes()[0]
        assert not notes(reference_length=10.0)
