"""Section circulaire (conduite, trou) maillée en « papillon » : carré central arrondi et couronne de couches,
quadrilatères seulement. Extrudé, il donne des hexaèdres ; pas de maille dégénérée au centre."""
from __future__ import annotations

import numpy as np

from .mesh import Mesh2D
from .ogrid import geometric_layers


def disk_points(radius: float, n_side: int, n_radial: int, first_height: float, core: float,
                roundness: float):
    """(points, cellules, arêtes de la paroi) ; points du carré central (n_side + 1)², puis les
    n_radial rangées de la couronne, de l'intérieur vers la paroi (4 n_side points chacune)."""
    n = n_side
    s = np.linspace(-1.0, 1.0, n + 1)
    a = s * np.pi / 4                                   # angles réguliers sur un quart de tour
    # bord droit du carré : entre l'arc (roundness = 1) et le segment (0)
    seg = np.column_stack([np.full(n + 1, np.sqrt(0.5)), np.sqrt(0.5) * np.tan(a)])
    arc = np.column_stack([np.cos(a), np.sin(a)])
    right = core * ((1.0 - roundness) * seg + roundness * arc)
    rot = np.array([[0.0, 1.0], [-1.0, 0.0]])            # points en lignes : quart de tour
    top, left = right @ rot, right @ rot @ rot
    bottom = left @ rot
    # interpolation transfinie ; i selon x, j selon y ; les côtés orientés selon x ou y croissants
    top, left = top[::-1], left[::-1]
    u, v = (0.5 * (s + 1.0))[:, None, None], (0.5 * (s + 1.0))[None, :, None]
    X = ((1 - u) * left[None] + u * right[None] + (1 - v) * bottom[:, None] + v * top[:, None]
         - (1 - u) * (1 - v) * left[0] - u * (1 - v) * right[0]
         - (1 - u) * v * left[-1] - u * v * right[-1])
    idx = np.arange((n + 1) ** 2).reshape(n + 1, n + 1)
    ring0 = np.concatenate([idx[-1, :-1], idx[::-1, -1][:-1], idx[0, ::-1][:-1], idx[:-1, 0]])
    core_pts = X.reshape(-1, 2) * radius
    inner = core_pts[ring0]
    m = 4 * n
    wall = radius * inner / np.hypot(*inner.T)[:, None]
    gap = np.hypot(*(wall - inner).T)
    eta = 1.0 - geometric_layers(n_radial, first_height / gap.mean(), 1.0)[::-1]    # 0 au carré, 1 à la paroi
    rings = inner[None] + eta[1:, None, None] * (wall - inner)[None]
    rings[-1] = wall
    pts = np.vstack([core_pts, rings.reshape(-1, 2)])
    num = np.vstack([ring0[None], (n + 1) ** 2 + np.arange(n_radial * m).reshape(n_radial, m)])
    nxt = np.roll(num, -1, axis=1)
    c1 = np.stack([idx[:-1, :-1], idx[1:, :-1], idx[1:, 1:], idx[:-1, 1:]], -1).reshape(-1, 4)
    c2 = np.stack([num[:-1], num[1:], nxt[1:], nxt[:-1]], -1).reshape(-1, 4)
    return pts, np.vstack([c1, c2]), np.column_stack([num[-1], nxt[-1]])


def disk_mesh(radius: float = 0.5, n_side: int = 12, n_radial: int = 12, first_height: float | None = None,
              core: float = 0.6, roundness: float = 0.35, center=(0.0, 0.0), name: str = "wall") -> Mesh2D:
    """Disque : n_side² mailles au centre, n_radial couches de 4 n_side mailles autour.

    first_height : hauteur de la première maille à la paroi (défaut : couches égales) ;
    core : taille du carré central / rayon ; roundness : bombement de ses côtés (0.35 : lignes les
    moins obliques, 22° au pire avec core = 0.6)."""
    if not (radius > 0 and 0.0 < core < 1.0 and n_side >= 2 and n_radial >= 1):
        raise ValueError("[mesh] type = \"disk\" : radius > 0, 0 < core < 1, n_side ≥ 2 et n_radial ≥ 1.")
    first = first_height or radius * (1.0 - core) / n_radial
    pts, cells, edges = disk_points(radius, n_side, n_radial, first, core, roundness)
    return Mesh2D(pts + np.asarray(center, float), cells, {name: edges}, {name: "wall"})
