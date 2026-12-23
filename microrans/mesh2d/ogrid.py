"""Maillage structuré en O autour d'un corps (cylindre, ellipse, profil, contour importé).

Principe : les points du corps sont extrudés le long de la normale (couches orthogonales près
de la paroi, 1re maille imposée pour contrôler y⁺), puis raccordés progressivement à un cercle
de champ lointain. Progression radiale géométrique.
"""
from __future__ import annotations

import numpy as np

from .geometry import Shape, signed_area
from .mesh import Mesh2D


def _normals(curve: np.ndarray, smooth: int = 5) -> np.ndarray:
    t = np.roll(curve, -1, axis=0) - np.roll(curve, 1, axis=0)
    t /= np.linalg.norm(t, axis=1)[:, None]
    n = np.column_stack([t[:, 1], -t[:, 0]])      # normale extérieure (contour CCW)
    return _smooth(n, smooth)


def _smooth(n: np.ndarray, passes: int) -> np.ndarray:
    for _ in range(passes):
        n = 0.25 * np.roll(n, 1, axis=0) + 0.5 * n + 0.25 * np.roll(n, -1, axis=0)
        n /= np.linalg.norm(n, axis=1)[:, None]
    return n


def fan_smoothing(n: int) -> int:
    """Passes de lissage des normales pour un contour de n points : largeur du lissage (écart
    type √(passes / 2)) = 5 % des points, quel que soit n.

    C36 : avec un nombre fixe de passes (5), l'éventail qui couvre le sillage d'un bord de fuite
    comptait toujours 5 rangées de mailles ; raffiner ne réduisait pas l'erreur (NACA 2412,
    Re = 100 : C_l 0.287 à 128 comme à 256 points, contre 0.246 en maillage en C)."""
    return max(5, round(0.005 * n * n))


def fan_normals(curve: np.ndarray, max_angle: float) -> np.ndarray:
    """Normales lissées jusqu'à ce que deux lignes voisines fassent au plus `max_angle` degrés
    (éventail d'un bord de fuite ou d'un coin) ; au moins 5 passes, au plus fan_smoothing(n)
    (contour qui tourne déjà plus par point : le lissage n'y peut rien)."""
    limit = np.cos(np.radians(max_angle))
    nrm, done, most = _normals(curve, 5), 5, min(fan_smoothing(len(curve)), 20_000)
    while done < most and np.min(np.sum(nrm * np.roll(nrm, -1, axis=0), axis=1)) < limit:
        step = min(max(done // 8, 1), most - done)
        nrm, done = _smooth(nrm, step), done + step
    return nrm


def geometric_layers(n: int, first: float, total: float) -> np.ndarray:
    """n+1 abscisses de 0 à total, 1re épaisseur `first`, progression géométrique."""
    if first * n >= total:
        return np.linspace(0.0, total, n + 1)
    lo, hi = 1.0 + 1e-12, 10.0
    for _ in range(200):
        q = 0.5 * (lo + hi)
        # somme géométrique évaluée en log pour éviter le dépassement (n grand)
        if np.log(first) + n * np.log(q) - np.log(q - 1) < np.log(total + first / (q - 1)):
            lo = q
        else:
            hi = q
    q = 0.5 * (lo + hi)
    r = first * (q ** np.arange(n + 1) - 1) / (q - 1)
    r[-1] = total
    return r


def check_farfield_radius(reach: float, radius: float):
    """Avant : « cellules retournées », pour un profil en % de corde (100) dans un domaine de 30."""
    if reach >= radius:
        raise ValueError(f"[mesh] farfield_radius = {radius:g} : le corps dépasse le champ lointain (il "
                         f"s'étend à {reach:.4g} du centre). Mettre le corps à l'échelle ([[bodies]] "
                         "scale = 0.01 pour un profil en % de corde) ou agrandir farfield_radius "
                         "(15 à 30 fois la taille du corps).")


def o_grid(body: Shape, n_around: int = 128, n_radial: int = 64, farfield_radius: float = 20.0,
           first_height: float = 1e-3, center=None, wall_name: str | None = None,
           farfield_name: str = "farfield", index_blend: float = 0.5,
           normal_smoothing: int | None = None, curve: np.ndarray | None = None,
           surface_points: str = "auto") -> Mesh2D:
    """Maillage en O.

    farfield_radius : rayon absolu du cercle extérieur (centré sur le centre du corps).
    first_height : épaisseur de la 1re couche à la paroi.
    index_blend : 0 = points extérieurs à l'angle des points du corps, 1 = répartis
        uniformément sur le cercle ; 0.5 évite que le resserrement des points du corps
        (bords d'attaque/de fuite d'un profil) se propage jusqu'au champ lointain et croise
        les normales extrudées.
    normal_smoothing : passes de lissage des normales (défaut : fan_smoothing).
    surface_points : "auto", points resserrés selon la courbure et vers les bords de fuite ;
        "uniform", pas constant.
    """
    xb = np.asarray(curve, float) if curve is not None else \
        body.mesh_curve(n_around, surface_points == "uniform")
    if signed_area(xb) < 0:
        xb = xb[::-1]
    n = len(xb)
    c = np.asarray(center, float) if center is not None else xb.mean(axis=0)
    rel = xb - c
    check_farfield_radius(np.hypot(*rel.T).max(), farfield_radius)
    ang = np.unwrap(np.arctan2(rel[:, 1], rel[:, 0]))
    if ang[-1] < ang[0]:
        raise ValueError("Contour non étoilé par rapport au centre : O-grid impossible "
                         "(utiliser le maillage non structuré ou hybride).")
    theta = ang[0] + (1 - index_blend) * (ang - ang[0]) + index_blend * 2 * np.pi * np.arange(n) / n
    outer = c + farfield_radius * np.column_stack([np.cos(theta), np.sin(theta)])
    nrm = _normals(xb, fan_smoothing(n) if normal_smoothing is None else normal_smoothing)
    L = np.linalg.norm(outer - xb, axis=1)
    eta = geometric_layers(n_radial, first_height / L.mean(), 1.0)
    blend = 3 * eta ** 2 - 2 * eta ** 3
    P = xb[:, None] + eta[None, :, None] * L[:, None, None] * nrm[:, None]
    Q = xb[:, None] + eta[None, :, None] * (outer - xb)[:, None]
    X = (1 - blend)[None, :, None] * P + blend[None, :, None] * Q
    idx = np.arange(n * (n_radial + 1)).reshape(n, n_radial + 1)
    ip = np.roll(np.arange(n), -1)
    cells = np.stack([idx[:, :-1], idx[ip, :-1], idx[ip, 1:], idx[:, 1:]], axis=-1).reshape(-1, 4)
    # contrôle de validité : aucune cellule retournée
    pts = X.reshape(-1, 2)
    q = pts[cells]
    x, y = q[..., 0], q[..., 1]
    area = 0.5 * np.sum(x * np.roll(y, -1, axis=1) - np.roll(x, -1, axis=1) * y, axis=1)
    if np.any(np.sign(area) != np.sign(np.median(area))):
        raise ValueError("O-grid : cellules retournées (corps trop concave ou first_height trop "
                         "grand). Essayer normal_smoothing plus grand ou le maillage hybride.")
    wall = wall_name or body.name
    boundary = {
        wall: np.column_stack([idx[:, 0], idx[ip, 0]]),
        farfield_name: np.column_stack([idx[:, -1], idx[ip, -1]]),
    }
    return Mesh2D(pts, cells, boundary, {wall: "wall", farfield_name: "patch"})
