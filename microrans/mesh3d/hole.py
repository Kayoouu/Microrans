"""Trou rond percé dans une paroi, avec la chambre qui l'alimente ([mesh] type = "hole") : hexaèdres seulement."""
from __future__ import annotations

import numpy as np

from ..mesh2d.disk import disk_points
from ..mesh2d.ogrid import geometric_layers
from .mesh import Mesh3D

PATCHES = {"inlet": "patch", "chamber": "wall", "plate": "wall", "hole": "wall", "outlet": "patch"}


def hole_mesh(diameter: float = 1.0, length: float = 10.0, chamber_diameter: float | None = None,
              chamber_length: float | None = None, n_side: int = 8, n_radial: int = 12, nz: int = 40,
              n_chamber: int = 12, nz_chamber: int = 16, first_height: float | None = None,
              first_dz: float | None = None, core: float = 0.6, roundness: float = 0.35) -> Mesh3D:
    """Trou d'axe z, de z = 0 (entrée à arête vive) à z = length, alimenté par une chambre cylindrique de même axe,
    de z = −chamber_length à 0.

    Frontières : inlet (fond de la chambre, z = −chamber_length), chamber (paroi latérale de la chambre), plate (face
    percée, z = 0), hole (paroi du trou), outlet (z = length).
    Section du trou : disque « papillon » (mesh2d/disk.py) de n_side² + 4 n_side n_radial mailles ; la chambre le
    prolonge par n_chamber couronnes. first_height : première maille à la paroi du trou (défaut : diameter / 50), des
    deux côtés de l'arête ; first_dz : hauteur des mailles qui touchent la face percée (défaut : first_height)."""
    R, L = 0.5 * diameter, length
    Rc = 0.5 * (chamber_diameter if chamber_diameter is not None else 4.0 * diameter)
    H = chamber_length if chamber_length is not None else 2.0 * diameter
    ints = dict(n_side=(n_side, 2), n_radial=(n_radial, 1), nz=(nz, 1), n_chamber=(n_chamber, 1),
                nz_chamber=(nz_chamber, 1))
    bad = [f"{k} ≥ {m}" for k, (v, m) in ints.items() if int(v) != v or v < m]
    bad += [f"{k} > 0" for k, v in (("diameter", R), ("length", L), ("chamber_length", H)) if not v > 0]
    if not Rc > R:
        bad.append("chamber_diameter > diameter")
    if not 0.0 < core < 1.0:
        bad.append("0 < core < 1")
    if bad:
        raise ValueError("[mesh] type = \"hole\" : " + ", ".join(bad) + " attendu.")
    first = first_height or diameter / 50.0
    dz = first_dz or first
    p0, c0, wall = disk_points(R, n_side, n_radial, first, core, roundness)
    ring0 = wall[:, 0]                                     # points du bord du trou, dans l'ordre
    m, nd, nc0 = len(ring0), len(p0), len(c0)
    r = R + geometric_layers(n_chamber, first, Rc - R)[1:]
    p2 = np.vstack([p0, (p0[ring0][None] * (r / R)[:, None, None]).reshape(-1, 2)])
    num = np.vstack([ring0[None], nd + np.arange(n_chamber * m).reshape(n_chamber, m)])
    nxt = np.roll(num, -1, axis=1)
    ring = np.stack([num[:-1], num[1:], nxt[1:], nxt[:-1]], -1).reshape(-1, 4)
    c2, n2 = np.vstack([c0, ring]), len(p2)
    zc = -geometric_layers(nz_chamber, dz, H)[::-1]        # chambre : fin près de la face percée
    zh = geometric_layers(nz, dz, L)[1:]
    pts = np.vstack([np.column_stack([np.tile(p2, (len(zc), 1)), np.repeat(zc, n2)]),
                     np.column_stack([np.tile(p0, (nz, 1)), np.repeat(zh, nd)])])
    # premier point du niveau k du trou (k = 0 : le plan z = 0, commun à la chambre)
    off = np.concatenate([[nz_chamber * n2], (nz_chamber + 1) * n2 + nd * np.arange(nz)])

    def stack(q, lo, hi):                                  # mailles entre deux niveaux
        return np.concatenate([np.concatenate([q + a, q + b], axis=1) for a, b in zip(lo, hi)])

    def side(e, lo, hi):
        return np.concatenate([np.stack([e[:, 0] + a, e[:, 1] + a, e[:, 1] + b, e[:, 0] + b], -1)
                               for a, b in zip(lo, hi)])
    lev = n2 * np.arange(nz_chamber + 1)
    cells = np.vstack([stack(c2, lev[:-1], lev[1:]), stack(c0, off[:-1], off[1:])])
    outer = np.column_stack([num[-1], nxt[-1]])
    faces = {"inlet": c2, "chamber": side(outer, lev[:-1], lev[1:]), "plate": c2[nc0:] + lev[-1],
             "hole": side(wall, off[:-1], off[1:]), "outlet": c0 + off[-1]}
    return Mesh3D(pts, cells, faces, patch_types=dict(PATCHES))


def hole_cells(m: dict) -> int:
    """Nombre de mailles de [mesh] type = "hole" (table du cas), sans construire le maillage."""
    side, nr, nz, nc, nzc = (int(m.get(k, d)) for k, d in (("n_side", 8), ("n_radial", 12), ("nz", 40),
                                                           ("n_chamber", 12), ("nz_chamber", 16)))
    return side * (side + 4 * nr) * (nz + nzc) + 4 * side * nc * nzc


def hole_ratios(m: dict, target: float = 1.3) -> dict:
    """Rapport de taille entre deux mailles voisines de [mesh] type = "hole" (table du cas) : {clé : (rapport, nombre de
    mailles pour lequel il tombe à target)}. Mêmes longueurs et mêmes défauts que hole_mesh."""
    R = 0.5 * float(m.get("diameter", 1.0))
    first = float(m.get("first_height") or 2.0 * R / 50.0)
    dz = float(m.get("first_dz") or first)
    size = {"n_radial": (12, first, R * (1.0 - float(m.get("core", 0.6)))),
            "n_chamber": (12, first, 0.5 * float(m.get("chamber_diameter") or 8.0 * R) - R),
            "nz": (40, dz, float(m.get("length", 10.0))),
            "nz_chamber": (16, dz, float(m.get("chamber_length") or 4.0 * R))}
    out = {}
    for key, (n, h, total) in size.items():
        if not (0.0 < h and 0.0 < total):
            raise ValueError(f"{key} : longueur ou première maille négative ou nulle")       # refusé ailleurs, avec le détail
        r = geometric_layers(int(m.get(key, n)), h, total)
        q = (r[2] - r[1]) / (r[1] - r[0]) if len(r) > 2 else 1.0
        out[key] = (float(q), int(np.ceil(np.log1p((target - 1.0) * total / h) / np.log(target))))
    return out
