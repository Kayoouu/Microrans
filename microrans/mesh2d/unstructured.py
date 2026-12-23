"""Maillages non structurés : triangles (DistMesh) et hybride couches limites + triangles.

- `triangulate` : algorithme DistMesh (Persson & Strang, SIAM Review 46, 2004) : les points
  sont des nœuds d'un réseau de ressorts dont la longueur au repos suit une fonction taille
  h(x) ; le domaine est défini par une distance signée (objets CSG). Triangles de bonne qualité,
  raffinement local par zones.
- `hybrid_mesh` : couches de quadrilatères extrudées depuis les parois (« inflation layers »
  de Fluent, « addLayers » de snappyHexMesh) pour résoudre la couche limite, puis triangles.
"""
from __future__ import annotations

import warnings

import numpy as np
from scipy.spatial import Delaunay

from ..stop import check_stop
from .geometry import Polygon, Shape, signed_area
from .mesh import Mesh2D
from .ogrid import _normals, fan_normals


def surface_sizes(curve: np.ndarray, h_surface: float, angle: float, growth: float,
                  corner_angle: float = 30.0) -> np.ndarray:
    """Taille de maille en chaque sommet d'une polyligne fermée : h_surface, réduite là où la
    courbe tourne, pour que deux mailles voisines fassent au plus `angle` degrés entre elles
    (taille = angle · rayon de courbure), puis croissance ≤ `growth` le long de la courbe.
    Sommet anguleux (virage > corner_angle) : h_surface · 2 angle / virage. Au plus 50 fois plus
    petit que h_surface (petits congés, points de fichier bruités)."""
    t = np.roll(curve, -1, axis=0) - curve
    L = np.maximum(np.linalg.norm(t, axis=1), 1e-300)
    a = np.arctan2(t[:, 1], t[:, 0])
    turn = np.abs((a - np.roll(a, 1) + np.pi) % (2 * np.pi) - np.pi)
    corner = np.where(turn > np.radians(corner_angle), turn, 0.0)
    turn[corner > 0] = 0.0
    # moyenne sur 3 sommets : longueur associée à un sommet = demi-somme des arêtes voisines
    ds = 0.5 * (L + np.roll(L, 1))
    kappa = (turn + np.roll(turn, 1) + np.roll(turn, -1)) / (ds + np.roll(ds, 1) + np.roll(ds, -1))
    h = np.clip(np.radians(angle) / np.maximum(kappa, 1e-300), h_surface / 50, h_surface)
    # sommet anguleux (bord de fuite) : l'éventail de mailles qui l'entoure doit se répartir
    # sur plusieurs points, sinon une seule maille prend tout l'angle
    h = np.where(corner > 0, h_surface * np.minimum(1.0, 2.0 * np.radians(angle)
                                                    / np.maximum(corner, 1e-300)), h)
    n = len(h)
    for _ in range(2):                             # deux tours : courbe fermée
        for i in range(n):
            h[i] = min(h[i], h[i - 1] + growth * L[i - 1])
        for i in range(n - 1, -1, -1):
            h[i] = min(h[i], h[(i + 1) % n] + growth * L[i])
    return h


def surface_curve(body: Shape, h_surface: float, angle: float, growth: float) -> np.ndarray:
    """Points de maillage sur un corps : pas h_surface, réduit selon la courbure (surface_sizes).
    Corps assez peu courbé, ou angle nul : pas constant."""
    plain = body.boundary_curve(h=h_surface)
    if not angle:
        return plain
    fine = body.native_curve()
    if signed_area(fine) < 0:
        fine = fine[::-1]
    corner = getattr(getattr(body, "shape", body), "sharp_angle", 30.0)
    h = surface_sizes(fine, h_surface, angle, growth, corner)
    if h.min() > 0.99 * h_surface:
        return plain
    t = np.roll(fine, -1, axis=0) - fine
    a = np.arctan2(t[:, 1], t[:, 0])
    turn = np.abs((a - np.roll(a, 1) + np.pi) % (2 * np.pi) - np.pi)
    first = np.nonzero(turn > np.radians(corner))[0]
    first = first if len(first) else np.array([int(np.argmin(h))])
    out = []
    for k, i in enumerate(first):                  # tronçons entre sommets anguleux
        j = first[(k + 1) % len(first)]
        idx = np.arange(i, j + 1 if j > i else j + len(fine) + 1) % len(fine)
        p, hp = fine[idx], h[idx]
        s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(p, axis=0), axis=1))])
        u = np.union1d(s, np.linspace(0.0, s[-1], 20 * len(s)))
        w = 1.0 / np.interp(u, s, hp)
        cum = np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(u))])
        m = max(int(np.ceil(cum[-1])), 1 if len(first) > 1 else 8)
        x = np.interp(np.linspace(0.0, cum[-1], m, endpoint=False), cum, u)
        out.append(np.column_stack([np.interp(x, s, p[:, 0]), np.interp(x, s, p[:, 1])]))
    return np.vstack(out)


def _local_lengths(curve: np.ndarray) -> np.ndarray:
    L = np.linalg.norm(np.roll(curve, -1, axis=0) - curve, axis=1)
    return 0.5 * (L + np.roll(L, 1))


def surface_refinement(body: Shape, h_surface: float, angle: float, growth: float) -> dict:
    """Zone de raffinement (voir size_function) d'un corps maillé en triangles : h_surface,
    réduit selon la courbure comme dans surface_curve."""
    out = {"shape": body, "h": h_surface, "growth": growth}
    try:
        curve = surface_curve(body, h_surface, angle, growth)
        if not angle or len(curve) == len(body.boundary_curve(h=h_surface)):
            return out
    except NotImplementedError:                    # forme sans courbe de frontière
        return out
    k = np.arange(4) / 4.0                         # 4 points par arête : distance au bord précise
    suiv = np.roll(curve, -1, axis=0)
    dense = (curve[:, None] + k[None, :, None] * (suiv - curve)[:, None]).reshape(-1, 2)
    L = _local_lengths(curve)
    h = (L[:, None] + k[None, :] * (np.roll(L, -1) - L)[:, None]).ravel()
    return dict(out, curve=dense, h=np.minimum(h, h_surface))


def size_function(h_max: float, refinements=()):
    """Fonction taille h(p) = min(h_max, min_i(h_i + g_i · distance_à_l_objet_i)).

    refinements : liste de dicts {"shape": Shape, "h": taille près de l'objet,
                  "growth": croissance (≈ 0.1-0.3)}. "h" peut être un tableau, une taille par
                  point de "curve" (points de la frontière) : taille du point le plus proche.
    """
    from scipy.spatial import cKDTree
    refs = [dict(r, tree=cKDTree(r["curve"])) if r.get("curve") is not None else r
            for r in refinements]

    def h(p):
        out = np.full(len(p), float(h_max))
        for r in refs:
            if "tree" in r:
                d, i = r["tree"].query(p)
                out = np.minimum(out, np.asarray(r["h"])[i] + r.get("growth", 0.2) * d)
                continue
            d = np.abs(r["shape"].sdf(p))
            out = np.minimum(out, r["h"] + r.get("growth", 0.2) * d)
        return out
    return h


def _sample_curve_by_size(curve: np.ndarray, h, closed: bool = True) -> np.ndarray:
    """Échantillonne une polyligne avec un pas local ≈ h(x)."""
    pts = np.vstack([curve, curve[:1]]) if closed else curve
    seg = np.linalg.norm(np.diff(pts, axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(seg)])
    # suréchantillonnage fin puis intégration de ds/h
    m = max(int(s[-1] / (0.25 * np.min(h(pts)))) + 2, 8 * len(pts))
    u = np.linspace(0.0, s[-1], min(m, 200_000))
    fine = np.column_stack([np.interp(u, s, pts[:, 0]), np.interp(u, s, pts[:, 1])])
    w = 1.0 / h(fine)
    cum = np.concatenate([[0.0], np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(u))])
    n = max(int(np.round(cum[-1])), 3)
    targets = np.linspace(0.0, cum[-1], n, endpoint=not closed)
    uu = np.interp(targets, cum, u)
    return np.column_stack([np.interp(uu, s, pts[:, 0]), np.interp(uu, s, pts[:, 1])])


_BLOC = 32                                         # côté d'un bloc de points, en nœuds


def _initial_points(domain: Shape, h, bbox, h_min, h_max, rng):
    """Points intérieurs : réseaux hexagonaux imbriqués (densité ∝ 1/h²).

    Chaque réseau n'est construit que par blocs, là où sa taille peut servir : couvrir tout le
    domaine au pas h_min demanderait 1.5e8 points pour un profil (h = 0.016) dans un domaine de
    200 cordes. Un bloc est écarté si h ne peut y descendre sous 2 fois le pas, en supposant
    que h croît au plus comme la distance (au-delà, les tailles ne se raccordent pas)."""
    x0, y0, x1, y1 = bbox
    pts = []
    level_h = h_max
    blocs = None                                   # coins (i, j) des blocs du niveau courant
    while True:
        check_stop()                               # U20 : « Arrêter » de l'interface
        dx = level_h
        dy = dx * np.sqrt(3) / 2
        xs = np.arange(x0, x1 + dx, dx)
        ys = np.arange(y0, y1 + dy, dy)
        nx, ny = len(xs), len(ys)
        if blocs is None:
            bi, bj = np.meshgrid(np.arange(0, nx, _BLOC), np.arange(0, ny, _BLOC))
            blocs = np.column_stack([bi.ravel(), bj.ravel()])
        centre = np.column_stack([x0 + (blocs[:, 0] + 0.5 * _BLOC) * dx,
                                  y0 + (blocs[:, 1] + 0.5 * _BLOC) * dy])
        rayon = 0.5 * (_BLOC + 1) * np.hypot(dx, dy)
        blocs = blocs[(h(centre) - rayon < 2 * level_h) | (level_h >= h_max * 0.999)]
        k = np.arange(_BLOC)
        i = (blocs[:, 0, None, None] + k[None, None, :]).repeat(_BLOC, axis=1).ravel()
        j = (blocs[:, 1, None, None] + k[None, :, None]).repeat(_BLOC, axis=2).ravel()
        dedans = (i < nx) & (j < ny)
        i, j = i[dedans], j[dedans]
        ordre = np.lexsort((i, j))
        i, j = i[ordre], j[ordre]
        P = np.column_stack([xs[i] + (j % 2) * dx / 2, ys[j]])
        hp = h(P)
        upper = np.inf if level_h >= h_max * 0.999 else 2 * level_h
        keep = (hp >= level_h) & (hp < upper) if level_h > h_min * 1.001 else (hp < upper)
        P = P[keep]
        if len(P):
            pts.append(P + rng.uniform(-0.05, 0.05, P.shape) * level_h)
        if level_h <= h_min * 1.001:
            break
        suivant = max(level_h / 2, h_min)
        # blocs du niveau suivant qui recouvrent les blocs gardés (coordonnées réelles)
        q = level_h / suivant
        bas = np.floor(blocs * q / _BLOC).astype(int)
        haut = np.floor((blocs + _BLOC) * q / _BLOC).astype(int)
        n = int((haut - bas).max()) + 1 if len(blocs) else 0
        K, L = np.meshgrid(np.arange(n), np.arange(n))
        c = bas[:, None] + np.column_stack([K.ravel(), L.ravel()])[None]
        c = np.unique(c[np.all(c <= haut[:, None], axis=2)], axis=0)
        blocs = c * _BLOC
        level_h = suivant
    P = np.vstack(pts) if pts else np.empty((0, 2))
    d = domain.sdf(P)
    return P[d < -0.4 * h(P)] if len(P) else P


def triangulate(domain: Shape, h_max: float, refinements=(), h=None, fixed_points=None,
                sample_leaves=None, max_iter: int = 300, dptol: float = 2e-3,
                seed: int = 0, verbose: bool = False, constrained=()) -> Mesh2D:
    """Maillage triangulaire d'un domaine CSG (DistMesh).

    domain : objet géométrique (ex. Rectangle(...) - Circle(...)).
    h_max  : taille maximale ; refinements : zones de raffinement (voir size_function).
    fixed_points : points imposés (ex. sommets d'une couche limite).
    sample_leaves : objets dont la frontière est échantillonnée (défaut : tous).
    constrained : objets dont la frontière ne doit contenir QUE des points fixes (raccord
        conforme avec des couches limites).
    """
    rng = np.random.default_rng(seed)
    hfun = h or size_function(h_max, refinements)
    bb = domain.bbox()
    pad = 1e-9 * max(bb[2] - bb[0], bb[3] - bb[1])
    # taille minimale effective
    probe = np.column_stack([rng.uniform(bb[0], bb[2], 20000), rng.uniform(bb[1], bb[3], 20000)])
    # C33 : dans un grand domaine, presque aucun de ces points ne tombe près d'un petit corps,
    # et la taille demandée sur ce corps n'était pas vue (triangles 3 à 30 fois trop gros)
    pres = [np.asarray(fixed_points, float)] if fixed_points is not None and len(fixed_points) \
        else []
    pres += [r["curve"] for r in refinements if r.get("curve") is not None]
    for objet in [*domain.leaves(), *(r["shape"] for r in refinements)]:
        try:
            pres.append(objet.boundary_curve(n=400))
        except NotImplementedError:
            continue
    probe = np.vstack([probe, *pres])
    leaves = sample_leaves if sample_leaves is not None else domain.leaves()
    bpts = []
    for leaf in leaves:
        try:
            curve = leaf.boundary_curve(h=0.25 * min(hfun(probe).min(), h_max))
        except NotImplementedError:
            continue
        bpts.append(_sample_curve_by_size(curve, hfun))
    bpts = np.vstack(bpts) if bpts else np.empty((0, 2))
    if len(bpts):
        bpts = bpts[np.abs(domain.sdf(bpts)) < 1e-6 * (bb[2] - bb[0]) + pad]
    h_min = min(hfun(probe).min(), hfun(bpts).min() if len(bpts) else np.inf)
    pfix = domain.corners()
    if fixed_points is not None and len(fixed_points):
        pfix = np.vstack([pfix, np.asarray(fixed_points, float)]) if len(pfix) else \
            np.asarray(fixed_points, float)
    pint = _initial_points(domain, hfun, bb, h_min, h_max, rng)
    # retirer les points trop proches des points fixes / de frontière
    from scipy.spatial import cKDTree
    anchors = np.vstack([a for a in (pfix, bpts) if len(a)]) if (len(pfix) + len(bpts)) else None
    if anchors is not None and len(bpts):
        dist, _ = cKDTree(pfix).query(bpts) if len(pfix) else (np.full(len(bpts), np.inf), None)
        bpts = bpts[dist > 0.5 * hfun(bpts)]
        anchors = np.vstack([a for a in (pfix, bpts) if len(a)])
    if anchors is not None and len(pint):
        dist, _ = cKDTree(anchors).query(pint)
        pint = pint[dist > 0.6 * hfun(pint)]
    nfix = len(pfix)
    p = np.vstack([a for a in (pfix, bpts, pint) if len(a)])

    # Tolérances LOCALES (C34) : prises sur h_min, elles tombaient au niveau de l'arrondi des
    # coordonnées quand le domaine est grand devant la plus petite maille (200 cordes, h_min =
    # 2.4e-3) : points mal reprojetés sur la frontière (4.5e-5) et triangles plats conservés entre
    # eux, jusqu'à 2e5 fois plus petits que leurs voisins ; le solveur couplé en divergeait.
    # Triangulation centrée : loin de l'origine, qhull (x² + y²) perd des points.
    geps = 1e-3
    arrondi = np.finfo(float).eps * max(np.abs(bb))
    centre = np.array([0.5 * (bb[0] + bb[2]), 0.5 * (bb[1] + bb[3])])
    Fscale, deltat, ttol = 1.2, 0.2, 0.1
    pold = np.full_like(p, np.inf)
    bars = None
    for it in range(max_iter):
        check_stop()                               # U20 : avant, maillage mené à son terme
        hp = hfun(p)
        # re-triangulation si les points ont notablement bougé (centile : quelques nœuds
        # oscillant près d'une frontière ne doivent pas tout déclencher)
        if bars is None or np.percentile(np.linalg.norm(p - pold, axis=1) / hp, 99) > ttol:
            pold = p.copy()
            tri = Delaunay(p - centre).simplices
            g = p[tri].mean(axis=1)
            tri = tri[domain.sdf(g) < -geps * hfun(g)]
            e = np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
            bars = np.unique(np.sort(e, axis=1), axis=0)
        bv = p[bars[:, 0]] - p[bars[:, 1]]
        L = np.linalg.norm(bv, axis=1)
        hb = 0.5 * (hp[bars[:, 0]] + hp[bars[:, 1]])
        L0 = hb * Fscale * np.sqrt(np.sum(L ** 2) / np.sum(hb ** 2))
        F = np.maximum(L0 - L, 0.0)
        Fv = (F / L)[:, None] * bv
        Ft = np.zeros_like(p)
        for k in range(2):
            Ft[:, k] += np.bincount(bars[:, 0], Fv[:, k], len(p))
            Ft[:, k] -= np.bincount(bars[:, 1], Fv[:, k], len(p))
        Ft[:nfix] = 0.0
        p = p + deltat * Ft
        d = domain.sdf(p)
        out = d > 0
        if np.any(out):
            q = p[out]
            deps = np.sqrt(np.maximum(arrondi, np.finfo(float).eps * hp[out]) * hp[out])
            gx = (domain.sdf(q + np.column_stack([deps, 0 * deps])) - d[out]) / deps
            gy = (domain.sdf(q + np.column_stack([0 * deps, deps])) - d[out]) / deps
            g2 = np.maximum(gx ** 2 + gy ** 2, 1e-300)
            p[out] = q - (d[out] / g2)[:, None] * np.column_stack([gx, gy])
        inner = d < -geps * hp
        move = np.percentile(deltat * np.linalg.norm(Ft[inner], axis=1) / hp[inner], 99) \
            if np.any(inner) else 0.0
        if verbose and it % 50 == 0:
            print(f"  distmesh it {it}: {len(p)} points, déplacement max {move:.2e}")
        if move < dptol:
            break
    if constrained:
        # retirer les nœuds non fixes reprojetés sur une frontière contrainte
        hp = hfun(p)
        drop = np.zeros(len(p), dtype=bool)
        for c in constrained:
            drop |= np.abs(c.sdf(p)) < 0.3 * hp
        drop[:nfix] = False
        p = p[~drop]
    tri = Delaunay(p - centre).simplices
    g = p[tri].mean(axis=1)
    tri = tri[domain.sdf(g) < -geps * hfun(g)]
    # triangles dégénérés
    a, b, c = p[tri[:, 0]], p[tri[:, 1]], p[tri[:, 2]]
    area = 0.5 * np.abs((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1]) - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1]))
    tri = tri[area > 1e-12 * h_min ** 2]
    used = np.unique(tri)
    remap = -np.ones(len(p), dtype=int)
    remap[used] = np.arange(len(used))
    p, tri = p[used], remap[tri]
    return _mesh_from_triangles(p, tri, domain, hfun)


def _mesh_from_triangles(p, tri, domain: Shape, hfun, extra_boundary=None) -> Mesh2D:
    e = np.vstack([tri[:, [0, 1]], tri[:, [1, 2]], tri[:, [2, 0]]])
    es = np.sort(e, axis=1)
    uniq, cnt = np.unique(es, axis=0, return_counts=True)
    bedges = uniq[cnt == 1]
    mid = 0.5 * (p[bedges[:, 0]] + p[bedges[:, 1]])
    names = domain.patch_of(mid)
    inner = domain.sdf(mid) < -0.25 * hfun(mid)
    if np.any(inner):
        warnings.warn(f"{int(inner.sum())} arête(s) frontière à l'intérieur du domaine "
                      "(trou dans la triangulation).", stacklevel=2)
        names[inner] = "defaultFaces"
    boundary = {}
    for nm in dict.fromkeys(names):
        boundary[nm] = bedges[names == nm]
    types = {}
    for leaf in domain.leaves():
        for nm in leaf.patch_names():
            types.setdefault(nm, getattr(leaf, "patch_type", "patch"))
    return Mesh2D(p, tri, boundary, types)


def triangle_quality(mesh: Mesh2D) -> np.ndarray:
    """Qualité q = 2 r_inscrit / r_circonscrit des triangles (1 = équilatéral)."""
    tris = mesh.cell_nodes[mesh.cell_nv == 3][:, :3]
    p = mesh.points
    a = np.linalg.norm(p[tris[:, 1]] - p[tris[:, 2]], axis=1)
    b = np.linalg.norm(p[tris[:, 2]] - p[tris[:, 0]], axis=1)
    c = np.linalg.norm(p[tris[:, 0]] - p[tris[:, 1]], axis=1)
    return (b + c - a) * (c + a - b) * (a + b - c) / (a * b * c)


def inflation_layers(body: Shape, n_layers: int, first_height: float, ratio: float = 1.2,
                     h_surface: float | None = None, n_surface: int | None = None,
                     normal_smoothing: int = 5, surface_angle: float = 0.0,
                     growth: float = 0.2):
    """Couches de quadrilatères extrudées depuis la frontière d'un corps.

    Retourne (points (n_s, n_layers+1, 2), épaisseur totale).
    """
    curve = body.boundary_curve(n=n_surface) if n_surface else \
        surface_curve(body, h_surface, surface_angle, growth)
    if signed_area(curve) < 0:
        curve = curve[::-1]
    # C36 : éventail du bord de fuite et des coins aussi fin que surface_angle le demande
    # (5 passes : 39° entre deux lignes au bord de fuite, quel que soit le maillage)
    nrm = fan_normals(curve, 2.0 * surface_angle) if surface_angle and not n_surface else \
        _normals(curve, normal_smoothing)
    t = first_height * (ratio ** np.arange(n_layers + 1) - 1) / (ratio - 1) if ratio != 1 else \
        first_height * np.arange(n_layers + 1)
    return curve[:, None] + t[None, :, None] * nrm[:, None], float(t[-1])


def hybrid_mesh(outer: Shape, bodies: list[Shape], h_max: float, h_surface: float,
                n_layers: int = 10, first_height: float = 1e-3, ratio: float = 1.2,
                growth: float = 0.2, n_surface: dict | None = None, refinements=(),
                max_iter: int = 300, verbose: bool = False, surface_angle: float = 0.0) -> Mesh2D:
    """Maillage hybride : couches de quadrilatères autour des corps + triangles ailleurs.

    outer : domaine extérieur (ex. Rectangle avec noms inlet/outlet/...) ;
    bodies : corps (leurs noms deviennent des patches 'wall').
    """
    quad_meshes, holes, fixed = [], [], []
    refs = list(refinements)
    for body in bodies:
        ns = (n_surface or {}).get(body.name)
        X, thick = inflation_layers(body, n_layers, first_height, ratio, h_surface, ns,
                                    surface_angle=surface_angle, growth=growth)
        n = X.shape[0]
        idx = np.arange(n * (n_layers + 1)).reshape(n, n_layers + 1)
        ip = np.roll(np.arange(n), -1)
        cells = np.stack([idx[:, :-1], idx[ip, :-1], idx[ip, 1:], idx[:, 1:]], axis=-1).reshape(-1, 4)
        pts = X.reshape(-1, 2)
        q = pts[cells]
        area = 0.5 * np.sum(q[..., 0] * np.roll(q[..., 1], -1, axis=1)
                            - np.roll(q[..., 0], -1, axis=1) * q[..., 1], axis=1)
        if np.any(np.sign(area) != np.sign(np.median(area))):
            raise ValueError(f"Couches limites retournées autour de '{body.name}' : réduire "
                             "n_layers/first_height/ratio.")
        top = X[:, -1]
        quad_meshes.append(Mesh2D(pts, cells, {body.name: np.column_stack([idx[:, 0], idx[ip, 0]]),
                                               f"_{body.name}_top": np.column_stack([idx[:, -1], idx[ip, -1]])},
                                  {body.name: "wall"}))
        hole = Polygon(top, name=f"_{body.name}_top", sharp_angle=179.9)
        holes.append(hole)
        fixed.append(top)
        # taille des triangles = celle, locale, du sommet des couches
        refs.append({"shape": hole, "curve": top, "h": _local_lengths(top), "growth": growth})
    domain = outer
    for hole in holes:
        domain = domain - hole
    tri_mesh = triangulate(domain, h_max, refinements=refs, fixed_points=np.vstack(fixed),
                           sample_leaves=outer.leaves(), max_iter=max_iter, verbose=verbose,
                           constrained=holes)
    merged = Mesh2D.merge(quad_meshes + [tri_mesh], patch_types={b.name: "wall" for b in bodies})
    left = [p for p in merged.patches if p.name.startswith("_") and p.size > 0]
    if left:
        warnings.warn("Raccord couches/triangles non conforme sur "
                      f"{sum(p.size for p in left)} face(s).", stacklevel=2)
    return merged
