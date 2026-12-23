"""Points de maillage sur un corps : courbe lisse entre les points d'un fichier de contour, et
répartition des mailles d'un maillage en O ou en C selon la courbure et le bord de fuite.

C60. Un profil lu dans un fichier était découpé à pas constant, sur les cordes entre ses points :
une seule maille au bord d'attaque. NACA 0012 (SA, Re = 1e6, α = 10°, maillage en O 128 × 64) :
C_d = 0.0324 avec 160 points dans le fichier, 0.0401 avec 60, contre 0.0167 pour le même profil
créé par microrans, sans aucun message.
"""
from __future__ import annotations

import numpy as np

MIN_POINTS = 20            # en dessous, un fichier de points décrit un polygone, pas une courbe
MAX_TURN = 2.0             # degrés entre deux cordes voisines de la courbe lissée
SHORT = 0.03               # tronçon court (culot d'un bord de fuite épais), en fraction du périmètre
# parts des points : NEAR_EDGE près des bords de fuite, CURVED selon courbure^POWER, le reste à
# pas constant. Choix mesuré sur le NACA 0012 (docs/audit_utilisateur.md, C60).
NEAR_EDGE, CURVED, POWER = 0.3, 0.35, 0.7
EDGE_LENGTH = 0.2          # longueur resserrée derrière un bord de fuite, en fraction du périmètre
WINDOW = 0.004             # demi-largeur de lissage de la courbure, en fraction du périmètre


def _open(points) -> np.ndarray:
    p = np.asarray(points, float)
    if np.allclose(p[0], p[-1]):
        p = p[:-1]
    keep = np.linalg.norm(np.roll(p, -1, axis=0) - p, axis=1) > 0.0
    return p[keep]


def _edges(p):
    """Longueurs, directions des arêtes, virage signé (rad) en chaque sommet."""
    e = np.roll(p, -1, axis=0) - p
    length = np.linalg.norm(e, axis=1)
    a = np.arctan2(e[:, 1], e[:, 0])
    turn = (a - np.roll(a, 1) + np.pi) % (2 * np.pi) - np.pi
    return length, e / length[:, None], turn


def smooth_contour(points, sharp_angle: float = 60.0) -> np.ndarray:
    """Courbe lisse passant par les points d'un contour fermé (fichier .dat, .txt, .csv) :
    cubique d'Hermite, tangente du cercle passant par trois points voisins ; cordes de
    MAX_TURN degrés au plus. Restent droits : les contours de moins de MIN_POINTS points, les
    segments plus de trois fois plus longs que leur voisin. Restent anguleux : les sommets de
    plus de sharp_angle degrés, et ceux qui tournent 2.5 fois plus que leurs deux voisins."""
    p = _open(points)
    if len(p) < MIN_POINTS:
        return p
    length, d, turn = _edges(p)
    t = np.degrees(np.abs(turn))
    corner = (t > sharp_angle) | ((t > 3.0) & (t > 1.25 * (np.roll(t, 1) + np.roll(t, -1))))
    lp, dp = np.roll(length, 1), np.roll(d, 1, axis=0)
    tan = dp * length[:, None] + d * lp[:, None]
    tan[lp > 3 * length] = dp[lp > 3 * length]
    tan[length > 3 * lp] = d[length > 3 * lp]
    tan /= np.linalg.norm(tan, axis=1)[:, None]
    t0, t1 = tan.copy(), np.roll(tan, -1, axis=0)         # tangentes aux deux bouts de l'arête
    c0, c1 = corner, np.roll(corner, -1)

    def arc(a):                                           # autre bout de l'arc de même corde
        return 2.0 * np.sum(a * d, axis=1)[:, None] * d - a
    e0, e1 = arc(t1), arc(t0)
    t0[c0 & ~c1], t1[c1 & ~c0] = e0[c0 & ~c1], e1[c1 & ~c0]
    t0[c0 & c1], t1[c0 & c1] = d[c0 & c1], d[c0 & c1]
    half = np.maximum(np.arccos(np.clip(np.sum(t0 * d, axis=1), -1.0, 1.0)),
                      np.arccos(np.clip(np.sum(t1 * d, axis=1), -1.0, 1.0)))
    k = np.clip(np.ceil(np.degrees(2.0 * half) / MAX_TURN - 1e-6).astype(int), 1, 40)
    size = length * np.where(half > 1e-6, half / np.sin(np.clip(half, 1e-6, 1.5)), 1.0)
    i = np.repeat(np.arange(len(p)), k)
    u = np.concatenate([np.arange(m) / m for m in k])[:, None]
    q = np.roll(p, -1, axis=0)
    return ((2 * u ** 3 - 3 * u ** 2 + 1) * p[i] + (3 * u ** 2 - 2 * u ** 3) * q[i]
            + size[i, None] * ((u ** 3 - 2 * u ** 2 + u) * t0[i] + (u ** 3 - u ** 2) * t1[i]))


def _smoothed_curvature(s, total, turn, length, x):
    """Courbure |dφ/ds| aux abscisses x : virage de chaque sommet réparti sur les demi-arêtes
    voisines (au plus 3 fois la plus courte), puis moyenne glissante."""
    lp = np.roll(length, 1)
    a, b = 0.5 * np.minimum(lp, 3 * length), 0.5 * np.minimum(length, 3 * lp)
    knots = np.column_stack([s - a, s + b]).ravel()
    c = np.cumsum(turn)
    phi = np.column_stack([c - turn, c]).ravel()
    knots = np.concatenate([knots - total, knots, knots + total])
    phi = np.concatenate([phi - c[-1], phi, phi + c[-1]])
    w = WINDOW * total
    return np.abs(np.interp(x + w, knots, phi) - np.interp(x - w, knots, phi)) / (2 * w)


def distribute_points(points, n: int, corner_angle: float = 30.0) -> np.ndarray:
    """n points sur un contour fermé, dont tous ses sommets anguleux : resserrés là où le contour
    est courbé (bord d'attaque) et vers les bords de fuite (sommet ou culot étroit qui tourne de
    plus de 120°). Courbure constante et pas de bord de fuite : pas constant."""
    p = _open(points)
    length, _, turn = _edges(p)
    sharp = np.nonzero(np.abs(turn) > np.radians(corner_angle))[0]
    if len(sharp):                                        # départ sur un sommet anguleux
        p, length, turn = (np.roll(v, -sharp[0], axis=0) for v in (p, length, turn))
        sharp = sharp - sharp[0]
    n = max(int(n), len(sharp), 3)
    s = np.concatenate([[0.0], np.cumsum(length)])
    total = s[-1]
    ends = np.append(s[sharp], total) if len(sharp) else np.array([0.0, total])
    parts = np.diff(ends)
    # bords de fuite : virage total du groupe de sommets que relient des tronçons courts
    group = np.cumsum(np.concatenate([[0], parts[:-1] > SHORT * total])) if len(sharp) else []
    edge = np.zeros(len(parts) + 1, bool)
    if len(sharp):
        if parts[-1] <= SHORT * total:                    # le dernier groupe rejoint le premier
            group = np.where(group == group[-1], 0, group)
        angle = np.bincount(group, np.abs(turn[sharp]))[group]
        edge = np.append(angle, angle[0]) > np.radians(120.0)
    long = parts > SHORT * total
    x = np.union1d(s, np.linspace(0.0, total, 4000))
    near = EDGE_LENGTH * total * np.linspace(0.0, 1.0, 400) ** 2
    for j in range(len(parts)):
        if long[j]:
            x = np.union1d(x, np.concatenate([ends[j] + near, ends[j + 1] - near]))
    x = x[(x >= 0.0) & (x <= total)]
    xm, dx = 0.5 * (x[1:] + x[:-1]), np.diff(x)
    smooth_turn = np.where(np.isin(np.arange(len(p)), sharp), 0.0, turn)
    curved = _smoothed_curvature(s[:-1], total, smooth_turn, length, xm) ** POWER * dx
    even = dx / total

    def law(y, d):                                        # points en i² sur la longueur d
        return np.where(y < d, 2 * np.sqrt(np.maximum(y, 0.0) / d) - y / d, 1.0)
    if edge.any():
        close = even.copy()
        for j, (a, b) in enumerate(zip(ends[:-1], ends[1:])):
            ea, eb = edge[j], edge[j + 1]
            if not (long[j] and (ea or eb)):
                continue
            m = (xm > a) & (xm < b)
            d = min(EDGE_LENGTH * total, 0.5 * (b - a))
            f = lambda y: 0.5 * ((law(y - a, d) if ea else (y - a) / (b - a))  # noqa: E731
                                 + (1 - law(b - y, d) if eb else (y - a) / (b - a)))
            close[m] = (f(x[1:]) - f(x[:-1]))[m] * (b - a) / total
        even = (1 - NEAR_EDGE) * even + NEAR_EDGE * close
    if curved.sum() > 0:
        even = (1 - CURVED) * even + CURVED * curved / curved.sum()
    cum = np.concatenate([[0.0], np.cumsum(even)])
    cum /= cum[-1]
    at = np.interp(ends, x, cum)
    m = np.maximum(np.round(n * np.diff(at)).astype(int), 1)
    m[np.argmax(m)] += max(n - m.sum(), 0)                # n points au total…
    while m.sum() > n:                                    # … et une maille au moins par tronçon
        m[np.argmax(m)] -= 1
    c = np.concatenate([a + (b - a) * np.arange(k) / k for a, b, k in zip(at[:-1], at[1:], m)])
    u = np.interp(c, cum, x)
    closed = np.vstack([p, p[:1]])
    return np.column_stack([np.interp(u, s, closed[:, 0]), np.interp(u, s, closed[:, 1])])
