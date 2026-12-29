"""Opérateurs discrets 1D sur maillage non uniforme et solveur tridiagonal implicite."""
from __future__ import annotations

import numpy as np
from scipy.linalg import solve_banded

from .grid import Grid


def ddy(grid: Grid, f: np.ndarray) -> np.ndarray:
    """Dérivée première aux noeuds, ordre 2 (centrée à l'intérieur, décentrée aux parois)."""
    y = grid.y
    out = np.empty_like(f)
    h1 = y[1:-1] - y[:-2]
    h2 = y[2:] - y[1:-1]
    out[1:-1] = (-h2 / (h1 * (h1 + h2)) * f[:-2]
                 + (h2 - h1) / (h1 * h2) * f[1:-1]
                 + h1 / (h2 * (h1 + h2)) * f[2:])
    a, b = y[1] - y[0], y[2] - y[1]
    out[0] = (-(2 * a + b) / (a * (a + b)) * f[0] + (a + b) / (a * b) * f[1]
              - a / (b * (a + b)) * f[2])
    a, b = y[-1] - y[-2], y[-2] - y[-3]
    out[-1] = ((2 * a + b) / (a * (a + b)) * f[-1] - (a + b) / (a * b) * f[-2]
               + a / (b * (a + b)) * f[-3])
    return out


def d2dy2(grid: Grid, f: np.ndarray) -> np.ndarray:
    """Dérivée seconde aux noeuds intérieurs (ordre 2) ; valeurs pariétales recopiées."""
    y = grid.y
    out = np.empty_like(f)
    h1 = y[1:-1] - y[:-2]
    h2 = y[2:] - y[1:-1]
    out[1:-1] = 2.0 * (h2 * f[:-2] - (h1 + h2) * f[1:-1] + h1 * f[2:]) / (h1 * h2 * (h1 + h2))
    out[0], out[-1] = out[1], out[-2]
    return out


def integrate(grid: Grid, f: np.ndarray) -> float:
    """Intégrale sur [0, 2h] par la méthode des trapèzes."""
    return float(np.sum(0.5 * (f[1:] + f[:-1]) * grid.dy))


def at_faces(grid: Grid, gamma) -> np.ndarray:
    """Γ aux faces : donné aux faces (n − 1 valeurs), ou moyenne des deux noeuds (n valeurs)."""
    return gamma if gamma.size == grid.n - 1 else 0.5 * (gamma[:-1] + gamma[1:])


def nut_faces(grid: Grid, nut: np.ndarray) -> np.ndarray:
    """ν_t aux faces. Près d'une paroi, ν_t ∝ y⁴ à y⁵ : la moyenne de deux noeuds éloignés est trop forte.
    Interpolée en puissance de la distance d à la paroi (log ν_t linéaire en log d) là où l'écart Δd des
    noeuds est grand devant d, linéaire ailleurs (poids 4(Δd/d)², au plus 1), comme en 2D
    (fv2d.solver.Solver2D.nut_faces). Face de paroi : même puissance que la face suivante."""
    if grid.near_wall is None:
        d, n = grid.wall_distance, grid.n
        a = np.arange(n - 1)
        b = a + 1
        df = 0.5 * (d[a] + d[b])
        blend = np.minimum(4.0 * ((d[b] - d[a]) / df) ** 2, 1.0)
        a[0], b[0], a[-1], b[-1] = 1, 2, n - 2, n - 3
        f = np.flatnonzero(blend > 1e-4)
        a, b = a[f], b[f]
        grid.near_wall = f, a, b, blend[f], np.log(df[f] / d[a]) / np.log(d[b] / d[a])
    f, a, b, blend, r = grid.near_wall
    out = 0.5 * (nut[:-1] + nut[1:])
    small = max(1e-30 * float(np.max(nut)), 1e-300)
    va, vb = np.maximum(nut[a], small), np.maximum(nut[b], small)
    power = va * (vb / va) ** r
    power[0], power[-1] = min(power[0], va[0]), min(power[-1], va[-1])     # ν_t croît depuis la paroi
    out[f] += blend * (power - out[f])
    return out


def _coefficients(grid: Grid, gamma: np.ndarray, root=None):
    """Coefficients (ouest, est) de d/dy(Γ dφ/dy) aux noeuds intérieurs, Γ aux faces ou aux noeuds (at_faces).

    root = (Γ₀, φ connu) : la part uniforme Γ₀ de Γ diffuse comme 2√φ d/dy(Γ₀ d√φ/dy) = d/dy(Γ₀ dφ/dy)
    − 2Γ₀(d√φ/dy)² (k du k-ε) ; flux vu du noeud i : Γ₀ (φ_{i+1} − φ_i)/Δy · 2√φ_i/(√φ_i + √φ_{i+1})."""
    gamma0, phi = (0.0, None) if root is None else root
    cond = (at_faces(grid, gamma) - gamma0) / grid.dy    # conductance de chaque face
    vol = grid.volumes[1:-1]
    a_w, a_e = cond[:-1] / vol, cond[1:] / vol
    if root is not None:
        s = np.sqrt(np.maximum(phi, 1e-300))
        c = gamma0 / grid.dy
        a_w = a_w + c[:-1] / vol * (2.0 * s[1:-1] / (s[1:-1] + s[:-2]))
        a_e = a_e + c[1:] / vol * (2.0 * s[1:-1] / (s[1:-1] + s[2:]))
    return a_w, a_e


def solve_transport(grid: Grid, gamma: np.ndarray, diag: np.ndarray | float,
                    rhs: np.ndarray, wall_values=(0.0, 0.0), root=None, links=None) -> np.ndarray:
    """Résout  diag·φ − d/dy(Γ dφ/dy) = rhs  aux noeuds intérieurs, Dirichlet aux parois.

    Discrétisation volumes finis centrés noeuds : flux aux faces
    Γ_{i+1/2} (φ_{i+1} − φ_i) / Δy_{i+1/2}, avec Γ_{i+1/2} donné, ou moyenne arithmétique (at_faces).
    root : voir `_coefficients`. `links` = (c_w, c_e), aux noeuds intérieurs : ajoute
    c_w (φ_i − φ_{i−1}) + c_e (φ_i − φ_{i+1}).
    """
    n = grid.n
    a_w, a_e = _coefficients(grid, gamma, root)
    if links is not None:
        a_w, a_e = a_w + links[0], a_e + links[1]

    ab = np.zeros((3, n))
    ab[1, 1:-1] = np.broadcast_to(diag, (n,))[1:-1] + a_w + a_e
    ab[1, 0] = ab[1, -1] = 1.0
    ab[0, 2:] = -a_e        # sur-diagonale : A[i, i+1]
    ab[2, :-2] = -a_w       # sous-diagonale : A[i, i-1]

    b = np.array(rhs, dtype=float, copy=True)
    b[0], b[-1] = wall_values
    phi = solve_banded((1, 1), ab, b)
    # Le pivotage LAPACK peut laisser ~1e-14 aux parois : on impose la valeur exacte
    # (sinon √k pariétal ≈ 1e-7 pollue la diffusion de k du k-ε, écrite en √k).
    phi[0], phi[-1] = wall_values
    return phi


def diffusion(grid: Grid, gamma: np.ndarray, phi: np.ndarray, root=None) -> np.ndarray:
    """d/dy(Γ dφ/dy) explicite, même discrétisation que `solve_transport` (0 aux parois)."""
    if root is not None:
        a_w, a_e = _coefficients(grid, gamma, root)
        out = np.zeros_like(phi)
        out[1:-1] = a_w * (phi[:-2] - phi[1:-1]) + a_e * (phi[2:] - phi[1:-1])
        return out
    flux = at_faces(grid, gamma) * np.diff(phi) / grid.dy
    out = np.zeros_like(phi)
    out[1:-1] = (flux[1:] - flux[:-1]) / grid.volumes[1:-1]
    return out
