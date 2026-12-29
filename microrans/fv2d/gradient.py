"""Gradient de Green-Gauss corrigé de l'asymétrie du maillage.

Green-Gauss (fvm.gauss) prend la valeur d'une face à l'intersection de la droite des centres
P-N avec le plan de la face. Si ce point n'est pas le centre de la face (« asymétrie » du
maillage, skewness), l'erreur sur le gradient ne diminue pas quand on raffine. Mesuré sur un
champ linéaire : 23 % en moyenne sur 18 500 mailles hybrides autour d'un cylindre, 32 à 80 % en
tétraèdres. Le C_d d'un cylindre à Re = 40 en triangles s'éloignait de la solution en
raffinant : 1.567, 1.632, 1.647, 1.662 (corrigé : 1.548 à 1.552 sur les mêmes maillages).

Correction : valeur au centre de la face = interpolation linéaire + G_f · r, r allant du point
de la droite des centres au centre de la face. Le gradient G vérifie alors

    G = GG(φ) + S G,     (S G)_P = Σ_f (w G_P + (1 − w) G_N)·r_f  S_f / V_P

un système linéaire résolu par Jacobi par blocs (le bloc dim × dim de chaque cellule est
inversé exactement), avec le nombre de passes qui ramène l'erreur sur un champ linéaire sous
0.1 % en moyenne : 1 à 5 selon le maillage, tétraèdres compris. Green-Gauss reste la base :
les couches étirées près des parois gardent un gradient juste (les moindres carrés, essayés
d'abord, y faisaient diverger un profil NACA hybride à la 9e itération ; sur tétraèdres ils
étaient 15 % plus précis en vitesse sur un canal).

Correction locale (local_weight) : nulle entre deux cellules où Green-Gauss se trompe de moins
de 1 % sur un champ linéaire, entière au-delà de 3 %. Dans un maillage régulier autour d'une
paroi courbe, r vient de la courbure des lignes et diminue comme h² ; dans une couche limite,
la moyenne de deux voisins à la même distance de la paroi est déjà la bonne valeur, et G·r la
fausse. NACA 0012 à 10°, Re = 6e6, maillages en C de 128, 192 et 256 mailles, C_d (les deux
méthodes tendent vers 0.0122) : Green-Gauss 0.01325, 0.01230, 0.01222 ; corrigé partout 0.01125,
0.01106, 0.01142 ; correction locale 0.01237, 0.01229 (192).

Frontières à gradient normal imposé (pression aux parois, vitesse en sortie ou en symétrie) :
la condition φ_b = α φ_P + β donne la valeur au pied de la perpendiculaire abaissée de P sur
la face, à |t| du centre de la face. `at_centers` la ramène au centre de la face (+ G·t).
Valeur imposée variable le long de la frontière : le même pied fausse ∂φ/∂n, rétabli par
fvm.tangent_dn. Ces deux compléments servent aussi quand Green-Gauss est exact à l'intérieur mais
que les lignes du maillage arrivent en biais sur la frontière (parallélogrammes, maillage courbé) ;
sans eux (avant C50), Poiseuille dans un canal en mailles à 45° : ordre 0.9 en vitesse, 0.6 en
pression, au lieu de 2.0 et 1.9 (erreurs 18 et 24 fois plus grandes avec 64 mailles de haut).
"""
from __future__ import annotations

import numpy as np
from scipy import sparse as sp

LINEAR_ERROR = 1e-3              # erreur moyenne visée sur un champ linéaire
MAX_PASSES = 20
# erreur de Green-Gauss sur un champ linéaire, dans une cellule : pas de correction en deçà de la
# 1re valeur, entière au-delà de la 2e (local_weight). gradient = "auto" : maillage laissé à
# Green-Gauss seul si aucune cellule n'atteint la 2e (rectangles, O-grid d'un cercle)
ERROR_RANGE = (0.01, 0.03)


def skew_vectors(mesh):
    """r : du point de la droite des centres pris par l'interpolation au centre de la face."""
    m, ni = mesh, mesh.n_internal
    w, C = m.weights[:, None], m.cell_centers
    return m.face_centers[:ni] - (w * C[m.owner[:ni]] + (1.0 - w) * (C[m.neighbour] - m.shift))


def limited_skew_vectors(mesh):
    """r ramené à la demi-largeur de la face dans sa direction : au-delà, le point pris par
    l'interpolation est hors de la face, et G·r extrapole sur plus d'une maille (couches très
    étirées d'un maillage en O au bord de fuite : jusqu'à 15 épaisseurs de maille, le calcul
    divergeait)."""
    m, ni = mesh, mesh.n_internal
    r = skew_vectors(m)
    d = np.linalg.norm(r, axis=1)
    u = r / np.maximum(d, 1e-300)[:, None]
    n = m.face_nodes[:ni]
    x = np.einsum("fnk,fk->fn", m.points[n] - m.face_centers[:ni, None, :], u)
    half = np.max(np.where(n >= 0, np.abs(x), 0.0), axis=1)
    return r * np.minimum(1.0, half / np.maximum(d, 1e-300))[:, None]


def boundary_skew(mesh):
    """|t| / d par face frontière (t : du pied de la perpendiculaire au centre de la face, d :
    distance de la cellule). Lignes de maillage obliques à la frontière : t/d ne diminue pas quand
    on raffine, et (φ_b − φ_P)/d se trompe d'autant dès que φ varie le long de la frontière."""
    m = mesh
    t = m.d_Pb - m.d_perp_b[:, None] * m.nf[m.n_internal:]
    return np.linalg.norm(t, axis=1) / m.d_perp_b


def gauss_error(mesh, r=None):
    """Erreur relative de Green-Gauss sur un champ linéaire, par cellule : |Σ r ⊗ S| / V."""
    m, ni = mesh, mesh.n_internal
    r = skew_vectors(m) if r is None else r
    dim, P, N = m.Sf.shape[1], m.owner[:ni], m.neighbour
    e2 = np.zeros(m.n_cells)
    for a in range(dim):
        for b in range(dim):
            f = r[:, a] * m.Sf[:ni, b]
            e2 += (np.bincount(P, f, m.n_cells) - np.bincount(N, f, m.n_cells)) ** 2
    return np.sqrt(e2) / m.cell_volumes


def local_weight(mesh):
    """Poids de la correction par face interne, 0 à 1 : la plus fautive des deux cellules."""
    a, b = ERROR_RANGE
    e = np.clip((gauss_error(mesh) - a) / (b - a), 0.0, 1.0)
    return np.maximum(e[mesh.owner[:mesh.n_internal]], e[mesh.neighbour])


def has_opposite(mesh):
    """1 pour les faces dont chaque maille a une face en vis-à-vis (quadrilatères, hexaèdres, bases des
    prismes), 0 pour les autres (triangles, tétraèdres, pyramides). Sans vis-à-vis, l'erreur du gradient de
    maille, d'ordre 1, change de signe d'une maille à l'autre : la pente entre deux mailles est fausse
    d'une quantité qui ne diminue pas quand on raffine."""
    m, ni, nc = mesh, mesh.n_internal, mesh.n_cells
    P, N = m.owner, m.neighbour
    tri = np.sum(m.face_nodes >= 0, axis=1) == 3

    def count(faces):
        return (np.bincount(P, faces, nc) + np.bincount(N, faces[:ni], nc)).astype(int)
    n, t = count(np.ones(m.n_faces)), count(tri.astype(float))
    if m.Sf.shape[1] == 2:
        full, caps = n == 4, np.zeros(nc, dtype=bool)
    else:
        full, caps = (n == 6) & (t == 0), (n == 5) & (t == 2)
    ok = full[P] | (caps[P] & tri)
    ok[:ni] &= full[N] | (caps[N] & tri[:ni])
    return ok.astype(float)


class SkewCorrection:
    """Opérateurs de la correction, construits une fois (CPU) puis transférés sur le matériel
    de calcul. gauss(φ, φ_b) : gradient de Green-Gauss du solveur."""

    def __init__(self, mesh, backend, gauss):
        m = mesh
        self.be, self.gauss = backend, gauss
        self.dim = dim = m.Sf.shape[1]
        self.nc, self.ni = nc, ni = m.n_cells, m.n_internal
        f = backend.asarray
        P, N, Pb, w = m.owner[:ni], m.neighbour, m.owner[ni:], m.weights
        r = limited_skew_vectors(m) * local_weight(m)[:, None]
        # S, bloc diagonal à part : cellule c, composante k ← composante q du gradient
        D = np.zeros((nc, dim, dim))
        off = np.empty((2, ni, dim, dim))
        for k in range(dim):
            for q in range(dim):
                a = m.Sf[:ni, k] * r[:, q]
                D[:, k, q] = np.bincount(P, a * w, nc) - np.bincount(N, a * (1.0 - w), nc)
                off[0, :, k, q], off[1, :, k, q] = a * (1.0 - w), -a * w
        V = m.cell_volumes
        M = np.linalg.inv(np.eye(dim) - D / V[:, None, None])
        rows, cols = np.concatenate([P, N]), np.concatenate([N, P])
        blocks = np.einsum("nij,njk->nik", M[rows] / V[rows, None, None],
                           off.reshape(-1, dim, dim))
        o = np.lexsort((cols, rows))
        R = sp.bsr_matrix((blocks[o], cols[o], np.concatenate(
            [[0], np.cumsum(np.bincount(rows, minlength=nc))])), shape=(dim * nc, dim * nc))
        R = R.tocsr()
        R.sum_duplicates()
        R.eliminate_zeros()                     # cellules non corrigées (local_weight)

        def matrice(vals, i, j, shape):
            A = sp.csr_matrix((vals.ravel(), (i.ravel(), j.ravel())), shape=shape)
            return self._transfer(A)

        # gradients rangés à plat : composante k de la cellule c à l'indice dim·c + k
        k = np.arange(dim)
        cell, cP, cN, cb = (dim * x[:, None] + k for x in (np.arange(nc), P, N, Pb))
        self.R = self._transfer(R)
        self.M = matrice(M, np.broadcast_to(cell[:, :, None], M.shape),
                         np.broadcast_to(cell[:, None, :], M.shape), (dim * nc, dim * nc))
        n = m.nf[ni:]
        t = m.d_Pb - m.d_perp_b[:, None] * n         # pied de la perpendiculaire → centre
        self.tb, self.Pb = f(t), f(Pb)
        MB = np.einsum("bij,bj->bi", M[Pb], m.Sf[ni:]) / V[Pb][:, None]
        nb = len(Pb)
        self.MB = matrice(MB, cb, np.broadcast_to(np.arange(nb)[:, None], cb.shape),
                          (dim * nc, nb))
        faces = np.broadcast_to(np.arange(ni)[:, None], cP.shape)
        self.G2f = matrice(np.stack([w[:, None] * r, (1.0 - w)[:, None] * r]),
                           np.stack([faces, faces]), np.stack([cP, cN]), (ni, dim * nc))
        # nombre de passes : l'erreur E sur le champ linéaire de gradient e_k suit
        # E ← R E, sans passe E = e_k − M (e_k − S e_k) = R e_k
        E = [R @ (R @ np.tile(np.eye(dim)[k], nc)) for k in range(dim)]
        for self.passes in range(1, MAX_PASSES + 1):
            if max(np.linalg.norm(e.reshape(-1, dim), axis=1).mean() for e in E) < LINEAR_ERROR:
                break
            E = [R @ e for e in E]

    def _transfer(self, A):
        f = self.be.asarray
        return self.be.sparse.csr_matrix((f(A.data), f(A.indices.astype(np.int32)),
                                          f(A.indptr.astype(np.int32))), shape=A.shape)

    def correct(self, g):
        """Gradient corrigé à partir de celui de Green-Gauss, g : (cellules, dim)."""
        x = g0 = self.M @ g.ravel()
        for _ in range(self.passes):
            x = g0 + self.R @ x
        return x.reshape(self.nc, self.dim)

    def grad(self, phi, phi_b):
        return self.correct(self.gauss(phi, phi_b))

    def grad_from_steps(self, a, b, edge, fvm):
        """fvm.grad et fvm.grad_p d'un potentiel connu par ses écarts : de la maille P à la face interne (a), de la
        face à la maille N (b), de la maille au pied de la perpendiculaire à la frontière (edge)."""
        xp, S, Sb, V = self.be.xp, fvm.Si, fvm.Sb, fvm.V[:, None]

        def total(fP, fN, f_b):
            return xp.stack([fvm._sum(fvm.P, fP * S[:, k]) + fvm._sum(fvm.N, fN * S[:, k])
                             + fvm._sum_b(f_b * Sb[:, k]) for k in range(self.dim)], axis=1) / V
        x = g0 = self.M @ total(a, b, edge).ravel()              # frontière : comme at_centers
        h = xp.sum(x.reshape(self.nc, self.dim)[self.Pb] * self.tb, axis=1)
        for _ in range(self.passes):
            x = g0 + self.MB @ h + self.R @ x
            h = xp.sum(x.reshape(self.nc, self.dim)[self.Pb] * self.tb, axis=1)
        g = total(a, b, edge + h)
        G = self.correct(g)
        s = self.shift(G)
        return G, g + total(s, -s, 0.0 * h)

    def shift(self, g):
        """Correction g_f·r d'une valeur interpolée linéairement, du point de la droite des
        centres au centre de chaque face interne (g : gradient des cellules)."""
        return self.G2f @ g.ravel()

    def flux(self, U, U_b, S):
        """Même correction pour les débits U_f·S des faces internes."""
        return sum(self.shift(self.grad(U[:, c], U_b[:, c])) * S[:, c]
                   for c in range(self.dim))

    def at_centers(self, phi, phi_b, foot):
        """φ_b avec les valeurs des faces `foot` ramenées au centre de la face : φ_b + G·t."""
        xp = self.be.xp
        t = xp.where(foot[:, None], self.tb, 0.0)
        x = g0 = self.M @ self.gauss(phi, phi_b).ravel()
        h = xp.sum(x.reshape(self.nc, self.dim)[self.Pb] * t, axis=1)
        for _ in range(self.passes):
            x = g0 + self.MB @ h + self.R @ x
            h = xp.sum(x.reshape(self.nc, self.dim)[self.Pb] * t, axis=1)
        return phi_b + h
