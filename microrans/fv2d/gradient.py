"""Gradient aux moindres carrés, pour les maillages où celui de Green-Gauss est faux.

Green-Gauss (fvm.grad) prend la valeur d'une face à l'intersection de la droite des centres
P-N avec le plan de la face. Si ce point n'est pas le centre de la face (« asymétrie » du
maillage), l'erreur sur le gradient ne diminue pas quand on raffine : mesuré sur un cube,
41 à 45 % en tétraèdres (Gmsh, 679 à 33 291 cellules) et 62 % en pyramides, champ linéaire
compris. Ici : exact pour un champ linéaire sur tout maillage, erreur 5.5 % → 3.0 % → 1.5 %
sur les mêmes tétraèdres (ordre 1).

    G_P = M_P⁻¹ Σ_j w_j d_j (φ_j − φ_P),   M_P = Σ_j w_j d_j ⊗ d_j,   w_j = 1/|d_j|²

d_j : du centre de P au centre d'une voisine, ou au centre de la face frontière.

Voisines : par les faces, plus les voisines de celles-ci (second rang) pour les tétraèdres et
les cellules mal conditionnées. Avec les seules 4 voisines d'un tétraèdre, le schéma est
instable : vitesse bloquée ou divergence dans les tétraèdres de bord aplatis (canal à
Re = 1000, 1 189 cellules), convergence avec le second rang.

Frontières à gradient normal imposé (pression aux parois, vitesse en sortie ou en symétrie) :
la condition φ_b = α φ_P + β donne la valeur au pied de la perpendiculaire abaissée de P sur
la face, à |t| du centre de la face. `at_centers` la ramène au centre de la face (+ G·t) ;
sans cela le gradient des cellules de paroi reste faux à l'ordre 0.
"""
from __future__ import annotations

import numpy as np
from scipy import sparse as sp


CHUNK = 100_000                  # cellules par paquet (_operators)


class SkewGradient:
    """Opérateurs creux : grad(φ, φ_b) = G φ + G_b φ_b, et valeurs aux centres des faces
    frontières. Construits une fois (CPU), puis transférés sur le matériel de calcul."""

    def __init__(self, mesh, backend):
        m = mesh
        self.be = backend
        self.dim = m.Sf.shape[1]
        self.nc, self.ni, self.nb = m.n_cells, m.n_internal, m.n_faces - m.n_internal
        self.m = m
        tet = m.cell_nv == 4 if self.dim == 3 else np.zeros(self.nc, dtype=bool)
        self.wide = tet | self._ill_conditioned(3.0)
        G, Gb = self._operators(np.zeros(self.nb, dtype=bool))
        self.G, self.Gb = self._send(G), self._send(Gb)
        n = m.nf[self.ni:]
        self.t = m.d_Pb - m.d_perp_b[:, None] * n   # pied de la perpendiculaire → centre
        self.tb = backend.asarray(self.t)           # le même, sur le matériel de calcul
        w, C = m.weights[:, None], m.cell_centers
        P, N = m.owner[:self.ni], m.neighbour
        r = m.face_centers[:self.ni] - (w * C[P] + (1.0 - w) * (C[N] - m.shift))
        self.r = backend.asarray(r)                 # point de la droite des centres → centre
        self.P, self.N = backend.asarray(P), backend.asarray(N)
        self.w = backend.asarray(m.weights)
        self.Si = backend.asarray(m.Sf[:self.ni])
        self._maps: dict = {}

    def _send(self, A):
        A = A.tocsr()
        A.sum_duplicates()
        f = self.be.asarray
        return self.be.sparse.csr_matrix((f(A.data), f(A.indices.astype(np.int32)),
                                          f(A.indptr.astype(np.int32))), shape=A.shape)

    def _operators(self, foot, cells=None):
        """(G, G_b) : lignes dim·P + k. foot : faces frontières dont la valeur est donnée au
        pied de la perpendiculaire ; cells : masque des cellules à calculer (défaut : toutes).
        Par paquets de cellules : pic mémoire 5.6 → 2.4 Go sur 10⁶ tétraèdres."""
        m, ni, nc, nb, dim = self.m, self.ni, self.nc, self.nb, self.dim
        P, N, Pb = m.owner[:ni], m.neighbour, m.owner[ni:]
        db = np.where(foot[:, None], m.d_perp_b[:, None] * m.nf[ni:], m.d_Pb)
        # liens cellule → voisine (ou face frontière : numéro nc + b), triés par cellule
        i = np.concatenate([P, N, Pb])
        j = np.concatenate([N, P, nc + np.arange(nb)])
        d = np.concatenate([m.d_PN, -m.d_PN, db])
        o = np.argsort(i, kind="stable")
        i, j, d = i[o], j[o], d[o]
        start = np.concatenate([[0], np.cumsum(np.bincount(i, minlength=nc))])
        out = []
        for a in range(0, nc, CHUNK):
            b = min(a + CHUNK, nc)
            s = np.arange(start[a], start[b])
            s = s if cells is None else s[cells[i[s]]]
            rows, cols, D = i[s], j[s], d[s]
            k = s[self.wide[rows] & (cols < nc)]
            if len(k):
                # second rang de voisines : d_PN + d_NM, juste aussi à travers une périodicité
                n = start[j[k] + 1] - start[j[k]]
                r = np.repeat(k, n)
                q = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n) \
                    + np.repeat(start[j[k]], n)
                dd = d[r] + d[q]
                new = np.sum(dd * dd, axis=1) > 1e-12 * np.sum(d[r] ** 2, axis=1)   # pas P
                rows = np.concatenate([rows, i[r][new]])
                cols = np.concatenate([cols, j[q][new]])
                D = np.concatenate([D, dd[new]])
            rows = rows - a
            w = 1.0 / np.sum(D * D, axis=1)
            M = np.zeros((b - a, dim, dim))
            for u in range(dim):
                for v in range(u, dim):
                    M[:, u, v] = M[:, v, u] = np.bincount(rows, w * D[:, u] * D[:, v], b - a)
            if cells is not None:
                M[~cells[a:b]] = np.eye(dim)
            A = np.einsum("nij,nj->ni", np.linalg.inv(M)[rows], w[:, None] * D).ravel()
            lig = (dim * rows[:, None] + np.arange(dim)).ravel()
            shape = (dim * (b - a), nc + nb)
            g = sp.csr_matrix((A, (lig, np.repeat(cols, dim))), shape)
            g = g - sp.csr_matrix((A, (lig, np.repeat(rows + a, dim))), shape)
            out.append((g[:, :nc], g[:, nc:]))
        return tuple(sp.vstack(x, format="csr") for x in zip(*out))

    def _ill_conditioned(self, limit):
        """Cellules dont les voisines par les faces déterminent mal le gradient."""
        m, ni, nc = self.m, self.ni, self.nc
        P, N, Pb = m.owner[:ni], m.neighbour, m.owner[ni:]
        M = np.zeros((nc, self.dim, self.dim))
        u = m.d_PN / np.linalg.norm(m.d_PN, axis=1)[:, None]
        ub = m.d_Pb / np.linalg.norm(m.d_Pb, axis=1)[:, None]
        for a in range(self.dim):
            for b in range(self.dim):
                M[:, a, b] = (np.bincount(P, u[:, a] * u[:, b], nc)
                              + np.bincount(N, u[:, a] * u[:, b], nc)
                              + np.bincount(Pb, ub[:, a] * ub[:, b], nc))
        e = np.linalg.eigvalsh(M)
        return e[:, -1] > limit * np.maximum(e[:, 0], 1e-300)

    def grad(self, phi, phi_b):
        return (self.G @ phi + self.Gb @ phi_b).reshape(self.nc, self.dim)

    def shift(self, g):
        """Correction g_f·r d'une valeur interpolée linéairement, du point de la droite des
        centres au centre de chaque face interne (g : gradient des cellules)."""
        xp, w = self.be.xp, self.w[:, None]
        return xp.sum((w * g[self.P] + (1.0 - w) * g[self.N]) * self.r, axis=1)

    def flux(self, U, U_b):
        """Même correction pour les débits U_f·S_f des faces internes."""
        return sum(self.shift(self.grad(U[:, c], U_b[:, c])) * self.Si[:, c]
                   for c in range(self.dim))

    def at_centers(self, phi, phi_b, foot):
        """φ_b avec les valeurs des faces `foot` ramenées au centre de la face : φ_b + G·t."""
        key = np.asarray(self.be.to_host(foot)).astype(bool)
        name = key.tobytes()
        if name not in self._maps:
            if len(self._maps) > 16:                 # conditions qui changent (champ lointain)
                self._maps.clear()
            f = np.nonzero(key)[0]
            Pb = self.m.owner[self.ni:]
            cells = np.zeros(self.nc, dtype=bool)
            cells[Pb[f]] = True
            G, Gb = self._operators(key, cells)
            r = np.repeat(f, self.dim)
            c = (self.dim * Pb[f][:, None] + np.arange(self.dim)).ravel()
            T = sp.csr_matrix((self.t[f].ravel(), (r, c)), (self.nb, self.dim * self.nc))
            self._maps[name] = (self._send(T @ G), self._send(T @ Gb)) if len(f) else None
        A = self._maps[name]
        return phi_b if A is None else phi_b + A[0] @ phi + A[1] @ phi_b
