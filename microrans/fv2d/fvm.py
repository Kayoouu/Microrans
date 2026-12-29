"""Opérateurs volumes finis colocalisés, 2D (polygones) et 3D (polyèdres : mesh3d), écrits
face par face : la dimension n'intervient que par le nombre de composantes des vecteurs.

Conventions (proches d'OpenFOAM) :
- équation d'une cellule P :  Σ_f F_f φ_f − Σ_f Γ_f (∇φ)_f·S_f = S_exp V − D_imp V φ_P (+ temps)
- matrice creuse = diagonale + coefficient « upper » (ligne owner, colonne neighbour)
  + coefficient « lower » (ligne neighbour, colonne owner) pour chaque face interne ;
- condition aux limites d'une face frontière : φ_b = α φ_P + β et
  ∂φ/∂n|_b = γ φ_P + δ (valueInternalCoeffs / valueBoundaryCoeffs / gradient… d'OpenFOAM).

Axisymétrique (x = axe, y = rayon r ≥ 0) : volumes et surfaces sont ceux d'un secteur d'un
radian, V = ∫ r dA = A·r_centre et S_f = S_f,plan·r_face (exact pour des arêtes droites) —
c'est la formulation « wedge » d'OpenFOAM avec un angle infinitésimal. Les faces sur l'axe
ont une surface nulle. Le gradient de Green-Gauss inclut la contribution des faces latérales
du secteur (−φ_P Σ S_f), sans laquelle le gradient d'un champ constant serait non nul.
"""
from __future__ import annotations

import numpy as np

from ..linalg import LinearSolver, array_module
from ..mesh2d.mesh import Mesh2D


def gradient_method(mesh, choice: str = "auto") -> str:
    """« gauss » (Green-Gauss) ou « corrected » (Green-Gauss corrigé de l'asymétrie du
    maillage : gradient.py). auto : corrigé dès que Green-Gauss se trompe de plus de 3 % sur
    un champ linéaire dans une cellule (triangles, hybride, tétraèdres, profils en O ou en C ;
    la correction reste locale : gradient.local_weight), ou dès que les lignes du maillage
    arrivent en biais sur une frontière (plus de 3 %, soit 1.7° : gradient.boundary_skew)."""
    if choice not in ("auto", "gauss", "corrected"):
        raise ValueError(f"[solver] gradient = {choice!r} inconnu : auto, gauss ou corrected.")
    if choice == "auto":
        from .gradient import ERROR_RANGE, boundary_skew, gauss_error
        worst = max(gauss_error(mesh).max(), boundary_skew(mesh).max(initial=0.0))
        return "corrected" if worst > ERROR_RANGE[1] else "gauss"
    return choice


class FVM:
    def __init__(self, mesh: Mesh2D, backend=None, axisymmetric: bool = False, numba=False,
                 threads=1, gradient: str = "auto"):
        from ..backend import get_backend
        m = mesh
        self.mesh = m
        self.dim = int(getattr(m, "dim", m.Sf.shape[1]))
        self.axisymmetric = bool(axisymmetric)
        if self.axisymmetric and self.dim != 2:
            raise ValueError("Axisymétrique : maillage 2D seulement (le maillage est en 3D).")
        self.backend = be = get_backend(backend)
        self.xp = be.xp
        self.nc, self.ni, self.nf = m.n_cells, m.n_internal, m.n_faces
        self.nb = self.nf - self.ni
        ni = self.ni
        P, N = m.owner[:ni], m.neighbour
        C = m.cell_centers
        rows = np.concatenate([np.arange(self.nc), P, N])
        cols = np.concatenate([np.arange(self.nc), N, P])
        # structure CSR figée : chaque matrice = une somme pondérée vectorisée (bincount)
        key = rows.astype(np.int64) * self.nc + cols
        uk, csr_pos = np.unique(key, return_inverse=True)
        self._csr_nnz = len(uk)
        indptr = np.concatenate([[0], np.cumsum(np.bincount(uk // self.nc, minlength=self.nc))])
        nonorth = np.linalg.norm(m.nonorth_vec, axis=1) / np.maximum(m.magSf[:ni], 1e-300)
        self.orthogonal = bool(np.all(nonorth < 1e-8))
        Sf, magSf, V = m.Sf, m.magSf, m.cell_volumes
        g, kvec = m.orth_coeff, m.nonorth_vec
        if self.axisymmetric:
            rc = m.cell_centers[:, 1]
            scale = max(float(np.ptp(m.points[:, 1])), 1e-300)
            if np.any(rc <= 0.0) or np.any(m.points[:, 1] < -1e-9 * scale):
                raise ValueError("Axisymétrique : le domaine doit être dans le demi-plan y ≥ 0 "
                                 "(x = axe de révolution, y = rayon). Couper le maillage à "
                                 "l'axe ([mesh] cut_axis = true) ou le décaler.")
            rf = np.maximum(m.face_centers[:, 1], 0.0)
            Sf, magSf, V = Sf * rf[:, None], magSf * rf, V * rc
            g, kvec = g * rf[:ni], kvec * rf[:ni, None]
        self.total_area = float(np.sum(magSf))
        # solveurs linéaires (hiérarchie AMG bâtie sur le graphe CPU, poids |S|²/(d·S))
        # LU creuse : remplissage bien plus fort en 3D (mesuré, laplacien, rtol 1e-6 : LU
        # 0.12 s contre AMG 0.004 s à 4 096 cellules, 7 s contre 0.04 s à 32 768)
        self.lin = LinearSolver(self.nc, P, N, g, direct_max=20000 if self.dim == 2 else 2000)
        # tableaux transférés sur le matériel de calcul (CPU : aucune copie)
        A = be.asarray
        self.P, self.N, self.Pb = A(P), A(N), A(m.owner[ni:])
        self.w, self.g, self.kvec = A(m.weights), A(g), A(kvec)
        self.Si, self.Sb = A(Sf[:ni]), A(Sf[ni:])
        self.magSb, self.nb_hat = A(magSf[ni:]), A(m.nf[ni:])
        self.V, self.dperp = A(V), A(m.d_perp_b)
        # gradient de Green-Gauss : surfaces et volumes du plan méridien, même en
        # axisymétrique. Avec les surfaces pondérées par r (jusqu'au 2026-12-22, moins le
        # terme φ_P/r des faces latérales), la 1re rangée près de l'axe donnait 2 fois la
        # dérivée radiale exacte de φ ∝ r² ; ordre 2 dans les deux cas, mais erreur 5 fois
        # plus petite ici sur la traînée de la sphère Re = 100 (4 096 cellules : 0.31 → 0.06 %)
        self.gSi, self.gSb, self.gV = self.Si, self.Sb, self.V
        if self.axisymmetric:
            self.radius = A(m.cell_centers[:, 1])
            self.gSi, self.gSb = A(m.Sf[:ni]), A(m.Sf[ni:])
            self.gV = A(m.cell_volumes)
        self.rP = A(m.face_centers[:ni] - C[P])
        self.rN = A(m.face_centers[:ni] - (C[N] - m.shift))
        self.rb = A(m.d_Pb)
        self.rows, self.cols = A(rows), A(cols)
        self._csr_pos = A(csr_pos.ravel())
        self._csr_indices = A((uk % self.nc).astype(np.int32))
        self._csr_indptr = A(indptr.astype(np.int32))
        # noyaux multi-cœurs (Numba, facultatif, CPU seulement) : structures « cellule →
        # faces » calculées une fois (voir kernels.py)
        from . import kernels
        self.fast = be.name == "cpu" and kernels.wanted(numba)
        if self.fast:
            self.threads = kernels.set_threads(threads)
            self._k = kernels
            nb = self.nb
            cells = np.concatenate([P, N, m.owner[ni:]])
            fac = np.concatenate([np.arange(ni), np.arange(ni), ni + np.arange(nb)])
            sgn = np.concatenate([np.ones(ni), -np.ones(ni), np.ones(nb)])
            ptr, order = kernels.segments(cells, self.nc)
            self._k_all = (ptr, fac[order].astype(np.int64), sgn[order])
            self._k_P = kernels.segments(P, self.nc)
            self._k_N = kernels.segments(N, self.nc)
            self._k_B = kernels.segments(m.owner[ni:], self.nc)
            self._k_M = kernels.segments(csr_pos.ravel(), self._csr_nnz)
            self.Si, self.Sb = np.ascontiguousarray(self.Si), np.ascontiguousarray(self.Sb)
            self.gSi, self.gSb = np.ascontiguousarray(self.gSi), np.ascontiguousarray(self.gSb)
            self.w = np.ascontiguousarray(self.w, dtype=float)

        self.gradient = gradient_method(m, gradient)
        self.skew = None
        if self.gradient == "corrected":
            from .gradient import SkewCorrection
            self.skew = SkewCorrection(m, be, self.gauss)

    def zeros(self, *shape):
        return self.xp.zeros(shape if len(shape) > 1 else shape[0])

    def ones(self, n):
        return self.xp.ones(n)

    # ------------------------------------------------------------- opérateurs explicites
    def interp(self, phi):
        """Interpolation linéaire aux faces internes (scalaire ou tableau (nc, k))."""
        if self.fast and phi.dtype == np.float64:
            if phi.ndim == 1:
                out = np.empty(self.ni)
                self._k.interp1(self.w, np.ascontiguousarray(phi), self.P, self.N, out)
                return out
            p2 = np.ascontiguousarray(phi.reshape(self.nc, -1))
            out = np.empty((self.ni, p2.shape[1]))
            self._k.interp2(self.w, p2, self.P, self.N, out)
            return out.reshape((self.ni,) + phi.shape[1:])
        w = self.w.reshape((-1,) + (1,) * (phi.ndim - 1))
        return w * phi[self.P] + (1.0 - w) * phi[self.N]

    def flux(self, phi, S=None):
        """Interpolation aux faces internes d'un champ de vecteurs (nc, k·dim), puis produit par
        le vecteur surface de chaque groupe de dim colonnes : (ni,) ou (ni, k)."""
        f, S, d = self.interp(phi), self.Si if S is None else S, self.dim
        out = [sum(f[:, k + j] * S[:, j] for j in range(1, d)) + f[:, k] * S[:, 0]
               for k in range(0, f.shape[1], d)]
        return out[0] if len(out) == 1 else out

    def sum_faces(self, fi, fb):
        """Σ des flux sortants par cellule (face interne : + owner, − neighbour)."""
        if self.fast:
            out = np.empty(self.nc)
            ptr, fac, sgn = self._k_all
            self._k.facesum(ptr, fac, sgn, np.ascontiguousarray(fi, dtype=float),
                            np.ascontiguousarray(fb, dtype=float), self.ni, out)
            return out
        bc = self.xp.bincount
        out = bc(self.P, weights=fi, minlength=self.nc) - bc(self.N, weights=fi,
                                                             minlength=self.nc)
        if self.nb:
            out = out + bc(self.Pb, weights=fb, minlength=self.nc)
        return out

    def grad(self, phi, phi_b):
        """Gradient de Green-Gauss, corrigé de l'asymétrie du maillage (gradient.py) si le
        maillage le demande. phi_b : valeurs aux centres des faces frontières."""
        return self.gauss(phi, phi_b) if self.skew is None else self.skew.grad(phi, phi_b)

    def gauss(self, phi, phi_b):
        """Gradient de Green-Gauss (interpolation linéaire, valeurs frontières imposées)."""
        if self.fast and phi.dtype == np.float64:
            g = np.empty((self.nc, self.dim))
            ptr, fac, sgn = self._k_all
            self._k.green_gauss(ptr, fac, sgn, self.w, self.P, self.N,
                                np.ascontiguousarray(phi), np.ascontiguousarray(phi_b, dtype=float),
                                self.gSi, self.gSb, self.gV, self.ni, g)
            return g
        pf = self.interp(phi)
        return self.xp.stack([self.sum_faces(pf * self.gSi[:, k], phi_b * self.gSb[:, k])
                              for k in range(self.dim)], axis=1) / self.gV[:, None]

    def grad_p(self, p, p_b, g=None):
        """Gradient de pression de l'équation de quantité de mouvement. Maillage asymétrique :
        Σ p_f S_f / V avec p_f ramenée au centre de la face, qui conserve exactement la
        quantité de mouvement. g : gradient de p déjà calculé (facultatif)."""
        g = self.grad(p, p_b) if g is None else g
        if self.skew is None:
            return g
        pf = self.interp(p) + self.skew.shift(g)
        return self.xp.stack([self.sum_faces(pf * self.gSi[:, k], p_b * self.gSb[:, k])
                              for k in range(self.dim)], axis=1) / self.gV[:, None]

    def face_values(self, phi, phi_b, foot):
        """Valeurs aux centres des faces frontières à partir de φ_b = α φ_P + β. foot : faces à
        gradient normal imposé, où φ_b vaut au pied de la perpendiculaire abaissée du centre de
        la cellule (sans objet avec Green-Gauss : φ_b inchangé)."""
        return phi_b if self.skew is None else self.skew.at_centers(phi, phi_b, foot)

    kappa = 1.0 / 3.0                     # schéma de convection « kappa »
    wall2 = None                          # parois où ∂φ/∂n est d'ordre 2 (masque) ou None

    def tangent_dn(self, bc, grad, phi=None, walls=True):
        """Complément de ∂φ/∂n aux faces à valeur imposée variable le long de la frontière :
        (φ_b − φ_P)/d suppose φ_b au pied de la perpendiculaire, elle est donnée au centre de
        la face, à t du pied → −G·t/d (laplacien en tétraèdres : ordre 1.6 → 2.0, erreur
        divisée par 5). Valeur uniforme sur la frontière (paroi fixe) : exactement 0, le
        frottement reste celui de l'équation. Nul avec Green-Gauss.
        Parois de `wall2` : dérivée d'ordre 2, 2(φ_b − φ_P)/d − ∇φ_P·n (parabole passant par φ_b
        et φ_P, de pente ∇φ_P·n en P) au lieu de (φ_b − φ_P)/d ; walls=False : sans elle."""
        xp = self.xp
        out = xp.zeros(self.nb)
        for s in self.varying_patches(bc):
            Gt = xp.sum(grad[self.Pb[s]] * self.skew.tb[s], axis=1)
            out[s] = xp.where(bc[0][s] == 0.0, bc[2][s] * Gt, 0.0)
        if walls and self.wall2 is not None and phi is not None:
            dn = bc[2] * phi[self.Pb] + bc[3] + out - xp.sum(grad[self.Pb] * self.nb_hat, axis=1)
            out = out + xp.where(self.wall2 & (bc[0] == 0.0), dn, 0.0)
        return out

    def varying_patches(self, bc) -> list:
        """Frontières (tranches de faces) où tangent_dn n'est pas nul : valeur imposée variable le
        long de la frontière, maillage corrigé."""
        xp, (alpha, beta, _, _) = self.xp, bc
        out = []
        for p in self.mesh.patches if self.skew is not None else ():
            s = slice(p.start - self.ni, p.start - self.ni + p.size)
            fixed, b = alpha[s] == 0.0, beta[s]
            if not p.size or not bool(xp.any(fixed)):
                continue
            lo, hi = xp.min(xp.where(fixed, b, xp.inf)), xp.max(xp.where(fixed, b, -xp.inf))
            if float(hi - lo) > 1e-12 * float(xp.maximum(abs(hi), abs(lo))):
                out.append(s)
        return out

    def limit_grad(self, phi, grad, phi_b):
        """Limiteur de Barth-Jespersen (« cellLimited Gauss linear 1 » d'OpenFOAM) : le
        gradient est réduit pour que les valeurs reconstruites aux faces restent entre le
        minimum et le maximum de la cellule et de ses voisines (valeurs frontières
        comprises). Uniquement des lectures indexées : même code sur tous les backends."""
        xp = self.xp
        if getattr(self, "_lim", None) is None:
            self._lim = self._limiter_stencil()
        idx, R = self._lim
        ext = xp.concatenate([phi, phi_b])[idx]                  # (nc, k), cellule incluse
        dmax = xp.max(ext, axis=1) - phi
        dmin = xp.min(ext, axis=1) - phi
        d = xp.sum(grad[:, None, :] * R, axis=2)                 # variation cellule → face
        pos, neg = d > 0.0, d < 0.0
        r = xp.where(pos, dmax[:, None] / xp.where(pos, d, 1.0),
                     xp.where(neg, dmin[:, None] / xp.where(neg, d, -1.0), 1.0))
        return grad * xp.minimum(xp.min(r, axis=1), 1.0)[:, None]

    def _neighbour_table(self):
        """Voisines de chaque maille (nc, k) : mailles, puis nc + numéro de face frontière ; les places libres
        (au moins une) portent la maille elle-même. (cs, pos, order) : où ranger une grandeur donnée dans
        l'ordre faces de P, faces de N, faces frontières."""
        m, ni, nc = self.mesh, self.ni, self.nc
        P, N, Pb = m.owner[:ni], m.neighbour, m.owner[ni:]
        cells = np.concatenate([P, N, Pb])
        order = np.argsort(cells, kind="stable")
        cs = cells[order]
        counts = np.bincount(cells, minlength=nc)
        pos = np.arange(len(cs)) - np.concatenate([[0], np.cumsum(counts)[:-1]])[cs]
        idx = np.tile(np.arange(nc)[:, None], (1, int(counts.max()) + 1))
        idx[cs, pos] = np.concatenate([N, P, nc + np.arange(self.nb)])[order]
        return idx, cs, pos, order

    def _limiter_stencil(self):
        m, ni = self.mesh, self.ni
        P, N, Pb = m.owner[:ni], m.neighbour, m.owner[ni:]
        C = m.cell_centers
        R = np.concatenate([m.face_centers[:ni] - C[P],
                            m.face_centers[:ni] - (C[N] - m.shift),
                            m.face_centers[ni:] - C[Pb]])
        idx, cs, pos, order = self._neighbour_table()
        Rk = np.zeros(idx.shape + (self.dim,))
        Rk[cs, pos] = R[order]
        A = self.backend.asarray
        return A(idx), A(Rk)

    def _slope_weights(self):
        """(voisines, 1/|d| et directions d/|d| au même rang, aire/|d| des faces internes, des faces frontières) ; en cache."""
        if getattr(self, "_down", None) is None:
            m, ni = self.mesh, self.ni
            dv = m.cell_centers[m.neighbour] - m.shift - m.cell_centers[m.owner[:ni]]
            d = np.linalg.norm(dv, axis=1)
            nb = m.Sf[ni:] / m.magSf[ni:, None]
            idx, cs, pos, order = self._neighbour_table()
            inv, to = np.zeros(idx.shape), np.zeros(idx.shape + (self.dim,))
            inv[cs, pos] = 1.0 / np.concatenate([d, d, m.d_perp_b])[order]
            to[cs, pos] = np.concatenate([dv / d[:, None], -dv / d[:, None], nb])[order]
            self._down = tuple(self.backend.asarray(a) for a in (
                idx, inv, to, m.magSf[:ni] / d, m.magSf[ni:] / m.d_perp_b))
        return self._down

    def slope_shares(self):
        """Direction d̂ et longueur du segment entre les centres, parts a_f = S_f·r_f/V de chaque face interne
        dans ses deux mailles, puis de chaque face frontière (FlowField2D.second_derivative_sq) ; en cache.
        Nulles sauf entre faces opposées (gradient.has_opposite)."""
        if getattr(self, "_shares", None) is None:
            from .gradient import has_opposite
            xp, d = self.xp, self.rP - self.rN
            size = xp.sqrt(xp.sum(d * d, axis=1))
            keep = self.backend.asarray(has_opposite(self.mesh))
            aP = xp.maximum(xp.sum(self.gSi * self.rP, axis=1), 0.0) / self.gV[self.P]
            aN = xp.maximum(-xp.sum(self.gSi * self.rN, axis=1), 0.0) / self.gV[self.N]
            ab = xp.maximum(xp.sum(self.gSb * self.rb, axis=1), 0.0) / self.gV[self.Pb]
            self._shares = (d / size[:, None], size, aP * keep[:self.ni], aN * keep[:self.ni],
                            ab * keep[self.ni:])
        return self._shares

    def descent(self, phi, phi_b, grad):
        """Plus forte pente descendante de chaque maille vers une voisine ou une face frontière : max (φ_P − φ_N)/|d|,
        0 à un minimum local. Divisée par α, cosinus de l'angle entre −`grad` et la voisine la mieux placée, si
        α < 0.5 (raccord jusqu'à 0.7 ; 3D : 0.4 et 0.57) : sur des triangles aplatis, dont aucune voisine n'est dans la direction du
        gradient, la pente était trop faible d'un facteur proche de l'allongement (C71). Rectangles (α ≥ 1/√2) et
        hexaèdres droits (≥ 1/√3) : inchangé."""
        xp = self.xp
        idx, inv, to = self._slope_weights()[:3]
        slope = xp.max((phi[:, None] - xp.concatenate([phi, phi_b])[idx]) * inv, axis=1)
        mag = xp.maximum(xp.sqrt(xp.sum(grad ** 2, axis=1)), 1e-300)
        cos = xp.max(-xp.sum(grad[:, None, :] * to, axis=2), axis=1) / mag
        a, b = (2.5, 0.75) if self.dim == 2 else (3.5, 1.0)
        return slope / xp.clip(xp.maximum(cos, a * cos - b), 1e-6, 1.0)

    def downhill(self, total, phi, phi_b):
        """Répartit un puits (`total`, intégré sur chaque maille) sur les faces par lesquelles φ descend :
        Σ c (φ_P − φ_N) = total, c ≥ 0. Renvoie ce qu'il ajoute à la matrice et au second membre
        (diag, up, lo, rhs) : le puits est implicite et φ ne peut pas passer sous ses voisines."""
        xp, P, N, Pb = self.xp, self.P, self.N, self.Pb
        ci, cb = self._slope_weights()[3:]
        jump, jump_b = phi[P] - phi[N], xp.maximum(phi[Pb] - phi_b, 0.0)
        up, lo, b = ci * xp.maximum(jump, 0.0), ci * xp.maximum(-jump, 0.0), cb * jump_b
        D = self._sum(P, up * jump) - self._sum(N, lo * jump) + self._sum(Pb, b * jump_b)
        q = xp.where(D > 0.0, total / xp.where(D > 0.0, D, 1.0), 0.0)
        up, lo, b = up * q[P], lo * q[N], b * q[Pb]
        return self._sum(P, up) + self._sum(N, lo) + self._sum(Pb, b), -up, -lo, self._sum(Pb, b * phi_b)

    def div(self, flux_i, flux_b):
        return self.sum_faces(flux_i, flux_b)

    # ------------------------------------------------------------- assemblage
    def _sum(self, idx, w):
        if self.fast:
            seg = (self._k_P if idx is self.P else self._k_N if idx is self.N
                   else self._k_B if idx is self.Pb else None)
            if seg is not None:
                out = np.empty(self.nc)
                self._k.segsum(seg[0], seg[1], np.ascontiguousarray(w, dtype=float), out)
                return out
        return self.xp.bincount(idx, weights=w, minlength=self.nc)

    def _sum_b(self, w):
        return self._sum(self.Pb, w) if self.nb else self.xp.zeros(self.nc)

    def nonorth_flux(self, gam_i, grad_phi, phi, limit: float | None = 1.0):
        """Partie non orthogonale du flux diffusif Γ (∇φ)_f·k, limitée comme `limited ψ` d'OpenFOAM."""
        xp = self.xp
        corr = gam_i * xp.sum(self.interp(grad_phi) * self.kvec, axis=1)
        if limit is not None and limit < 1.0:
            orth = gam_i * self.g * xp.abs(phi[self.N] - phi[self.P])
            cap = limit / (1.0 - limit) * orth
            corr = xp.clip(corr, -cap, cap)
        return corr

    def assemble(self, F_i, F_b, gam_i, gam_b, bc, grad_phi=None, scheme="upwind",
                 bounded=False, phi=None, nonorth_limit: float | None = 1.0, grad_conv=None,
                 tangent=False, monotone=False, walls=None):
        """Convection (flux F) + diffusion (Γ) d'un scalaire. Retourne (diag, upper, lower, rhs).

        grad_conv : gradient utilisé par la correction linearUpwind (par défaut grad_phi ;
        gradient limité pour linearUpwindLimited), grad_phi servant à la correction non
        orthogonale de la diffusion. tangent : corrections d'asymétrie aux faces frontières.
        monotone : φ reste positif. La correction non orthogonale va au second membre de la
        maille qui reçoit et, divisée par φ, à la diagonale de celle qui cède (matrice à
        coefficients positifs, second membre ≥ 0). Elle est bornée par
        Γg·(|φ_N − φ_P| + min(φ_P, φ_N)) : active près des parois, où φ change du simple au double
        d'une maille à l'autre, elle s'efface quand le maillage est raffiné (C56).
        walls : masque des parois où la correction tangent n'est pas appliquée (turbulence : la
        valeur de ω à la paroi, en 1/d², n'est pas une donnée physique)."""
        xp = self.xp
        P, N = self.P, self.N
        alpha, beta, gamma, delta = bc
        Fp = xp.maximum(F_i, 0.0)
        Fm = xp.minimum(F_i, 0.0)
        dcoef = gam_i * self.g
        monotone = monotone and grad_phi is not None and not self.orthogonal
        if monotone:
            cap = dcoef * (xp.abs(phi[N] - phi[P]) + xp.minimum(phi[P], phi[N]))
            nf = xp.clip(self.nonorth_flux(gam_i, grad_phi, phi, nonorth_limit), -cap, cap)
            gain, loss = xp.maximum(nf, 0.0), xp.maximum(-nf, 0.0)
        diag = (self._sum(P, Fp + dcoef) + self._sum(N, -Fm + dcoef)
                + self._sum_b(F_b * alpha - gam_b * self.magSb * gamma))
        upper = Fm - dcoef
        lower = -Fp - dcoef
        rhs = self._sum_b(-F_b * beta + gam_b * self.magSb * delta)
        per_phi = 1.0 / xp.maximum(phi, 1e-30) if monotone else None
        if monotone:
            diag = diag + (self._sum(P, loss) + self._sum(N, gain)) * per_phi
            rhs = rhs + self._sum(P, gain) + self._sum(N, loss)
        if bounded:
            diag = diag - self.sum_faces(F_i, F_b)
        if grad_phi is not None:
            if scheme in ("linearUpwind", "linearUpwindLimited", "kappa"):
                gc = grad_phi if grad_conv is None else grad_conv
                corr = xp.where(F_i >= 0.0, xp.sum(gc[P] * self.rP, axis=1),
                                xp.sum(gc[N] * self.rN, axis=1))
                if scheme == "kappa":            # (1 − κ)·décentré d'ordre 2 + κ·centré
                    mid = self.interp(phi) - xp.where(F_i >= 0.0, phi[P], phi[N])
                    if self.skew is not None:
                        mid = mid + self.skew.shift(grad_phi)
                    corr = (1.0 - self.kappa) * corr + self.kappa * mid
                fc = F_i * corr
                rhs = rhs - (self._sum(P, fc) - self._sum(N, fc))
            if not monotone and not self.orthogonal and bool(xp.any(gam_i)):
                lim = nonorth_limit if phi is not None else None
                nf = self.nonorth_flux(gam_i, grad_phi, phi, lim)
                rhs = rhs + self._sum(P, nf) - self._sum(N, nf)
            wall2 = self.wall2 if walls is None else None
            if tangent and (self.skew is not None or wall2 is not None):
                # faces frontières : diffusion (valeur imposée), convection (gradient imposé :
                # valeur au centre de la face, pas au pied de la perpendiculaire)
                fb = gam_b * self.magSb * self.tangent_dn(bc, grad_phi, phi, walls is None)
                if self.skew is not None:
                    Gt = xp.sum(grad_phi[self.Pb] * self.skew.tb, axis=1)
                    fb = fb - F_b * xp.where(alpha != 0.0, Gt, 0.0)
                if wall2 is not None and phi is not None:
                    # coefficient de φ_P complet en implicite (1/d + 0.75/d, le ∇φ_P·n de la formule
                    # contient −0.25 φ_P/d sur un rectangle), retranché au second membre : même
                    # solution convergée. Sans lui, 37 itérations du couplé au lieu de 21 (cavité) et
                    # Crank-Nicolson diverge (cylindre Re = 100, ν Δt/d² = 20)
                    m = xp.where(wall2 & (alpha == 0.0),
                                 -0.75 * gam_b * self.magSb * bc[2], 0.0)
                    diag = diag + self._sum_b(m)
                    fb = fb + m * phi[self.Pb]
                if walls is not None:
                    fb = xp.where(walls, 0.0, fb)
                if monotone:
                    diag = diag + self._sum_b(xp.maximum(-fb, 0.0)) * per_phi
                    fb = xp.maximum(fb, 0.0)
                rhs = rhs + self._sum_b(fb)
        return diag, upper, lower, rhs

    def root_diffusion(self, gam, phi, bc, grad_s=None, nonorth_limit: float | None = 1.0, walls=None):
        """∇·(Γ∇φ) − 2Γ|∇√φ|² écrit 2√φ ∇·(Γ∇√φ) (même chose, φ ≥ 0, Γ uniforme) : renvoie ce qu'il ajoute à
        la matrice et au second membre (diag, upper, lower, rhs), coefficients positifs et second membre ≥ 0.

        Près d'une paroi k ∝ y² : √k, linéaire, est suivi exactement par les différences centrées, alors
        que ∇·(ν∇k) et D = 2ν|∇√k|² calculés à part s'y trompent chacun d'une fraction fixe de leur valeur
        (origine de k décalée de 0.15 maille : erreur d'ordre 1, C69). Flux de la face, vu de P :
        Γ|S|/d · 2√φ_P (√φ_N − √φ_P) = Γ|S|/d · w_P (φ_N − φ_P), w_P = 2√φ_P / (√φ_P + √φ_N).

        grad_s : gradient de √φ (maillage non orthogonal) ; walls : parois sans correction d'asymétrie."""
        xp, P, N, Pb = self.xp, self.P, self.N, self.Pb
        s = xp.sqrt(xp.maximum(phi, 1e-300))
        c = gam * self.g
        wP = 2.0 * s[P] / (s[P] + s[N])
        up, lo = -c * wP, -c * (2.0 - wP)
        # frontières : √φ_b, valeur imposée (φ_b = β) ou gradient nul (rien ne passe)
        sb = xp.where(bc[0] == 0.0, xp.sqrt(xp.maximum(bc[1], 0.0)), s[Pb])
        cb = xp.where(bc[0] == 0.0, gam * self.magSb * 2.0 * s[Pb] / (s[Pb] + sb), 0.0)
        diag = self._sum(P, -up) + self._sum(N, -lo) + self._sum_b(-cb * bc[2])
        rhs = self._sum_b(cb * bc[3])
        if grad_s is None or self.orthogonal:
            return diag, up, lo, rhs
        # correction non orthogonale : bornée et répartie comme dans `assemble` (monotone)
        cap = c * (xp.abs(s[N] - s[P]) + xp.minimum(s[P], s[N]))
        nf = xp.clip(self.nonorth_flux(gam, grad_s, s, nonorth_limit), -cap, cap)
        gain, loss = 2.0 * xp.maximum(nf, 0.0), 2.0 * xp.maximum(-nf, 0.0)
        diag = diag + (self._sum(P, loss) + self._sum(N, gain)) / s
        rhs = rhs + (self._sum(P, gain) + self._sum(N, loss)) * s
        if self.skew is not None:
            fixed = xp.where(bc[0] == 0.0, 1.0, 0.0)
            fb = 2.0 * gam * self.magSb * self.tangent_dn(
                (bc[0], sb * fixed, bc[2], bc[3]), grad_s, walls=False)
            fb = fb if walls is None else xp.where(walls, 0.0, fb)
            diag = diag + self._sum_b(xp.maximum(-fb, 0.0)) / s
            rhs = rhs + self._sum_b(xp.maximum(fb, 0.0)) * s
        return diag, up, lo, rhs

    def matrix(self, diag, upper, lower):
        if self.fast:
            data = np.empty(self._csr_nnz)
            vals = np.concatenate([diag, upper, lower]).astype(float, copy=False)
            self._k.segsum(self._k_M[0], self._k_M[1], vals, data)
            return self.backend.sparse.csr_matrix((data, self._csr_indices, self._csr_indptr),
                                                  shape=(self.nc, self.nc))
        data = self.xp.bincount(self._csr_pos, weights=self.xp.concatenate([diag, upper, lower]),
                                minlength=self._csr_nnz)
        return self.backend.sparse.csr_matrix((data, self._csr_indices, self._csr_indptr),
                                              shape=(self.nc, self.nc))


# ----------------------------------------------------------------------- solveurs linéaires
def residual_parts(A, x, b, scale: float = 0.0):
    """(Σ|b − A x|, norme) : voir `normalized_residual`."""
    xp = array_module(x)
    Ax = A @ x
    Axbar = A @ (xp.ones_like(x) * x.mean())
    floor = 1e-8 * scale * float(xp.sum(xp.abs(A.diagonal())))
    norm = float(xp.sum(xp.abs(Ax - Axbar) + xp.abs(b - Axbar))) + floor + 1e-300
    return float(xp.sum(xp.abs(b - Ax))), norm


def normalized_residual(A, x, b, scale: float = 0.0) -> float:
    """Résidu normalisé à la manière d'OpenFOAM (indépendant de l'échelle de x).

    `scale` (ordre de grandeur attendu du champ) ajoute un plancher au dénominateur pour
    qu'un champ identiquement nul (ex. v = 0) ne donne pas « bruit / bruit ≈ 1 ».
    """
    r, norm = residual_parts(A, x, b, scale)
    return r / norm


def solve_linear(A, b, x0=None, method: str = "auto", rtol: float = 1e-6,
                 maxiter: int = 1000, symmetric: bool = False):
    """Résolution ponctuelle (sans hiérarchie AMG réutilisée) ; voir `linalg.LinearSolver`."""
    A = A.tocsr()
    off = A.tocoo()
    sel = off.row < off.col
    return LinearSolver(A.shape[0], off.row[sel], off.col[sel], np.abs(off.data[sel])).solve(
        A, b, x0, method, rtol, maxiter, symmetric)
