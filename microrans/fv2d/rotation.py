"""Repère tournant à vitesse constante Ω ([rotation]) : les vitesses du calcul sont relatives.

    ∂U/∂t + ∇·(UU) = −∇p + ∇·τ − 2 Ω×U − Ω×(Ω×r)          (r : position depuis `center`)

Force centrifuge : à masse volumique constante, −Ω×(Ω×r) = ∇(½|Ω×r|²). Le solveur calcule donc la
pression réduite p − ½|Ω×r|² : pas de grand gradient à équilibrer, pas d'erreur de maillage, même à
forte rotation. Partout ailleurs (conditions aux limites, efforts, sondes, fichiers), p est la pression
statique, centrifuge comprise.

Coriolis : −2 Ω×U couple les composantes de la vitesse. Terme implicite : les composantes sont résolues
ensemble (BiCGStab, préconditionné par l'inverse exact du bloc de chaque maille). Repris de l'itération
précédente, il amplifie les oscillations d'inertie (facteur √(1 + (2Ωτ)²) par itération, τ : pas de
pseudo-temps).

Flottabilité centrifuge ([energy] beta) : masse volumique 1 − β(T − T_ref) dans la force centrifuge
(et la pesanteur), soit −β(T − T_ref)∇φ, φ = ½|Ω×r|² + g·r. Comme dans l'approximation de Boussinesq
usuelle, β(T − T_ref) est négligé devant 1 dans l'inertie et dans Coriolis.

2D : Ω selon z (un nombre). 3D : vecteur quelconque. Pas en axisymétrique (rotation propre : swirl).
"""
from __future__ import annotations

import numpy as np

from ..linalg import pbicgstab


def _cross(w, U, xp):
    """w × U ; U : (n, 2), w selon z, ou (n, 3)."""
    if U.shape[1] == 2:
        return xp.stack([-w[2] * U[:, 1], w[2] * U[:, 0]], axis=1)
    return xp.stack([w[1] * U[:, 2] - w[2] * U[:, 1], w[2] * U[:, 0] - w[0] * U[:, 2],
                     w[0] * U[:, 1] - w[1] * U[:, 0]], axis=1)


def omega_vector(spec: dict, dim: int) -> np.ndarray:
    """Ω (rad/s), 3 composantes : `omega` (nombre en 2D, [Ωx, Ωy, Ωz] en 3D) ou `rpm` (tours par
    minute) avec `axis` (3D, défaut [0, 0, 1])."""
    if ("omega" in spec) == ("rpm" in spec):
        raise ValueError("[rotation] : donner omega (rad/s) ou rpm (tr/min), l'un des deux.")
    if "rpm" in spec:
        axis = np.asarray(spec.get("axis", (0.0, 0.0, 1.0)), dtype=float)
        if axis.shape != (3,) or not np.linalg.norm(axis) > 0.0:
            raise ValueError(f"[rotation] axis = {spec.get('axis')} : [ax, ay, az] non nul attendu.")
        w = float(spec["rpm"]) * 2.0 * np.pi / 60.0 * axis / np.linalg.norm(axis)
    else:
        o = spec["omega"]
        w = np.array([0.0, 0.0, float(o)]) if np.isscalar(o) else np.asarray(o, dtype=float)
        if w.shape != (3,) or (dim == 3 and np.isscalar(o)):
            raise ValueError(f"[rotation] omega = {o} : " + (
                "un nombre (rad/s, autour de z) attendu en 2D." if dim == 2
                else "[Ωx, Ωy, Ωz] (rad/s) attendu en 3D."))
    if dim == 2 and (w[0] != 0.0 or w[1] != 0.0):
        raise ValueError("[rotation] : en 2D, l'axe est z (il faut un maillage 3D pour un autre axe).")
    if not np.all(np.isfinite(w)):
        raise ValueError(f"[rotation] : vitesse de rotation non finie ({w}).")
    return w


def _center(spec: dict, dim: int) -> np.ndarray:
    c = np.asarray(spec.get("center", (0.0,) * dim), dtype=float)
    if c.shape != (dim,):
        raise ValueError(f"[rotation] center = {spec.get('center')} : {dim} coordonnées attendues.")
    return c


def check_gravity(energy: dict | None, spec: dict, dim: int) -> tuple:
    """Pesanteur en repère tournant : défaut 0 ; seule une pesanteur parallèle à l'axe y est constante."""
    e = energy or {}
    g = np.asarray(e.get("gravity", (0.0,) * dim), dtype=float)
    if g.shape != (dim,):
        raise ValueError(f"[energy] gravity = {e.get('gravity')} : {dim} composantes attendues.")
    w = omega_vector(spec, dim)
    if e.get("beta") and np.linalg.norm(np.cross(np.r_[g, 0.0][:3], w)) > 1e-9 * np.linalg.norm(
            g) * np.linalg.norm(w):
        raise ValueError(
            f"[energy] gravity = {[float(k) for k in g]} avec [rotation] : vue de la machine, une pesanteur non "
            "parallèle à l'axe tourne à la vitesse −Ω ; elle ne peut pas être constante. La retirer (défaut "
            "0 ; elle est négligeable si Ω² r est très supérieur à 9.81 m/s²).")
    return tuple(float(k) for k in g)


def relative_boundaries(spec: dict, boundaries: dict, dim: int) -> dict:
    """Conditions aux limites dans le repère tournant : les vitesses données dans le repère absolu
    (frame = "absolute") deviennent U − Ω×r, en formules de x, y, z."""
    w, x = [float(k) for k in omega_vector(spec, dim)], [
        f"({v} - ({float(c)!r}))" for v, c in zip("xyz", _center(spec, dim))]
    if dim == 2:
        frame = [f"({-w[2]!r})*{x[1]}", f"({w[2]!r})*{x[0]}"]
    else:
        frame = [f"(({w[a]!r})*{x[b]} - ({w[b]!r})*{x[a]})" for a, b in ((1, 2), (2, 0), (0, 1))]
    out = {}
    for name, bc in boundaries.items():
        if bc["type"] == "farfield":
            raise ValueError(f"[boundary.{name}] farfield : impossible dans un repère tournant (un "
                             "écoulement uniforme n'y est pas une solution).")
        ref = bc.get("frame", "relative")
        if ref not in ("relative", "absolute"):
            raise ValueError(f"[boundary.{name}] frame = {ref!r} : \"relative\" ou \"absolute\".")
        if ref == "absolute":
            if bc["type"] not in ("wall", "inlet") or "flow_rate" in bc:
                raise ValueError(f"[boundary.{name}] frame = \"absolute\" : seulement pour une vitesse "
                                 "U imposée (wall, inlet).")
            U = bc.get("U", (0.0,) * dim)
            if isinstance(U, str) or len(U) != dim:
                raise ValueError(f"[boundary.{name}] U = {U} : {dim} composantes attendues.")
            bc = {**{k: v for k, v in bc.items() if k != "frame"},
                  "U": [f"({u}) - {s}" for u, s in zip(U, frame)]}
        out[name] = bc
    return out


class RotatingFrame:
    def __init__(self, spec: dict, mesh, backend):
        self.dim = dim = int(getattr(mesh, "dim", 2))
        self.w = omega_vector(spec, dim)
        self.center = _center(spec, dim)
        self.xp, self._asarray = backend.xp, backend.asarray
        self._set(mesh)

    def _set(self, mesh):
        self.phi = self._asarray(self.potential(mesh.cell_centers))
        self.phi_b = self._asarray(self.potential(mesh.face_centers[mesh.n_internal:]))
        self._mesh = mesh

    def buoyancy_potential(self, gravity, foot):
        """φ = ½|Ω×r|² + g·r : (φ_N − φ_P aux faces internes, φ_b − φ_P aux frontières ; foot : b, pied de la
        perpendiculaire à la face, sinon son centre)."""
        m, ni, g = self._mesh, self._mesh.n_internal, np.asarray(gravity, dtype=float)

        def phi(X):
            return self.potential(X) + X @ g
        P, N, Pb, C = m.owner[:ni], m.neighbour[:ni], m.owner[ni:], m.cell_centers
        b = C[Pb] + m.d_perp_b[:, None] * m.nf[ni:] if foot else m.face_centers[ni:]
        c = phi(C)
        return tuple(self._asarray(q) for q in (
            phi(C[N] - m.shift) - c[P], phi(b) - c[Pb]))

    def compression(self, F_i, F_b, fvm):
        """∮ (φ_f − φ_P) U·n dS = ∫ U·∇φ dV, φ = ½|Ω×r|² : travail de la force centrifuge par unité de masse."""
        if getattr(self, "_steps", None) is None:
            m, ni = self._mesh, self._mesh.n_internal
            P, N, X, c = m.owner[:ni], m.neighbour[:ni], m.face_centers, self.potential(m.cell_centers)
            self._steps = tuple(self._asarray(q) for q in (
                self.potential(X[:ni]) - c[P], self.potential(X[:ni] + m.shift) - c[N],
                self.potential(X[ni:]) - c[m.owner[ni:]]))
        dP, dN, db = self._steps
        return fvm._sum(fvm.P, F_i * dP) - fvm._sum(fvm.N, F_i * dN) + fvm._sum_b(F_b * db)

    @property
    def speed(self) -> float:
        return float(np.linalg.norm(self.w))

    def text(self) -> str:
        o = f"{self.w[2]:.6g}" if self.dim == 2 else "[" + ", ".join(f"{k:.6g}" for k in self.w) + "]"
        return (f"Repère tournant : Ω = {o} rad/s ({self.speed * 30.0 / np.pi:.6g} tr/min), axe passant "
                f"par {[float(c) for c in self.center]} ; vitesses relatives, p : pression statique")

    def thermal_notes(self, energy, T=None) -> list[str]:
        """Ce que le calcul thermique néglige, chiffré ; T : champ calculé (après le calcul)."""
        c = self.potential(self._mesh.cell_centers)
        work, beta, cp = float(np.ptp(c)), float(energy.get("beta") or 0.0), energy.get("cp")
        out = []
        if T is not None:
            r = beta * float(np.max(np.abs(np.asarray(T) - float(energy.get("T_ref", 0.0)))))
            if r > 0.1:
                out.append(f"β|T − T_ref| atteint {r:.2g} : au-delà de 0.1 environ, l'approximation de Boussinesq "
                           "(masse volumique constante sauf dans la flottabilité) n'est plus précise.")
            return out
        if not cp and work / 1005.0 > 1.0:
            out.append("[energy] cp absent : l'échauffement du fluide comprimé par la force centrifuge, "
                       f"Δ(½Ω²r²) / cp, est négligé ; pour de l'air (cp = 1005 J/(kg K), unités SI) il atteint "
                       f"{work / 1005.0:.3g} K entre le plus petit et le plus grand rayon. Le prendre en compte : cp.")
        if cp and 3.5 * work * beta / float(cp) > 0.1:
            out.append("[rotation] : masse volumique supposée constante ; pour de l'air, la pression centrifuge la "
                       f"ferait varier de {350.0 * work * beta / float(cp):.0f} % environ entre le plus petit et le "
                       "plus grand rayon.")
        return out

    def potential(self, X):
        """½|Ω×r|² : pression statique − pression réduite (masse volumique 1)."""
        return 0.5 * np.sum(self.frame_velocity(X) ** 2, axis=1)

    def frame_velocity(self, X):
        """Ω×r : vitesse du repère, à ajouter à U pour la vitesse absolue."""
        return _cross(self.w, np.asarray(X, dtype=float) - self.center, np)

    def spin(self):
        """[Ω×] : gradient de la vitesse du repère, ∂(Ω×r)_i/∂x_j. gradU + spin() : gradient de la
        vitesse absolue."""
        x, y, z = self.w
        return self._asarray(np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])[:self.dim, :self.dim])

    def coriolis(self, U):
        """−2 Ω×U (accélération)."""
        return -2.0 * _cross(self.w, U, self.xp)

    # ------------------------------------------------------------------ quantité de mouvement
    def block_diagonal(self, diags, V):
        """Inverse du bloc (diag + 2V[Ω×]) de chaque maille : fonction r (n, dim) → solution."""
        xp = self.xp
        if self.dim == 2:
            (a, b), z = diags, 2.0 * self.w[2] * V
            det = a * b + z * z
            return lambda r: xp.stack([(b * r[:, 0] + z * r[:, 1]) / det,
                                       (a * r[:, 1] - z * r[:, 0]) / det], axis=1)
        a, b, c = diags
        x, y, z = (2.0 * k * V for k in self.w)
        det = a * b * c + a * x * x + b * y * y + c * z * z
        return lambda r: xp.stack([
            ((b * c + x * x) * r[:, 0] + (x * y + c * z) * r[:, 1] + (x * z - b * y) * r[:, 2]) / det,
            ((x * y - c * z) * r[:, 0] + (a * c + y * y) * r[:, 1] + (y * z + a * x) * r[:, 2]) / det,
            ((x * z + b * y) * r[:, 0] + (y * z - a * x) * r[:, 1] + (a * b + z * z) * r[:, 2]) / det],
            axis=1)

    def solve_momentum(self, eqs, rhs, U, fvm, theta=1.0, rtol=0.1, maxiter=500):
        """Composantes de U ensemble : (A_c U_c + θ 2V (Ω×U)_c = rhs_c). eqs : (diag, sup, inf, …)
        par composante ; les coefficients hors diagonale sont les mêmes pour toutes."""
        xp, V, n = self.xp, theta * fvm.V, U.shape
        diags = [e[0] for e in eqs]
        D = xp.stack(diags, axis=1)
        off = fvm.matrix(xp.zeros(fvm.nc), eqs[0][1], eqs[0][2])
        w = 2.0 * self.w

        class Operator:
            def __matmul__(_, x):
                X = x.reshape(n)
                return (D * X + off @ X + V[:, None] * _cross(w, X, xp)).ravel()
        inv = self.block_diagonal(diags, V)
        x, its, ok = pbicgstab(Operator(), rhs.ravel(), U.ravel(), lambda r: inv(
            r.reshape(n)).ravel(), rtol, maxiter)
        st = fvm.lin.stats.setdefault("U", [0, 0])
        st[0] += 1
        st[1] += its
        return x.reshape(n)
