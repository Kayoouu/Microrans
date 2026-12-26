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

    @property
    def speed(self) -> float:
        return float(np.linalg.norm(self.w))

    def text(self) -> str:
        o = f"{self.w[2]:.6g}" if self.dim == 2 else "[" + ", ".join(f"{k:.6g}" for k in self.w) + "]"
        return (f"Repère tournant : Ω = {o} rad/s ({self.speed * 30.0 / np.pi:.6g} tr/min), axe passant "
                f"par {[float(c) for c in self.center]} ; vitesses relatives, p : pression statique")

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
