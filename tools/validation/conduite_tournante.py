"""Conduite circulaire tournant autour d'un axe perpendiculaire, écoulement établi : docs/repere_tournant.md § 3.

    PYTHONPATH=. python tools/validation/conduite_tournante.py [spectral] [laminaire] [turbulent] [secteurs]

Référence laminaire : code spectral ci-dessous (Tchebychev en r, Fourier en θ, Newton), indépendant de
microrans. Référence turbulente : loi expérimentale d'Ito et Nanbu (1971), citée de mémoire (l'article n'a pas pu
être lu ; la définition de K_t a été recoupée dans des extraits d'articles récents, pas les coefficients).
Sans argument : spectral et laminaire (≈ 1 min). turbulent : ≈ 5 min ; secteurs : maillage plus fin, ≈ 15 min."""
import sys
import time
import warnings

import numpy as np

from microrans.fv2d.solver import Settings, Solver2D
from microrans.mesh2d.disk import disk_mesh
from microrans.mesh3d import extrude


# ---------------------------------------------------------------- référence spectrale (laminaire)
def _cheb(n):
    x = np.cos(np.pi * np.arange(n + 1) / n)
    c = np.r_[2.0, np.ones(n - 1), 2.0] * (-1.0) ** np.arange(n + 1)
    d = np.subtract.outer(x, x) + np.eye(n + 1)
    D = np.outer(c, 1.0 / c) / d
    return D - np.diag(D.sum(axis=1)), x


class Spectral:
    """Rayon 1, axe z, rotation Ω autour de y : u·∇w = G + ν∇²w + 2Ω u ; u·∇ω = ν∇²ω + 2Ω ∂w/∂y ;
    ∇²ψ = −ω ; u = ∂ψ/∂y, v = −∂ψ/∂x. Rayon : moitié d'une grille sur [−1, 1] (pas de point au centre)."""

    def __init__(self, n=31, m=32):                         # n impair, m pair
        from scipy.linalg import toeplitz
        D, x = _cheb(n)
        k = self.k = (n + 1) // 2
        r, h, j = x[:k], 2.0 * np.pi / m, np.arange(1, m)
        c = np.r_[0.0, 0.5 * (-1.0) ** j / np.tan(j * h / 2)]
        Dt = toeplitz(c, -c)
        Dtt = toeplitz(np.r_[-np.pi ** 2 / (3 * h ** 2) - 1 / 6, -0.5 * (-1.0) ** j / np.sin(h * j / 2) ** 2])
        eye, half = np.eye(m), np.roll(np.eye(m), m // 2, axis=0)

        def radial(A):                                      # f(−r, θ) = f(r, θ + π)
            return np.kron(A[:k, :k], eye) + np.kron(A[:k, n:k - 1:-1], half)
        R = np.diag(1.0 / r)
        self.Dr, Dth = radial(D), np.kron(R, Dt)
        self.lap = radial(D @ D) + np.kron(R, eye) @ self.Dr + np.kron(R @ R, Dtt)
        t = np.arange(m) * h
        rr, tt = (a.ravel() for a in np.meshgrid(r, t, indexing="ij"))
        self.x, self.y, self.m = rr * np.cos(tt), rr * np.sin(tt), m
        co, si = np.cos(tt)[:, None], np.sin(tt)[:, None]
        self.Dx, self.Dy = co * self.Dr - si * Dth, si * self.Dr + co * Dth
        g, wg = np.polynomial.legendre.leggauss(2 * k)      # ∫ f r dr dθ
        g, wg = 0.5 * (g + 1.0), 0.5 * wg
        B = np.r_[0.5, np.ones(n - 1), 0.5] * (-1.0) ** np.arange(n + 1) / (g[:, None] - x)
        q = (wg * g) @ (B / B.sum(axis=1)[:, None])
        self.q = np.repeat(q[:k] + q[n:k - 1:-1], m) * h

    def newton(self, nu, omega, G, z=None):
        n, wall = self.k * self.m, np.arange(self.m)
        if z is None:
            z = np.r_[np.zeros(2 * n), G / (4 * nu) * (1 - self.x ** 2 - self.y ** 2)]
        L, Dx, Dy, eye, zero = self.lap, self.Dx, self.Dy, np.eye(n), np.zeros((n, n))
        for _ in range(40):
            p, o, w = z[:n], z[n:2 * n], z[2 * n:]
            u, v, ox, oy, wx, wy = Dy @ p, -(Dx @ p), Dx @ o, Dy @ o, Dx @ w, Dy @ w
            F = np.r_[L @ p + o, nu * (L @ o) + 2 * omega * wy - u * ox - v * oy,
                      nu * (L @ w) + G + 2 * omega * u - u * wx - v * wy]
            C = nu * L - u[:, None] * Dx - v[:, None] * Dy
            J = np.block([[L, eye, zero], [oy[:, None] * Dx - ox[:, None] * Dy, C, 2 * omega * Dy],
                          [2 * omega * Dy + wy[:, None] * Dx - wx[:, None] * Dy, zero, C]])
            for b in (0, 2):                                # ψ = 0 et w = 0 à la paroi
                J[b * n + wall] = 0.0
                J[b * n + wall, b * n + wall] = 1.0
                F[b * n + wall] = z[b * n + wall]
            J[n + wall], F[n + wall] = 0.0, self.Dr[wall] @ p      # ∂ψ/∂r = 0
            J[n + wall, :n] = self.Dr[wall]
            dz = np.linalg.solve(J, -F)
            z = z + dz
            if np.abs(dz).max() < 1e-10 * np.abs(z).max():
                self.w, self.u, self.v = z[2 * n:], Dy @ z[:n], -(Dx @ z[:n])
                self.tau = -(self.Dr @ self.w)[wall] * nu
                return z
        raise RuntimeError("Newton n'a pas convergé")

    def at_flow_rate(self, kl, re):
        """Vitesse débitante 1 : (ν, Ω, G, λ/λ0, frottement min et max / moyen, vitesse secondaire rms)."""
        nu = 2.0 / re
        omega, G, z = kl / re * nu / 4.0, 8.0 * nu, None
        for f in (0.1, 0.3, 0.6, 1.0):
            z = self.newton(nu, omega * f, G, z)
        for _ in range(8):
            G /= self.q @ self.w / np.pi
            z = self.newton(nu, omega, G, z)
        tau = self.tau / (0.5 * G)
        return nu, omega, G, G / (8 * nu), tau.min(), tau.max(), np.sqrt(
            self.q @ (self.u ** 2 + self.v ** 2) / np.pi)


def ito_nanbu(kl=None, kt=None):
    if kl is not None:
        return 0.0883 * kl ** 0.25 * (1.0 + 11.2 * kl ** -0.325)
    return 1.0 if kt < 1.0 else 0.942 + 0.058 * kt ** 0.282 if kt <= 500.0 else 0.942 * kt ** 0.05


LAMINAR = ((1e3, 100.0), (1e4, 300.0), (1e5, 1000.0))


def spectral():
    P = Spectral(15, 16)
    P.newton(1.0, 0.0, 8.0)
    print(f"Référence spectrale. Poiseuille : écart {np.abs(P.w - 2 * (1 - P.x ** 2 - P.y ** 2)).max():.0e}", end="")
    P, nu, om = Spectral(23, 24), 2.0, 0.01                # rotation faible : solution à l'ordre 1 en Ω
    P.newton(nu, om, 8.0 * nu)
    r2 = P.x ** 2 + P.y ** 2
    u = -om / (24.0 * nu) * ((1 - r2) ** 2 - 4 * P.y ** 2 * (1 - r2))
    print(f" ; rotation faible, vitesse secondaire : écart {np.abs(P.u - u).max() / np.abs(u).max():.1e}")
    for kl, re in LAMINAR:
        a, b = Spectral(31, 32).at_flow_rate(kl, re), Spectral(41, 48).at_flow_rate(kl, re)
        print(f"  K_l {kl:.0e} Re {re:.0f} : λ/λ0 {a[3]:.5f} ({b[3]:.5f} grille plus fine) ; Ito-Nanbu "
              f"{ito_nanbu(kl):.3f} ; frottement local {a[4]:.3f} à {a[5]:.3f} fois la moyenne")


def laminaire():
    print("microrans 3D, une couche de mailles périodique, même gradient de pression : écarts avec le spectral")
    for kl, re in (LAMINAR[0], LAMINAR[2]):
        nu, om, G, _, _, _, rms = Spectral().at_flow_rate(kl, re)
        for n in (8, 12, 16):
            m = extrude(disk_mesh(1.0, n, n, first_height=0.16 / n), 0.0, 0.2, 1, periodic=[("back", "front")])
            s, t0 = Solver2D(m, nu, {"wall": {"type": "wall"}}, rotation={"omega": [0.0, om, 0.0]},
                             body_force=(0.0, 0.0, G), initial_U=(0.0, 0.0, 1.0), reference_velocity=1.0,
                             settings=Settings(tol=1e-7)), time.perf_counter()
            ok, V = s.run_steady(), m.cell_volumes / m.cell_volumes.sum()
            sec = np.sqrt(V @ (s.U[:, 0] ** 2 + s.U[:, 1] ** 2))
            print(f"  K_l {kl:.0e} Re {re:.0f}, {m.n_cells} mailles : débit {100 * (V @ s.U[:, 2] - 1):+.2f} %, "
                  f"vitesse secondaire (rms) {100 * (sec / rms - 1):+.2f} % ({s.iterations} it, "
                  f"{'convergé' if ok else 'NON convergé'}, {time.perf_counter() - t0:.0f} s)", flush=True)


# ---------------------------------------------------------------- turbulent
def turbulent_case(model, re, N, n_side, n_radial, before=None, correction=True, energy=None, R=0.0):
    """d = U = 1, N = 2Ωd/U ; force motrice ajustée au débit. Renvoie (solveur, λ, itérations, convergé).
    energy : avec la température (paroi à T = 0), à la distance R de l'axe."""
    nu, lam = 1.0 / re, 0.3164 * re ** -0.25
    f = lam / 2.0 if before is None else before[1] / 2.0
    m = extrude(disk_mesh(0.5, n_side, n_radial, first_height=1.4 * nu / np.sqrt(lam / 8.0)), 0.0, 0.1, 1,
                periodic=[("back", "front")])
    s, V, it, h = None if before is None else before[0], m.cell_volumes / m.cell_volumes.sum(), 0, []
    for _ in range(12):
        c = [0.0, 0.0, 0.05 - 0.5 * float(m.shift[np.abs(m.shift[:, 2]) > 0][0, 2]) - R]
        n = Solver2D(m, nu, {"wall": {"type": "wall", **({"T": 0.0} if energy else {})}}, model=model,
                     reference_velocity=1.0, energy=energy,
                     model_options={"rotation_correction": correction}, body_force=(0.0, 0.0, f),
                     rotation={"omega": [0.0, N / 2.0, 0.0], "center": c} if N else None, initial_U=(0.0, 0.0, 1.0))
        if s is not None:
            n.U, n.p, n.nut = s.U.copy(), s.p.copy(), s.nut.copy()
            n.state = {k: v.copy() for k, v in s.state.items()}
            if energy:
                n.T = s.T.copy()
        ok, s = n.run_steady(), n
        U = float(V @ s.U[:, 2])
        it, h = it + s.iterations, [*h, (np.log(f), np.log(U))]
        if abs(U - 1.0) < 2e-3:
            break
        steep = len(h) > 1 and abs(h[-1][1] - h[-2][1]) > 1e-4
        f *= U ** -(np.clip((h[-1][0] - h[-2][0]) / (h[-1][1] - h[-2][1]), 1.0, 3.0) if steep else 1.8)
    return s, 2.0 * f / U ** 1.8, it, ok and abs(U - 1.0) < 1e-2          # débit imposé pas atteint : à rejeter


def turbulent(n_side=8, n_radial=24):
    re = 20000.0
    print(f"Turbulent, Re = {re:.0f}, y+ ≈ 0.7 : λ/λ0 contre la loi d'Ito et Nanbu")
    for model, correction in (("sst", True), ("sst", False), ("sa", True)):
        before = lam0 = None
        for N in (0.0, 0.1, 0.25, 0.5):
            t0 = time.perf_counter()
            s, lam, it, ok = before = turbulent_case(model, re, N, n_side, n_radial, before, correction)
            lam0 = lam0 or lam
            print(f"  {model}{'' if correction else ' sans correction'}, 2Ωd/U = {N} (K_t {re * N * N / 4:.0f}) : "
                  f"λ {lam:.5f} (Blasius {0.3164 * re ** -0.25:.5f}), λ/λ0 {lam / lam0:.3f} (loi "
                  f"{ito_nanbu(kt=re * N * N / 4):.3f}) ; {s.mesh.n_cells} mailles, {it} it, "
                  f"{'convergé' if ok else 'NON convergé'}, {time.perf_counter() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    for name in sys.argv[1:] or ("spectral", "laminaire"):
        {"spectral": spectral, "laminaire": laminaire, "turbulent": turbulent,
         "secteurs": lambda: turbulent(12, 36)}[name]()
