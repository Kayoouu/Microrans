"""Flottabilité centrifuge ([rotation] + [energy] beta) : docs/repere_tournant.md § 3.9 à 3.13.

    PYTHONPATH=. python tools/validation/thermique_tournante.py [repos] [cavite] [seuil] [conduite] [compression]
                                                                     [turbulent]

Références calculées ici, indépendantes de microrans : stabilité linéaire d'un anneau chauffé (Tchebychev
en r, un mode en θ) ; conduite tournante chauffée, établie (Tchebychev × Fourier, Newton)."""
import sys
import time
import warnings

import numpy as np
from conduite_tournante import Spectral, _cheb, turbulent_case

from microrans.fv2d.solver import Settings, Solver2D
from microrans.mesh2d.builder import build_mesh
from microrans.mesh2d.disk import disk_mesh
from microrans.mesh3d import extrude

NOTE = {True: "convergé", False: "NON convergé"}


def ring(n_theta, n_r, triangles=False):
    """Anneau 1 < r < 2."""
    if triangles:
        return build_mesh({"mesh": {"type": "unstructured", "h_max": 1.0 / n_r, "h_surface": 1.0 / n_r},
                           "domain": {"type": "circle", "center": [0, 0], "radius": 2.0, "name": "ext"},
                           "bodies": [{"type": "circle", "center": [0, 0], "radius": 1.0, "name": "int"}]})
    return build_mesh({"mesh": {"type": "ogrid", "n_around": n_theta, "n_radial": n_r, "farfield_radius": 2.0,
                                "first_height": 1.0 / n_r},
                       "bodies": [{"type": "circle", "center": [0, 0], "radius": 1.0, "name": "int"}]})


# ------------------------------------------------------------------ 1. fluide stratifié au repos
def repos():
    print("Anneau 1 < r < 2, intérieur chaud (stable) : le fluide doit rester au repos dans le repère tournant.\n"
          "  vitesse maximale / vitesse de chute libre Ω √(βΔT r L)")
    for tag, mesh in [(f"{4 * n} × {n} quadrilatères", ring(4 * n, n)) for n in (8, 16)] + [
            (f"triangles, {n} sur la largeur", ring(0, n, True)) for n in (8, 16, 32)]:
        names = [p.name for p in mesh.patches]
        inner = min(names, key=lambda k: np.hypot(*mesh.face_centers[mesh.n_internal:][_slice(mesh, k)].T).mean())
        for w, beta in ((1.0, 0.1), (100.0, 1e-5)):
            s = Solver2D(mesh, 0.01, {k: {"type": "wall", "T": float(k == inner)} for k in names},
                         rotation={"omega": w}, energy={"Pr": 0.7, "beta": beta, "T_ref": 0.5}, reference_velocity=1.0,
                         settings=Settings(algorithm="coupled", max_iter=300, tol=1e-30))
            s.run_steady()                        # vitesse nulle : pas de résidu normalisé, 300 itérations
            print(f"  {tag}, Ω {w:g} : {np.abs(s.U).max() / (w * np.sqrt(beta * 1.5)):.1e}", flush=True)


def _slice(mesh, name):
    p = next(p for p in mesh.patches if p.name == name)
    return slice(p.start - mesh.n_internal, p.start - mesh.n_internal + p.size)


# ------------------------------------------------------------------ 2. cavité loin de l'axe = pesanteur
def cavite():
    print("Cavité chauffée latéralement (air), à la distance R de l'axe, Ω² R = g : Nu doit tendre vers celui de la "
          "pesanteur")
    for ra, n in ((1e4, 40), (1e5, 60)):
        g = [[[0.5, 0.5, 4.0], [0.5, 0.5, 0.25]]] * 2
        mesh = build_mesh({"mesh": {"type": "rectangle", "x0": 0.0, "x1": 1.0, "y0": 0.0, "y1": 1.0, "nx": n,
                                    "ny": n, "grading": g}})
        Pr, bdt = 0.71, 0.1
        nu, G = np.sqrt(Pr / ra), 1.0 / bdt               # vitesse de chute libre √(β ΔT G L) = 1
        out = []
        for R in (None, 10.0, 100.0, 1000.0):
            k = {"gravity": (0.0, -G)} if R is None else {}
            s = Solver2D(mesh, nu, {"left": {"type": "wall", "T": 1.0}, "right": {"type": "wall", "T": 0.0},
                                    "bottom": {"type": "wall"}, "top": {"type": "wall"}},
                         energy={"Pr": Pr, "beta": bdt, "T_ref": 0.5, **k}, reference_velocity=1.0,
                         rotation=None if R is None else {"omega": np.sqrt(G / R), "center": [0.5, 0.5 + R]},
                         settings=Settings(tol=1e-8, max_iter=4000))
            ok, sl = s.run_steady(), s.patch_slices["left"]
            d = s.fvm.dperp[sl]
            Nu = np.sum((1.0 - s.T[s.fvm.Pb[sl]]) / d * s.fvm.magSb[sl])
            out.append(Nu)
            print(f"  Ra {ra:.0e}, {n}², " + ("pesanteur" if R is None else f"R/L {R:g}") + f" : Nu {Nu:.4f}"
                  + ("" if R is None else f" ({100 * (Nu / out[0] - 1):+.3f} %)") + f" ({NOTE[ok]}, {s.iterations} it)",
                  flush=True)


# ------------------------------------------------------------------ 3. seuil de la convection centrifuge
def growth(ra, pr, m, n=40):
    """Taux de croissance du mode m (plus grande partie réelle), anneau 1 < r < 2 chauffé à l'extérieur, parois
    solides ; unités : L = 1, vitesse de chute libre √(βΔT Ω² r_m L), r_m = 1.5. 2D : Coriolis disparaît."""
    from scipy.linalg import eig
    D, x = _cheb(n)
    r, D = 1.5 + 0.5 * x, 2.0 * D
    nu, al = np.sqrt(pr / ra), 1.0 / np.sqrt(ra * pr)
    R, eye, z = np.diag(1.0 / r), np.eye(n + 1), np.zeros((n + 1, n + 1))
    L = D @ D + R @ D - m * m * R @ R
    dT = 1.0 / (r * np.log(2.0))
    # ζ = −∇²ψ, u_r = i m ψ / r ; σ∇²ψ = ν∇⁴ψ − i m θ / r_m ; σθ = α∇²θ − u_r T0'
    A = np.block([[nu * (L @ L), -1j * m / 1.5 * eye], [-1j * m * np.diag(dT / r), al * L]])
    B = np.block([[L, z], [z, eye]]).astype(complex)
    N = n + 1
    for row, op in ((0, eye[0]), (n, eye[n]), (1, D[0]), (n - 1, D[n])):       # ψ = ψ' = 0
        A[row], B[row] = np.r_[op, np.zeros(N)], 0.0
    for row in (0, n):
        A[N + row], B[N + row] = np.r_[np.zeros(N), eye[row]], 0.0
    s, V = eig(A, B)
    s = np.where(np.isfinite(s) & (np.abs(s) < 1e6), s, -1e9)
    k = int(np.argmax(s.real))
    return s[k].real, r, V[:N, k], V[N:, k]


def seuil():
    from scipy.interpolate import barycentric_interpolate
    from scipy.optimize import brentq
    pr = 0.71
    print("Anneau 1 < r < 2 chauffé à l'extérieur : stabilité linéaire (spectral), Pr = 0.71, "
          "Ra = βΔT Ω² r_m L³ / (ν α)")
    rac = {m: brentq(lambda q: growth(10 ** q, pr, m)[0], 2.8, 5.0) for m in range(2, 8)}
    m = min(rac, key=rac.get)
    print("  Ra critique : " + ", ".join(f"m = {k} : {10 ** v:.1f}" for k, v in rac.items())
          + f" ; grille plus fine, m = {m} : {10 ** brentq(lambda q: growth(10 ** q, pr, m, 60)[0], 2.8, 5.0):.1f}")
    Rac = 10 ** rac[m]
    for n in (16, 32, 64):
        res = []
        for ra in (0.8 * Rac, 1.5 * Rac):
            sig, r, psi, th = growth(ra, pr, m)
            mesh, w, bdt = ring(6 * n, n), 1.0, 0.01
            c = np.sqrt(bdt * w * w * 1.5)                             # vitesse de chute libre
            nu, t0 = np.sqrt(pr / ra) * c, time.perf_counter()
            names = [p.name for p in mesh.patches]
            outer = max(names, key=lambda k: np.hypot(*mesh.face_centers[mesh.n_internal:][_slice(mesh, k)].T).mean())
            s = Solver2D(mesh, nu, {k: {"type": "wall", "T": float(k == outer)} for k in names},
                         rotation={"omega": w}, energy={"Pr": pr, "beta": bdt, "T_ref": 0.5}, reference_velocity=c)
            X = mesh.cell_centers
            q, a = np.hypot(X[:, 0], X[:, 1]), np.arctan2(X[:, 1], X[:, 0])
            amp = 1e-3 / np.abs(psi).max()                 # 1e-4 : noyé dans la tolérance ; 1e-2 : saturé
            f = barycentric_interpolate(r, psi * amp, q) * np.exp(1j * m * a)
            ur = (1j * m * f / q).real * c
            ut = -(barycentric_interpolate(r, 2.0 * _cheb(len(r) - 1)[0] @ psi * amp, q) * np.exp(1j * m * a)).real * c
            s.U = np.stack([ur * np.cos(a) - ut * np.sin(a), ur * np.sin(a) + ut * np.cos(a)], axis=1)
            s.T = np.log(q) / np.log(2.0) + (barycentric_interpolate(r, th * amp, q) * np.exp(1j * m * a)).real
            s.F_i = s.face_flux(s.U)
            T, step, h = 16.0 / c, 0.05 / c, []
            for _ in range(8):
                s.run_transient(step, s.time + T / 8)
                h.append((s.time * c, 0.5 * np.log(np.sum(mesh.cell_volumes * np.sum(s.U ** 2, axis=1)))))
            t, e = np.array(h[3:]).T
            res.append((sig, np.polyfit(t, e, 1)[0], time.perf_counter() - t0))
        zero = 0.8 + 0.7 * (0.0 - res[0][1]) / (res[1][1] - res[0][1])
        ex = 0.8 + 0.7 * (0.0 - res[0][0]) / (res[1][0] - res[0][0])
        print(f"  {6 * n} × {n}, m = {m} : taux de croissance à 0.8 et 1.5 Ra_c : " + " ; ".join(
            f"{b:+.5f} (spectral {a:+.5f}, écart {100 * (b / a - 1):+.2f} %)" for a, b, _ in res)
            + f" ; Ra critique interpolé à {100 * (zero / ex - 1):+.2f} % ({sum(k[2] for k in res):.0f} s)", flush=True)


# ------------------------------------------------------------------ 4. conduite tournante chauffée
class Heated(Spectral):
    """Conduite radiale : axe z (vers l'extérieur), rotation autour de y à la distance R ; source de chaleur
    uniforme S, paroi à T = 0. Force −βT Ω² (x, 0, R)."""

    def solve(self, nu, omega, G, alpha, S, beta, R, z=None):
        n, wall, m = self.k * self.m, np.arange(self.m), self.m
        L, Dx, Dy, eye, o0 = self.lap, self.Dx, self.Dy, np.eye(self.k * m), np.zeros((n, n))
        q = 1.0 - self.x ** 2 - self.y ** 2
        z = np.r_[np.zeros(2 * n), G / (4 * nu) * q, S / (4 * alpha) * q] if z is None else z
        B, X = beta * omega ** 2, np.diag(self.x)
        for _ in range(60):
            p, o, w, t = z[:n], z[n:2 * n], z[2 * n:3 * n], z[3 * n:]
            u, v = Dy @ p, -(Dx @ p)

            def adv(f):
                return u * (Dx @ f) + v * (Dy @ f)

            def jac(f):                                    # ∂(u·∇f)/∂ψ
                return (Dx @ f)[:, None] * Dy - (Dy @ f)[:, None] * Dx
            F = np.r_[L @ p + o, nu * (L @ o) + 2 * omega * (Dy @ w) - adv(o) + B * self.x * (Dy @ t),
                      nu * (L @ w) + G + 2 * omega * u - adv(w) - B * R * t, alpha * (L @ t) + S - adv(t)]
            C = -u[:, None] * Dx - v[:, None] * Dy
            J = np.block([[L, eye, o0, o0], [-jac(o), nu * L + C, 2 * omega * Dy, B * X @ Dy],
                          [2 * omega * Dy - jac(w), o0, nu * L + C, -B * R * eye], [-jac(t), o0, o0, alpha * L + C]])
            for b in (0, 2, 3):
                J[b * n + wall] = 0.0
                J[b * n + wall, b * n + wall] = 1.0
                F[b * n + wall] = z[b * n + wall]
            J[n + wall], F[n + wall] = 0.0, self.Dr[wall] @ p
            J[n + wall, :n] = self.Dr[wall]
            dz = np.linalg.solve(J, -F)
            z = z + dz
            if np.abs(dz).max() < 1e-10 * np.abs(z).max():
                a = self.q / np.pi
                self.w, self.t = z[2 * n:3 * n], z[3 * n:]
                return z, dict(debit=a @ self.w, T=a @ self.t, melange=(a @ (self.w * self.t)) / (a @ self.w),
                               sec=np.sqrt(a @ ((Dy @ z[:n]) ** 2 + (Dx @ z[:n]) ** 2)),
                               flux=-alpha * (self.Dr @ self.t)[wall])
        raise RuntimeError("Newton n'a pas convergé")


def conduite():
    """Rayon 1, vitesse débitante ≈ 1, Re = U d / ν = 200, Pr = 0.7, 2Ωd/U = 1, βT Ω²R choisi."""
    nu, pr, om, R = 0.01, 0.7, 0.25, 50.0
    al, G = nu / pr, 8.0 * nu * 1.3
    print("Conduite radiale tournante, source de chaleur uniforme, paroi à T = 0 (Re ≈ 200, 2Ωd/U ≈ 0.5, R = 25 d) : "
          "débit, température de mélange, vitesse secondaire")
    for S, tag in ((0.0, "sans chaleur"), (-0.1, "paroi chaude"), (0.1, "paroi froide")):
        beta, P, Q, z = 0.02, Heated(23, 24), Heated(31, 32), None
        zq = None
        for f in (0.25, 0.5, 1.0):
            z, a = P.solve(nu, om * f, G, al, S, beta, R, z)
            zq, b = Q.solve(nu, om * f, G, al, S, beta, R, zq)
        print(f"  {tag} : spectral débit {b['debit']:.5f}, T {b['melange']:+.5f}, secondaire {b['sec']:.5f} "
              f"(grille grossière : {a['debit']:.5f}, {a['melange']:+.5f}, {a['sec']:.5f})")
        for n in (8, 12, 16):
            m = extrude(disk_mesh(1.0, n, n, first_height=0.32 / n), 0.0, 0.2, 1, periodic=[("back", "front")])
            t0 = time.perf_counter()
            # une seule maille en z : accélération moyenne entre elle et son image périodique, à R exactement
            c = [0.0, 0.0, 0.1 - 0.5 * float(m.shift[np.abs(m.shift[:, 2]) > 0][0, 2]) - R]
            s = Solver2D(m, nu, {"wall": {"type": "wall", "T": 0.0}}, body_force=(0.0, 0.0, G),
                         rotation={"omega": [0.0, om, 0.0], "center": c}, initial_U=(0.0, 0.0, 1.0),
                         reference_velocity=1.0, energy={"Pr": pr, "beta": beta, "source": S},
                         settings=Settings(tol=1e-7, max_iter=6000))
            ok, V = s.run_steady(), m.cell_volumes / m.cell_volumes.sum()
            d, sec = V @ s.U[:, 2], np.sqrt(V @ (s.U[:, 0] ** 2 + s.U[:, 1] ** 2))
            T = (V @ (s.U[:, 2] * s.T)) / d
            print(f"    {m.n_cells} mailles : débit {100 * (d / b['debit'] - 1):+.2f} %, "
                  + (f"T {100 * (T / b['melange'] - 1):+.2f} %, " if S else "")
                  + f"secondaire {100 * (sec / b['sec'] - 1):+.2f} % ({s.iterations} it, {NOTE[ok]}, "
                  f"{time.perf_counter() - t0:.0f} s)", flush=True)


# ------------------------------------------------------------------ 5. échauffement par compression
def compression():
    print("Canal radial adiabatique de r = 1 à 2, Ω = 10, c_p = 50 : ΔT exact Ω² (r2² − r1²) / 2 c_p = 3")
    for n in (10, 20, 40):
        mesh = build_mesh({"mesh": {"type": "rectangle", "x0": 1.0, "x1": 2.0, "y0": -0.1, "y1": 0.1, "nx": n, "ny": n}})
        s = Solver2D(mesh, 1e-3, {"left": {"type": "inlet", "U": [1.0, 0.0], "T": 5.0},
                                  "right": {"type": "outlet", "p_mean": 0.0}, "bottom": {"type": "wall"},
                                  "top": {"type": "wall"}}, rotation={"omega": 10.0},
                     energy={"Pr": 1000.0, "cp": 50.0}, reference_velocity=1.0, settings=Settings(tol=1e-8))
        ok, sl = s.run_steady(), s.patch_slices["right"]
        F, x, yb = s.F_b[sl], mesh.cell_centers[:, 0], mesh.face_centers[mesh.n_internal:][sl][:, 1]
        exact = 3.0 + (F @ yb ** 2 / F.sum() - 0.01 / 3.0)               # r² = x² + y²
        i = np.abs(mesh.cell_centers[:, 1]) < 0.02                       # au centre, loin de la sortie
        i &= x < 1.8
        print(f"  {n} × {n} : T(sortie, moyenne de mélange) − T(entrée) = {F @ s.boundary_T(s.T)[sl] / F.sum() - 5:.5f} "
              f"(exact {exact:.5f}) ; "
              f"écart max sur l'axe {np.abs(s.T - 5 - (x ** 2 - 1))[i].max():.1e} ({NOTE[ok]}, {s.iterations} it)")


# ------------------------------------------------------------------ 6. conduite turbulente
def turbulent(n_side=8, n_radial=24):
    """Re = 20 000, Pr = 0.71, SST, source de chaleur uniforme (paroi plus chaude), R = 49 d. Seule référence : Gnielinski,
    sans rotation. AUCUNE référence en rotation : ordre de grandeur, pas une validation."""
    re, pr = 20000.0, 0.71
    lam = (0.79 * np.log(re) - 1.64) ** -2
    gn = lam / 8 * (re - 1000) * pr / (1 + 12.7 * np.sqrt(lam / 8) * (pr ** (2 / 3) - 1))
    print(f"Conduite turbulente chauffée, Re {re:.0f}, Pr {pr} : Nu (Gnielinski, immobile : {gn:.1f}) ; pas de référence "
          "en rotation")
    before, first = None, None
    for N, bdt in ((0.0, 0.0), (0.24, 0.0), (0.48, 0.0), (0.24, 0.13), (0.48, 0.07), (0.48, 0.13)):
        t0, al = time.perf_counter(), 1.0 / (re * pr)
        s, _, it, ok = before = turbulent_case("sst", re, N, n_side, n_radial, before, energy={
            "Pr": pr, "beta": bdt, "T_ref": -1.0, "source": -4.0 * al * gn}, R=49.0)
        V, sl = s.fvm.V / s.fvm.V.sum(), s.patch_slices["wall"]
        Tb = V @ (s.U[:, 2] * s.T) / (V @ s.U[:, 2])
        q, A, xb = s.wall_heat_flux("wall")[1], s.fvm.magSb[sl], s.mesh.face_centers[s.mesh.n_internal:][sl][:, 0]
        nu = np.abs(q) / (al * abs(Tb))
        m, side = A @ nu / A.sum(), [A[k] @ nu[k] / A[k].sum() for k in (xb > 0.35, xb < -0.35)]
        tau = abs(float(np.sum(s.wall_traction(sl)[:, 2]))) / A.sum()      # frottement seul, sans la poussée
        first = first or (m, tau)
        print(f"  2Ωd/U {N}, βΔT {bdt * abs(Tb):.3f} (Bo {bdt * abs(Tb) * N * N / 4 * 49:.2f}) : Nu {m:.1f} (/Nu0 "
              f"{m / first[0]:.2f}), parois stable / instable : {side[0] / first[0]:.2f} / {side[1] / first[0]:.2f}, frottement "
              f"{tau / first[1]:.2f} ; {it} it, {NOTE[ok]}, {time.perf_counter() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    for name in sys.argv[1:] or ("repos", "cavite", "seuil", "conduite", "compression", "turbulent"):
        globals()[name]()
