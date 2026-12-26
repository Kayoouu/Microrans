"""Trou rond radial avec sa chambre d'entrée ([mesh] type = "hole") : docs/repere_tournant.md § 3.15 et suivants.

    PYTHONPATH=. python tools/validation/trou_tournant.py [repos] [etabli] [turbulent] [exemple=1.5]

Références : le même trou en axisymétrique (sans rotation) ; loin de l'entrée, la conduite établie calculée par le
code spectral de conduite_tournante.py (frottement, et nombre de Nusselt à paroi isotherme).
turbulent : l'exemple trou_radial_tournant_3d sans rotation, contre l'axisymétrique. exemple=f : l'exemple tel quel,
mailles f fois plus fines (convergence en maillage ; aucune mesure à quoi comparer)."""
import copy
import sys
import time
import warnings
from pathlib import Path

import numpy as np
from conduite_tournante import Spectral

import microrans
from microrans.fv2d.case import build_solver
from microrans.fv2d.solver import Settings, Solver2D
from microrans.mesh2d.blocks import grading_for_first_cell
from microrans.mesh2d.builder import build_mesh
from microrans.mesh3d import hole_mesh
from microrans.tomlio import loads

NOTE = {True: "convergé", False: "NON convergé"}
EXAMPLE = Path(microrans.__file__).parent / "examples" / "trou_radial_tournant_3d.toml"


def area(mesh, name):
    p = next(p for p in mesh.patches if p.name == name)
    return mesh.magSf[p.start:p.start + p.size].sum()


def solve(mesh, re, N=0.0, R0=25.0, energy=None, axi=False, **kw):
    """d = U (vitesse débitante) = 1, ν = 1/Re, paroi du trou à T = 1, entrée à T = 0 ; N = 2Ωd/U, axe y à la distance
    R0 de l'entrée du trou."""
    e = np.eye(2)[0] if axi else np.eye(3)[2]
    U = 1.0 / 16.0 if axi else area(mesh, "outlet") / area(mesh, "inlet")
    b = {"inlet": {"type": "inlet", "U": list(U * e), "T": 0.0}, "outlet": {"type": "outlet", "p_mean": 0.0},
         "hole": {"type": "wall", "T": 1.0}, "plate": {"type": "wall"}, "chamber": {"type": "wall"}}
    if axi:
        b["axis"] = {"type": "axis"}
    k = {"max_iter": 4000, "algorithm": "coupled" if axi else "SIMPLEC", "tol": 1e-6, **kw}
    s = Solver2D(mesh, 1.0 / re, b, axisymmetric=axi, energy={"Pr": 0.7, **(energy or {})}, reference_velocity=1.0,
                 initial_U=tuple(U * e), body_force=tuple(0.0 * e), settings=Settings(**k),
                 rotation={"omega": [0.0, N / 2.0, 0.0], "center": [0.0, 0.0, -R0]} if N else None)
    t0 = time.perf_counter()
    s.ok = s.run_steady()
    s.t = time.perf_counter() - t0
    return s


def totals(s):
    """Perte de pression entrée − sortie, température de mélange en sortie, chaleur prise à la paroi du trou."""
    pb, Tb = s.static_p_b(), s.boundary_T(s.T)

    def mean(name, f):
        sl = s.patch_slices[name]
        return (s.F_b[sl] @ f[sl]) / s.F_b[sl].sum()
    sl = s.patch_slices["hole"]
    q = abs(s.wall_heat_flux("hole")[1] @ s.fvm.magSb[sl]) * (2.0 * np.pi if s.axisymmetric else 1.0)
    return mean("inlet", pb) - mean("outlet", pb), mean("outlet", Tb), q


def axi_mesh(n, L=10.0):
    def g(N, length):
        return grading_for_first_cell(N, 0.4 / n / length)
    a, r = 1.0 / g(2 * n, 2.0), 1.0 / g(n, 0.5)
    return build_mesh({"mesh": {
        "type": "blocks", "vertices": [[-2, 0], [0, 0], [L, 0], [L, 0.5], [0, 0.5], [-2, 0.5], [-2, 2], [0, 2]],
        "blocks": [{"vertices": [0, 1, 4, 5], "cells": [2 * n, n], "grading": [a, r]},
                   {"vertices": [1, 2, 3, 4], "cells": [4 * n, n], "grading": [g(4 * n, L), r]},
                   {"vertices": [5, 4, 7, 6], "cells": [2 * n, 3 * n // 2], "grading": [a, g(3 * n // 2, 1.5)]}],
        "patches": {k: {"type": t, "faces": f} for k, t, f in (
            ("inlet", "patch", [[5, 0], [6, 5]]), ("outlet", "patch", [[2, 3]]), ("hole", "wall", [[3, 4]]),
            ("plate", "wall", [[4, 7]]), ("chamber", "wall", [[7, 6]]), ("axis", "patch", [[0, 1], [1, 2]]))}}})


def repos():
    print("Sans rotation, Re = 200, Pr = 0.7, trou de 10 d : 3D contre axisymétrique (Δp, T de mélange en sortie, chaleur)")
    out = []
    for n in (16, 32, 64):
        s = solve(axi_mesh(n), 200.0, axi=True, tol=1e-7)
        out.append(totals(s))
        print(f"  axisymétrique {s.mesh.n_cells} : " + ", ".join(f"{v:.5f}" for v in out[-1]) + f" ({NOTE[s.ok]})")
    a, b = np.array(out[-2]), np.array(out[-1])
    ref = b + (b - a) / 3.0                                # ordre 2
    print("  extrapolé : " + ", ".join(f"{v:.5f}" for v in ref))
    for n in (8, 12, 16):
        s = solve(hole_mesh(n_side=n, n_radial=n, nz=4 * n, n_chamber=3 * n // 2, nz_chamber=2 * n,
                            first_height=0.25 / n), 200.0)
        print(f"  3D {s.mesh.n_cells} : écarts " + ", ".join(f"{100 * (v / r - 1):+.2f} %" for v, r in zip(
            totals(s), ref)) + f" ({NOTE[s.ok]}, {s.iterations} it, {s.t:.0f} s)", flush=True)


def isothermal_nusselt(P, nu, al):
    """Paroi isotherme, régime établi : θ = f(x, y) e^(−γz), u·∇f − γ w f = α(∇²f + γ²f) ; (Nu, γ). Rayon 1."""
    from scipy.linalg import eig
    n, wall = P.k * P.m, np.arange(P.m)
    A = -al * P.lap + P.u[:, None] * P.Dx + P.v[:, None] * P.Dy
    inner = np.setdiff1d(np.arange(n), wall)
    g = 0.0
    for _ in range(30):
        s, V = eig(A[np.ix_(inner, inner)], np.diag(P.w[inner] + al * g))
        k = np.argmin(np.where((np.abs(s.imag) < 1e-9) & (s.real > 0), s.real, np.inf))
        g, old = float(s[k].real), g
        if abs(g - old) < 1e-13:
            break
    f = np.zeros(n)
    f[inner] = V[:, k].real
    q = -(P.Dr @ f)[wall]
    a = q / (P.q @ (P.w * f) / (P.q @ P.w)) * 2.0           # Nu local, diamètre 2
    c = np.cos(2.0 * np.pi * np.arange(P.m) / P.m)          # x / r
    return a.mean(), g, a[np.argmax(c)], a[np.argmin(c)]


def section(s, z):
    """À la cote z : λ, Nu moyen, vitesse secondaire (rms), vitesse débitante."""
    m, sl = s.mesh, s.patch_slices["hole"]
    X, xb, A = m.cell_centers, m.face_centers[m.n_internal:][sl], s.fvm.magSb[sl]
    z0 = xb[np.argmin(np.abs(xb[:, 2] - z)), 2]
    c, f = (np.abs(X[:, 2] - z0) < 1e-6) & (np.hypot(X[:, 0], X[:, 1]) < 0.5), np.abs(xb[:, 2] - z0) < 1e-6
    V, w = m.cell_volumes[c], s.U[c, 2]
    Tb, al = (V * w) @ s.T[c] / (V @ w), s.nu / s.energy["Pr"]
    lam = 8.0 * abs(s.wall_traction(sl)[f, 2].sum()) / A[f].sum()
    nus = A[f] @ s.wall_heat_flux("hole")[1][f] / A[f].sum() / (al * (1.0 - Tb))
    return lam, abs(nus), np.sqrt(V @ (s.U[c, 0] ** 2 + s.U[c, 1] ** 2) / V.sum()), V @ w / V.sum()


def etabli():
    re, L = 100.0, 20.0
    print(f"Laminaire, Re = {re:.0f}, Pr = 0.7, trou de {L:.0f} d : à 15 d de l'entrée, contre la conduite établie (spectral) ; "
          "λ, Nu (paroi isotherme), vitesse secondaire")
    for N in (0.0, 0.5, 1.0):
        P = Spectral(31, 32)
        nu, _, _, r, _, _, rms = P.at_flow_rate(0.5 * N * re * re, re)
        Nu = isothermal_nusselt(P, nu, nu / 0.7)
        ref = np.array([64.0 * r / re, Nu[0], rms])
        print(f"  2Ωd/U = {N} : λ·Re {64 * r:.3f}, Nu {Nu[0]:.4f} (sans rotation, sans conduction axiale : 3.6568), "
              f"secondaire {rms:.5f}")
        for n in (8, 12):
            s = solve(hole_mesh(1.0, L, n_side=n, n_radial=n, nz=5 * n, n_chamber=3 * n // 2, nz_chamber=2 * n,
                                first_height=0.25 / n), re, N)
            v = section(s, 15.0)
            print(f"    {s.mesh.n_cells} mailles : " + ", ".join(
                f"{100 * (a / b - 1):+.2f} %" for a, b in zip(v, ref) if b > 1e-9)
                + f" ({NOTE[s.ok]}, {s.iterations} it, {s.t:.0f} s)", flush=True)


def progress(s, it):
    """Avancement sur stderr toutes les 50 itérations (un maillage fin prend plus d'une heure)."""
    if it % 50 == 0:
        print(f"    it {it} : " + "  ".join(f"{k} {v:.1e}" for k, v in s.residuals_now.items()), file=sys.stderr, flush=True)


def example(f=1.0, rotating=True, axi=None, **solver):
    """L'exemple fourni, mailles f fois plus fines ; rotating=False : ni rotation, ni flottabilité ; axi : le même trou
    en axisymétrique, axi mailles dans le rayon du trou."""
    c = loads(EXAMPLE.read_text(encoding="utf-8"))
    m, e = c["mesh"], c["energy"]
    c["solver"].update(solver)
    if not rotating:
        c.pop("rotation")
        e.pop("cp")
        e.update(beta=0.0, gravity=[0.0] * (2 if axi else 3))
    if axi:
        L, R, H, Rc = m["length"], m["diameter"] / 2, m["chamber_length"], m["chamber_diameter"] / 2
        h, n = m["first_height"] * 13.0 / axi, axi

        def g(cells, size):
            return grading_for_first_cell(cells, h / size)
        nz, nzc, nc = 3 * n, 3 * n // 2, n
        a, r = 1.0 / g(nzc, H), 1.0 / g(n, R)
        c["mesh"] = {
            "type": "blocks", "vertices": [[-H, 0], [0, 0], [L, 0], [L, R], [0, R], [-H, R], [-H, Rc], [0, Rc]],
            "blocks": [{"vertices": [0, 1, 4, 5], "cells": [nzc, n], "grading": [a, r]},
                       {"vertices": [1, 2, 3, 4], "cells": [nz, n], "grading": [g(nz, L), r]},
                       {"vertices": [5, 4, 7, 6], "cells": [nzc, nc], "grading": [a, g(nc, Rc - R)]}],
            "patches": {k: {"type": t, "faces": q} for k, t, q in (
                ("inlet", "patch", [[5, 0], [6, 5]]), ("outlet", "patch", [[2, 3]]), ("hole", "wall", [[3, 4]]),
                ("plate", "wall", [[4, 7]]), ("chamber", "patch", [[7, 6]]), ("axis", "patch", [[0, 1], [1, 2]]))}}
        c["boundary"]["axis"] = {"type": "axis"}
        c["boundary"]["inlet"]["U"] = c["initial"]["U"] = c["initial"]["U"][::-1][:2]
        c["physics"]["axisymmetric"] = True
        c["solver"]["algorithm"] = "SIMPLEC"
        c["output"] = {}
    else:
        for k in ("n_side", "n_radial", "nz", "n_chamber", "nz_chamber"):
            m[k] = 2 * round(m[k] * f / 2)
        for k in ("first_height", "first_dz"):
            m[k] /= f
    s, t0 = build_solver(copy.deepcopy(c), EXAMPLE.parent, verbose=False), time.perf_counter()
    ok = s.run_steady(callback=progress)
    ports, loss = s.port_report()
    sl = s.patch_slices["hole"]
    q, A = np.abs(s.wall_heat_flux("hole")[1]), s.fvm.magSb[sl]
    q0 = q @ A * (2.0 * np.pi if axi else 1.0)
    side = ""
    if rotating:
        x = s.mesh.face_centers[s.mesh.n_internal:][sl, 0] / 0.005
        side = " ; côté −x / côté +x : {:.3f} / {:.3f}".format(*(q[k] @ A[k] / A[k].sum() for k in (
            x < -np.sqrt(0.5), x > np.sqrt(0.5))))
    print(f"  {s.mesh.n_cells:7d} mailles : perte de charge {loss:.2f} m²/s², T sortie {ports['outlet']['T']:.3f} K, chaleur "
          f"{q0:.4e} K m³/s{side} ; y+ max {s.wall_shear('hole')[2].max():.1f} ({NOTE[bool(ok)]}, {s.iterations} it, "
          f"{time.perf_counter() - t0:.0f} s)", flush=True)
    return np.array([loss, ports["outlet"]["T"], q0])


def turbulent():
    print("Exemple sans rotation (SST, Re = 7 700), axisymétrique :")
    for n in (13, 26, 52, 104):
        example(rotating=False, axi=n)
    print("Le même en 3D :")
    for f in (1.0, 1.5):
        example(f, rotating=False)


def exemple(f):
    print(f"Exemple fourni, tournant, mailles {f} fois plus fines")
    example(float(f))


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    for name in sys.argv[1:] or ("repos", "etabli"):
        name, _, arg = name.partition("=")
        globals()[name](*filter(None, [arg]))
