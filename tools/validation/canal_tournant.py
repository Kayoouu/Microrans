"""Écoulements turbulents en rotation, 2D : docs/repere_tournant.md § 3.

    PYTHONPATH=. python tools/validation/canal_tournant.py [canal] [chaleur] [reperes] [rouleaux]

canal   : canal plan tournant autour de z, Re_b = U_b h/ν = 20 000 (h : demi-hauteur), Ro = 2Ωh/U_b ; vitesse de
          frottement de chaque paroi rapportée au canal fixe. Référence : simulation directe de Brethouwer
          (arXiv 1710.10931, tableau I).
chaleur : le même canal, parois à deux températures différentes, Pr = 0.71 (température passive). Référence : même
          article, figure 17a (valeurs tirées du tracé vectoriel) ; Nu = 2h q / (α ΔT) d'une paroi à l'autre, Nu* de
          chaque côté du point de cisaillement nul (équations 8 et 9 ; 1 en laminaire). ≈ 10 min.
reperes : couette circulaire turbulente calculée dans le repère fixe puis dans le repère du cylindre intérieur ;
          les couples doivent être égaux. ≈ 5 min.
rouleaux : le canal de `chaleur`, calculé dans son plan transversal (une maille dans le sens de l'écoulement) : les rouleaux
          longitudinaux que Coriolis crée près de la paroi instable apparaissent, un calcul à une dimension les exclut.
          ≈ 10 min."""
import sys
import time
import warnings

import numpy as np

from microrans.fv2d.solver import Settings, Solver2D
from microrans.mesh2d.blocks import block_mesh, channel_mesh
from microrans.mesh3d import extrude

DNS = {0.15: (1.107, 0.825), 0.45: (0.964, 0.594), 0.65: (0.851, 0.505), 0.9: (0.677, 0.365)}   # instable, stable
HEAT = {0.0: (28.21, 23.07, 23.07), 0.15: (28.60, 40.70, 11.82), 0.45: (15.63, 44.62, 4.42),
        0.65: (10.47, 41.19, 2.89), 0.9: (4.59, 31.54, 1.22)}                 # Nu, Nu* instable, Nu* stable


def channel(model, Ro, ny, before=None, correction=True, energy=None, y1=0.5):
    nu = 1.0 / 20000.0
    m = channel_mesh(2.0, 2.0, 2, ny, first_height=y1 * nu / 0.05)
    T = ({"T": 0.0}, {"T": 1.0}) if energy else ({}, {})
    V, h, it = m.cell_volumes / m.cell_volumes.sum(), [], 0
    s, f = (None, 0.0025) if before is None else before[:2]
    for _ in range(12):
        n = Solver2D(m, nu, {"bottom": {"type": "wall", **T[0]}, "top": {"type": "wall", **T[1]}}, model=model,
                     energy=energy, model_options={"rotation_correction": correction}, body_force=(f, 0.0), initial_U=(1.0, 0.0),
                     rotation={"omega": Ro / 2.0} if Ro else None, reference_velocity=1.0,
                     settings=Settings(tol=1e-6))
        if s is not None:
            n.U, n.p, n.nut = s.U.copy(), s.p.copy(), s.nut.copy()
            n.state = {k: v.copy() for k, v in s.state.items()}
            if energy:
                n.T = s.T.copy()
        ok, s = n.run_steady(), n
        U = float(V @ s.U[:, 0])
        it, h = it + s.iterations, [*h, (np.log(f), np.log(U))]
        if abs(U - 1.0) < 1e-3:
            break
        steep = len(h) > 1 and abs(h[-1][1] - h[-2][1]) > 1e-6
        f *= U ** -(np.clip((h[-1][0] - h[-2][0]) / (h[-1][1] - h[-2][1]), 0.5, 4.0) if steep else 1.75)
    F = s.forces()
    return s, f, [np.sqrt(abs(F[k]["viscous"][0]) / 2.0) for k in ("bottom", "top")], it, ok


def canal():
    print("Canal tournant, Re_b = 20 000 : u_τ / u_τ(Ro = 0), paroi instable et paroi stable")
    for model, correction in (("sst", True), ("sst", False), ("sa", True), ("sa", False)):
        for ny in (64, 128):
            before = ref = None
            for Ro in (0.0, 0.15, 0.45, *((0.9,) if ny == 64 and correction else ())):
                t0 = time.perf_counter()
                s, f, (lo, hi), it, ok = before = channel(model, Ro, ny, before, correction)
                ref = ref or lo
                dns = " ; DNS " + " / ".join("?" if v is None else str(v) for v in DNS[Ro]) if Ro in DNS else ""
                print(f"  {model}{'' if correction else ' sans correction'}, {ny} mailles, Ro {Ro} : "
                      f"{lo / ref:.3f} / {hi / ref:.3f}{dns} (Re_τ0 {ref * 20000:.0f}, somme des frottements / force "
                      f"{(lo ** 2 + hi ** 2) / (2 * f):.4f}, {it} it, {'convergé' if ok else 'NON convergé'}, "
                      f"{time.perf_counter() - t0:.0f} s)", flush=True)


def nusselt(s, lo, hi, al, flow=0):
    """Nu, Nu* instable, Nu* stable : équations 7 à 9 de l'article (h = 1, ΔT = 1)."""
    q = [abs(s.wall_heat_flux(k)[1]).mean() for k in ("bottom", "top")]
    y, V, y0 = s.mesh.cell_centers[:, 1] - 1.0, s.mesh.cell_volumes, -1.0 + 2.0 * lo ** 2 / (lo ** 2 + hi ** 2)
    out = [2.0 * np.mean(q) / al]
    for i, w, Tw, qw in ((y < y0, -1.0, 0.0, q[0]), (y > y0, 1.0, 1.0, q[1])):
        Tm = V[i] @ (s.U[i, flow] * s.T[i]) / (V[i] @ s.U[i, flow])
        out.append(0.625 * qw * abs(y0 - w) / (al * abs(Tw - Tm)))
    return out, abs(q[0] / q[1] - 1.0)


def chaleur():
    print("Canal tournant, parois à T = 0 (instable) et 1 (stable), Pr = 0.71 : Nu, Nu* instable, Nu* stable (écart à la DNS)")
    for model, correction, ny, y1 in (("sst", True, 64, 0.5), ("sst", True, 128, 0.25), ("sst", False, 64, 0.5),
                                      ("sa", True, 64, 0.5)):
        before = None
        for Ro in (0.0, 0.15, 0.45, 0.65) if correction else (0.0, 0.15, 0.45):
            t0 = time.perf_counter()
            s, f, (lo, hi), it, ok = before = channel(model, Ro, ny, before, correction, {"Pr": 0.71}, y1)
            nu, gap = nusselt(s, lo, hi, 1.0 / (20000.0 * 0.71))
            print(f"  {model}{'' if correction else ' sans correction'}, {ny} mailles, y+ {y1 / 2:.2g}, Ro {Ro} : "
                  + " / ".join(f"{a:.2f} ({100 * (a / b - 1):+.0f} %)" for a, b in zip(nu, HEAT[Ro]))
                  + f" ; u_τ {lo * 20000:.0f} / {hi * 20000:.0f}, flux des deux parois à {gap:.0e} près, {it} it, "
                  f"{'convergé' if ok else 'NON convergé'}, {time.perf_counter() - t0:.0f} s", flush=True)


def rolls(Ro, width, nz, ny=64, correction=True, max_iter=3000, amplitude=0.05):
    """Canal tournant, x en travers (périodique, `width`), y d'une paroi à l'autre, z le long de l'écoulement ; départ : solution à une
    dimension + un tourbillon d'amplitude 0.05 U_b. Paroi instable : y = 0. Renvoie (u_τ instable, stable, Nu, Nu*, Nu*, v') toutes
    les 50 itérations sur le dernier tiers : les rouleaux ne se fixent pas toujours."""
    nu, b = 1.0 / 20000.0, None
    for R in sorted({0.0, min(Ro, 0.15), Ro}):
        b = channel("sst", R, ny, b, correction, {"Pr": 0.71})
    s1, f, _, _, _ = b
    m = extrude(channel_mesh(width, 2.0, nz, ny, first_height=0.5 * nu / 0.05), 0.0, 0.1, 1, periodic=[("back", "front")])
    s = Solver2D(m, nu, {"bottom": {"type": "wall", "T": 0.0}, "top": {"type": "wall", "T": 1.0}}, model="sst",
                 energy={"Pr": 0.71}, model_options={"rotation_correction": correction}, body_force=(0.0, 0.0, f),
                 initial_U=(0.0, 0.0, 1.0), rotation={"omega": [-Ro / 2.0, 0.0, 0.0]}, reference_velocity=1.0,
                 settings=Settings(algorithm="SIMPLEC", tol=1e-9, max_iter=max_iter, relax_U=0.8))
    x, y, V = m.cell_centers[:, 0], m.cell_centers[:, 1], m.cell_volumes / m.cell_volumes.sum()
    y1 = s1.mesh.cell_centers[:, 1]
    o = np.argsort(y1)

    def start(v):
        return np.interp(y, y1[o], np.asarray(v)[o])
    k, a = 2.0 * np.pi / width, amplitude
    s.U[:, 2], s.T, s.nut = start(s1.U[:, 0]), start(s1.T), start(s1.nut)
    s.state = {n: start(v) for n, v in s1.state.items()}
    s.U[:, 0] = a * np.cos(k * x) * np.sin(np.pi * y)
    s.U[:, 1] = a * np.sin(k * x) * np.sin(np.pi * y / 2.0) ** 2
    out, last = [], [1.0]

    def follow(s, it):
        Ub = V @ s.U[:, 2]                                      # force ajustée pour garder le débit
        s.body_force = (0.0, 0.0, s.body_force[2] * (1.0 + 0.02 * (1.0 - Ub) - 0.2 * (Ub - last[0])))
        last[0] = Ub
        if it % 50 == 0 and it > 2 * max_iter // 3:
            F = s.forces()
            lo, hi = (np.sqrt(abs(F[w]["viscous"][2]) / (0.1 * width)) for w in ("bottom", "top"))
            out.append([lo, hi, *nusselt(s, lo, hi, nu / 0.71, 2)[0], np.sqrt(V @ (s.U[:, :2] ** 2).sum(axis=1))])
    s.run_steady(callback=follow)
    return np.array(out)


def rouleaux():
    print("Canal tournant avec rouleaux longitudinaux, SST : écarts à la DNS, minimum et maximum sur le dernier tiers des itérations")
    for Ro, width, nz, correction in ((0.15, 3.0 * np.pi, 144, True), (0.15, np.pi, 48, False), (0.45, 3.0 * np.pi / 8.0, 24, True),
                                      (0.65, 3.0 * np.pi / 8.0, 24, True)):
        t0, r = time.perf_counter(), rolls(Ro, width, nz, correction=correction)
        e = 100.0 * (r[:, :5] / np.array([DNS[Ro][0] / 20.0, DNS[Ro][1] / 20.0, *HEAT[Ro]]) - 1.0)
        print(f"  Ro {Ro}, largeur {width:.2f} h, {nz} x 64 mailles{'' if correction else ', sans correction'} : "
              + ", ".join(f"{n} {a:+.0f} à {b:+.0f} %" for n, a, b in zip(
                  ("u_τ instable", "u_τ stable", "Nu", "Nu* instable", "Nu* stable"), e.min(axis=0), e.max(axis=0)))
              + f" ; vitesse des rouleaux {r[:, 5].mean():.3f} U_b, {time.perf_counter() - t0:.0f} s", flush=True)


def ring(n, layers=28, r1=0.5, r2=1.0):
    """Couronne en 8 blocs, resserrée aux deux parois ; n mailles sur le tour."""
    c = np.array([[1.0, 0.0], [0.0, 1.0], [-1.0, 0.0], [0.0, -1.0]])
    rm, blocks, edges = 0.5 * (r1 + r2), [], []
    for k in range(4):
        j, a = (k + 1) % 4, (k + 0.5) * np.pi / 2
        blocks += [{"vertices": [k, 4 + k, 4 + j, j], "cells": [layers, n // 4], "grading": [90.0, 1.0]},
                   {"vertices": [4 + k, 8 + k, 8 + j, 4 + j], "cells": [layers, n // 4], "grading": [1 / 90.0, 1.0]}]
        edges += [{"type": "arc", "vertices": [q + k, q + j], "point": [r * np.cos(a), r * np.sin(a)]}
                  for q, r in ((0, r1), (4, rm), (8, r2))]
    side = [[k, (k + 1) % 4] for k in range(4)]
    return block_mesh(np.vstack([r1 * c, rm * c, r2 * c]).tolist(), blocks, edges, {
        "int": {"type": "wall", "faces": side},
        "ext": {"type": "wall", "faces": [[8 + i, 8 + j] for i, j in side]}})


def reperes():
    print("Couette circulaire turbulente (cylindre intérieur Ω = 1, r = 0.5 et 1, ν = 1e-5), SST : couple intérieur")
    for correction in (False, True):
        for n in (32, 64, 128):
            out = []
            for rotating in (False, True):
                m = ring(n)
                b, k = (({"int": {"type": "wall"}, "ext": {"type": "wall", "frame": "absolute"}},
                         {"rotation": {"omega": 1.0}}) if rotating else
                        ({"int": {"type": "wall", "U": ["-y", "x"]}, "ext": {"type": "wall"}}, {}))
                s = Solver2D(m, 1e-5, b, model="sst", model_options={"rotation_correction": correction},
                             reference_velocity=0.5, settings=Settings(tol=1e-7, max_iter=4000), **k)
                if rotating:                                # fluide immobile dans le repère fixe
                    s.U = -s.rot.frame_velocity(m.cell_centers)
                    s.F_i, s.F_b = s.face_flux(s.U), np.sum(s.boundary_U(s.U) * s.fvm.Sb, axis=1)
                ok = s.run_steady()
                out.append((abs(s.moment("int", [0.0, 0.0])), ok))
            (a, oka), (c, okc) = out
            print(f"  {'avec' if correction else 'sans'} correction, {n} mailles sur le tour : fixe {a:.4e}, "
                  f"tournant {c:.4e}, écart {100 * (c / a - 1):+.1f} %{'' if oka and okc else ' NON convergé'}",
                  flush=True)


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    for name in sys.argv[1:] or ("canal", "chaleur", "reperes", "rouleaux"):
        {"canal": canal, "chaleur": chaleur, "reperes": reperes, "rouleaux": rouleaux}[name]()
