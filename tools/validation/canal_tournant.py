"""Écoulements turbulents en rotation, 2D : docs/repere_tournant.md § 3.

    PYTHONPATH=. python tools/validation/canal_tournant.py [canal] [reperes]

canal   : canal plan tournant autour de z, Re_b = U_b h/ν = 20 000 (h : demi-hauteur), Ro = 2Ωh/U_b ; vitesse de
          frottement de chaque paroi rapportée au canal fixe. Référence : simulation directe de Brethouwer (2017),
          chiffres lus dans un extrait d'un article qui la cite (l'article lui-même n'a pas pu être lu).
reperes : couette circulaire turbulente calculée dans le repère fixe puis dans le repère du cylindre intérieur ;
          les couples doivent être égaux. ≈ 5 min."""
import sys
import time
import warnings

import numpy as np

from microrans.fv2d.solver import Settings, Solver2D
from microrans.mesh2d.blocks import block_mesh, channel_mesh

DNS = {0.15: (None, 0.825), 0.45: (0.988, 0.594)}          # paroi instable, paroi stable


def channel(model, Ro, ny, before=None, correction=True):
    nu = 1.0 / 20000.0
    m = channel_mesh(2.0, 2.0, 2, ny, first_height=0.5 * nu / 0.05)
    V, h, it = m.cell_volumes / m.cell_volumes.sum(), [], 0
    s, f = (None, 0.0025) if before is None else before[:2]
    for _ in range(12):
        n = Solver2D(m, nu, {"bottom": {"type": "wall"}, "top": {"type": "wall"}}, model=model,
                     model_options={"rotation_correction": correction}, body_force=(f, 0.0), initial_U=(1.0, 0.0),
                     rotation={"omega": Ro / 2.0} if Ro else None, reference_velocity=1.0,
                     settings=Settings(tol=1e-6))
        if s is not None:
            n.U, n.p, n.nut = s.U.copy(), s.p.copy(), s.nut.copy()
            n.state = {k: v.copy() for k, v in s.state.items()}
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
    for name in sys.argv[1:] or ("canal", "reperes"):
        {"canal": canal, "reperes": reperes}[name]()
