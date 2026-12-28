"""Nusselt turbulent établi contre des DNS, pour quatre modèles et trois Prandtl turbulents : docs/chaleur_turbulente.md.

    PYTHONPATH=. python tools/validation/chaleur_turbulente.py [tuyau canal carre] [mailles=96] [y1=0.1] [modeles=sst,kw,sa,ke]

tuyau, canal : Pirozzoli et Modesti (arXiv 2403.17689, tableaux 2 et 3, chaleur produite partout), Re_b = 44 000 et 40 000.
carre : conduite carrée sans écoulement secondaire, Pr = 1 (arXiv 2203.07878, tableau 1, cas B0 à D0) ; ces données n'ont pas
servi au choix de la formule.
Chaque température est un scalaire passif : un seul écoulement par modèle. mailles : par rayon ou demi-hauteur ; y1 : y⁺ du
centre de la première maille."""
import sys
import warnings

import numpy as np

from microrans.fv2d.solver import Settings, Solver2D
from microrans.mesh2d.blocks import channel_mesh, grading_for_first_cell, rectangle_mesh
from microrans.mesh3d import box_mesh

LAWS = (0.85, "kays-crawford", "kays")
L = 20.0
REF = {  # (géométrie, Re_b, Re_τ de la DNS) : {Pr: Nu}, Nu et Re_b avec le diamètre hydraulique, 2h pour le canal
    ("tuyau", 44000, 1138): {0.025: 12.6, 0.25: 53.8, 1.0: 119.9, 4.0: 233.3},
    ("canal", 40000, 1002): {0.025: 10.0, 0.25: 44.6, 1.0: 101.7, 4.0: 207.9},
    ("carre", 7000, 231): {1.0: 30.0}, ("carre", 12000, 367): {1.0: 44.5}, ("carre", 17800, 515): {1.0: 59.6}}


def flow(kind, model, ret, n, y1, prs, before=None):
    """Écoulement établi, u_τ = 1, h = R = 1 ; un scalaire de source 1 par couple (Pr, loi)."""
    sc = {f"T{i}_{j}": {"schmidt": Pr, "Sc_t": law, "source": 1.0} for i, Pr in enumerate(prs) for j, law in enumerate(LAWS)}
    h, wall, sym = 2 * y1 / ret, {"type": "wall", "scalars": dict.fromkeys(sc, 0.0)}, {"type": "symmetry"}
    g, kw, f = grading_for_first_cell(n, h), {}, 2.0
    ends = {"left": "in", "right": "out"}
    if kind == "canal":
        m, b, f = channel_mesh(0.2, 2.0, 2, 2 * n, first_height=h), {"bottom": wall, "top": wall}, 1.0
    elif kind == "tuyau":
        m = rectangle_mesh(0, 0.2, 0, 1, 2, n, grading=(1.0, 1.0 / g), names={**ends, "bottom": "axis", "top": "wall"},
                           periodic=[("in", "out")])
        b, kw = {"axis": {"type": "axis"}, "wall": wall}, {"axisymmetric": True}
    else:                       # quart de section ; long : la convection le long de l'axe ne freine plus la convergence
        m = box_mesh(0, L, 0, 1, 0, 1, 2, n, n, grading=(1.0, g, g), periodic=[("in", "out")],
                     names={**ends, "bottom": "w1", "top": "s1", "back": "w2", "front": "s2"},
                     types={"w1": "wall", "w2": "wall", "s1": "symmetry", "s2": "symmetry"})
        b = {"w1": wall, "w2": wall, "s1": sym, "s2": sym}
    e = [1.0, 0.0, 0.0][:m.dim]
    s = Solver2D(m, 1.0 / ret, b, model=model, body_force=[f * k for k in e], initial_U=[18.0 * k for k in e], scalars=sc,
                 reference_velocity=18.0, settings=Settings(max_iter=3000, tol=1e-6 if kind == "carre" else 1e-7), **kw)
    if before is not None:
        s.U, s.nut = before.U.copy(), before.nut.copy()
        for store, old in ((s.state, before.state), (s.scalars, before.scalars)):
            for q in store:
                store[q] = old[q].copy()
    return s, s.run_steady()


def main(kinds, n, y1, models):
    warnings.simplefilter("ignore")
    for (kind, reb, ret0), nu in REF.items():
        if kind not in kinds:
            continue
        print(f"{kind}, Re_b = {reb}, {n} mailles, y⁺ {y1} ; écart à la DNS avec Pr_t = " + " / ".join(map(str, LAWS)))
        for model in models:
            ret, s = ret0, None
            for _ in range(8):                                 # Re_τ qui donne le débit de la DNS
                s, ok = flow(kind, model, ret, n, y1, nu, s)
                V = np.asarray(s.fvm.V)
                r = 2 * float(V @ s.U[:, 0] / V.sum()) * ret / reb
                if abs(r - 1) < 2e-3 or not ok:
                    break
                ret /= r ** 0.88
            q, w, out = 1.0 if kind == "canal" else 0.5, V * s.U[:, 0], []
            for i, (Pr, ref) in enumerate(nu.items()):
                d = [2 * q * Pr * ret * w.sum() / float(w @ s.scalars[f"T{i}_{j}"]) / ref - 1 for j in range(len(LAWS))]
                out.append(f"Pr {Pr:g} : " + " / ".join(f"{100 * k:+.1f}" for k in d))
            print(f"  {model:4s} Re_b {r * reb:.0f}, Re_τ {ret:.0f} (DNS {ret0}), Cf {100 * ((ret / ret0 / r) ** 2 - 1):+.1f} % | " + " | ".join(out) + (" %" if ok else " % NON CONVERGÉ"), flush=True)


if __name__ == "__main__":
    opt = dict(a.split("=") for a in sys.argv[1:] if "=" in a)
    main([a for a in sys.argv[1:] if "=" not in a] or ["tuyau", "canal", "carre"], int(opt.get("mailles", 96)),
         float(opt.get("y1", 0.1)), opt.get("modeles", "sst,kw,sa,ke").split(","))
