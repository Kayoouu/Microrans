"""Conduit carré chauffé, tournant, turbulent, contre des MESURES : docs/repere_tournant.md § 3.18.

    PYTHONPATH=.:tools/validation python tools/validation/conduit_carre_nasa.py Ro=0.24 dr=0.13 [f=1] [entree=jet|plate]
        [modele=sst|sa] [correction=1] [gk=0] [tol=1e-5] [max_iter=1500] [relax_p=0.7]
        [convection_turb=linearUpwindLimited|upwind] [L=18] [T=0 : durée du calcul en temps, en d/V, après max_iter itérations ; pas de 0.05]
    … conduit_carre_nasa.py tout           les six essais, avec et sans correction, et la figure (≈ 1 h 30 sur un cœur)
    … conduit_carre_nasa.py figure         la figure seule, à partir de conduit_carre_nasa.json

Mesures : Hajek, Wagner, Johnson, Higgins et Steuber, NASA CR-4396 (1991), parois lisses, première branche (écoulement vers
l'extérieur) : conduit carré, quatre parois de cuivre à la même température, air à 10 bar, Re = 25 000, rayon moyen 49 d.
Ro = Ωd/V ; dr = (Δρ/ρ) à l'entrée = (T_paroi − T_entrée) / T_paroi. Chiffres relevés sur les figures 19 et 29 du rapport
(échelle logarithmique, ± 3 % de lecture) : Nu / (0.0176 Re^0.8) à X/d = 4.7, 8.5 et 12.4, moyenne sur 3.3 d de long.

Calcul : d = V = 1, demi-conduit (plan de symétrie perpendiculaire à l'axe de rotation), 18 d de long ; le coude qui suit la
branche (X/d = 14.3) n'est pas calculé. entree=jet : vitesse mesurée à la buse (figure 67), 1.6 V au cœur, presque nulle
aux parois ; entree=plate : uniforme. Coriolis pousse le fluide vers −y : paroi « bottom » = trailing (haute pression)."""
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np

from microrans.fv2d.solver import Settings, Solver2D
from microrans.mesh2d.blocks import grading_for_first_cell
from microrans.mesh3d import box_mesh

RE, PR, R0, XD = 25000.0, 0.71, 41.5, (4.65, 8.51, 12.37)
# (Ro, Δρ/ρ) : paroi leading (Coriolis en écarte le fluide), paroi trailing (Coriolis l'y pousse)
MESURE = {(0.0, 0.13): ((1.22, 1.04, 1.01), (1.41, 1.08, 1.04)),               # essai 1
          (0.18, 0.13): ((0.90, 0.55, 0.61), (1.83, 1.83, 1.92)),              # 114
          (0.24, 0.13): ((0.74, 0.43, 0.77), (1.92, 2.10, 2.38)),              # 4
          (0.35, 0.13): ((0.64, 0.66, 1.30), (2.84, 3.17, 3.15)),              # 106
          (0.475, 0.13): ((0.77, 0.84, 1.22), (3.60, 3.68, 3.40)),             # 7
          (0.24, 0.07): ((0.72, 0.40, 0.52), (1.76, 1.74, 1.84)),              # 9
          (0.24, 0.0): ((0.58, 0.37, 0.38), (1.61, 1.53, 1.64))}               # extrapolé par les auteurs, pas mesuré


def mesh(f, L=18.0):
    def g(n, length, h):
        return grading_for_first_cell(n, h / length)
    n, h = [2 * round(f * k / 2) for k in (60 + 2.7 * (L - 18.0), 40, 22)], 7.2e-4 / f
    y = g(n[1] // 2, 0.5, h)
    return box_mesh(0.0, L, 0.0, 1.0, 0.0, 0.5, *n, grading=(g(n[0], L, 0.06 / f), [[0.5, 0.5, y], [0.5, 0.5, 1.0 / y]], y),
                    names={"left": "inlet", "right": "outlet", "bottom": "trailing", "top": "leading", "back": "side",
                           "front": "sym"}, types={"trailing": "wall", "leading": "wall", "side": "wall", "sym": "symmetry"})


def report(s):
    m, al, nu0 = s.mesh, s.nu / PR, 0.0176 * RE ** 0.8
    X, V, out = m.cell_centers, m.cell_volumes, {}
    for name in ("leading", "trailing", "side"):
        sl = s.patch_slices[name]
        xb, A, q = m.face_centers[m.n_internal:][sl][:, 0], s.fvm.magSb[sl], np.abs(s.wall_heat_flux(name)[1])
        for x in XD:
            i, c = np.abs(xb - x) < 1.65, np.abs(X[:, 0] - x) < 1.65
            Tb = (V[c] * s.U[c, 0]) @ s.T[c] / (V[c] @ s.U[c, 0])
            out.setdefault(name, []).append(q[i] @ A[i] / A[i].sum() / (al * (1.0 - Tb)) / nu0)
    return out


def progress(s, it):
    """Toutes les 50 itérations, sur stderr : résidus, Nu relatifs des deux parois, part du débit qui revient en sortie."""
    if it % 50 == 0:
        r, F, h = report(s), s.F_b[s.patch_slices["outlet"]], s.residuals_now
        print(f"    it {it} : U {h['Ux']:.1e} p {h['p']:.1e} T {h['T']:.1e} ; leading "
              + " ".join(f"{v:.2f}" for v in r["leading"]) + " ; trailing " + " ".join(f"{v:.2f}" for v in r["trailing"])
              + f" ; retour en sortie {100 * np.minimum(F, 0).sum() / F.sum():.1f} %", file=sys.stderr, flush=True)


def main(Ro=0.24, dr=0.13, f=1.0, entree="jet", modele="sst", correction=1, tol=1e-5, max_iter=1500, relax_p=0.7, L=18.0, T=0.0,
         convection_turb="linearUpwindLimited", gk=0):
    m, t0 = mesh(f, L), time.perf_counter()
    r = "sqrt((y - 0.5)**2 + (z - 0.5)**2)"
    U = f"0.15 + 1.45 * 0.5 * (1 - tanh(({r} - 0.4296) / 0.1))" if entree == "jet" else "1.0"
    wall = {"type": "wall", "T": 1.0}
    b = {"inlet": {"type": "inlet", "U": [U, "0", "0"], "T": 0.0}, "outlet": {"type": "outlet", "p_mean": 0.0},
         "leading": wall, "trailing": wall, "side": wall, "sym": {"type": "symmetry"}}
    for first in (True, False):                                 # débit exactement 1 (écart d'arrondi de la formule)
        s = Solver2D(m, 1.0 / RE, b, model=modele, model_options=({"rotation_correction": bool(correction)} if Ro else {}) | (
                         {"buoyancy_production": True} if gk else {}),
                     energy={"Pr": PR, "beta": dr, "T_ref": 0.0, "gravity": [0.0, 0.0, 0.0]}, reference_velocity=1.0,
                     initial_U=(1.0, 0.0, 0.0), turbulence_inflow={"intensity": 0.05, "viscosity_ratio": 20.0},
                     rotation={"omega": [0.0, 0.0, Ro], "center": [-R0, 0.5, 0.5]} if Ro else None,
                     settings=Settings(algorithm="SIMPLEC", convection_U="linearUpwind", convection_turb=convection_turb,
                                       relax_p=relax_p, tol=tol, max_iter=int(max_iter)))
        if first:
            Q = -s.F_b[s.patch_slices["inlet"]].sum() / 0.5
            b["inlet"] = {**b["inlet"], "U": [f"({U}) / {Q}", "0", "0"]}
    ok, out = s.run_steady(callback=progress), report(s)
    if T:                                                       # moyenne en temps sur les derniers 60 %
        h, n = [], [0]

        def record(s, *_):
            n[0] += 1
            if n[0] % 5 == 0:
                h.append([v for w in out for v in report(s)[w]])
        s.settings.time_scheme, s.settings.n_outer = "backward", 2
        s.run_transient(0.05, T, callback=record)
        h = np.array(h)[2 * len(h) // 5:]
        out = dict(zip(out, h.mean(0).reshape(3, 3).tolist()))
        print("  moyenne en temps ; écart-type " + " ".join(f"{v:.2f}" for v in h.std(0)))
    print(f"Ro {Ro}, Δρ/ρ {dr}, entrée {entree}, {modele}{'' if correction else ' sans correction'}{', G_k' if gk else ''}, {m.n_cells} mailles "
          f"(débit {Q:.4f} avant mise à l'échelle) : {'convergé' if ok else 'NON convergé'}, {s.iterations} it, "
          f"{time.perf_counter() - t0:.0f} s, y+ max {max(s.wall_shear(k)[2].max() for k in out):.2f}")
    ref = dict(zip(("leading", "trailing"), MESURE.get((Ro, dr), ())))
    for k, v in out.items():
        print(f"  {k:9s} " + "  ".join(f"{a:.2f}" for a in v) + ("   mesuré " + "  ".join(
            f"{e:.2f} ({100 * (a / e - 1):+.0f} %)" for a, e in zip(v, ref[k])) if k in ref else ""), flush=True)
    return out


def tout(fichier="conduit_carre_nasa.json"):
    """Les six essais, avec et sans correction de rotation (≈ 1 h 30 sur un cœur), puis la figure."""
    out = {}
    for Ro, dr in ((0.0, 0.13), (0.18, 0.13), (0.24, 0.13), (0.35, 0.13), (0.475, 0.13), (0.24, 0.07)):
        for c in (1, 0) if Ro else (1,):
            t = {"T": 50.0, "max_iter": 100} if Ro > 0.4 and c else {"max_iter": 500}     # celui-là n'est pas stationnaire
            out[f"{Ro} {dr} {c}"] = main(Ro, dr, correction=c, relax_p=0.4, **t)
            Path(fichier).write_text(json.dumps(out), encoding="utf-8")
    figure(fichier)


def figure(fichier="conduit_carre_nasa.json", image="docs/conduit_carre_nasa.png"):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    r = json.loads(Path(fichier).read_text(encoding="utf-8"))
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": "#191919", "axes.edgecolor": "#c9c9c9",
                         "axes.labelcolor": "#666666", "xtick.color": "#666666", "ytick.color": "#666666"})
    f, ax = plt.subplots(2, 3, figsize=(9.6, 6.4), sharex=True, sharey=True, layout="constrained")
    Ros = [q for q, dr in MESURE if dr == 0.13]
    for i, (wall, title) in enumerate((("trailing", "Paroi vers laquelle Coriolis pousse l'air"),
                                       ("leading", "Paroi opposée"))):
        for j, x in enumerate(XD):
            a = ax[i, j]
            for c, color, name in ((1, "#257de0", "calcul SST, correction de rotation (défaut)"),
                                   (0, "#f47230", "calcul SST, sans correction")):
                a.plot(Ros, [r[f"{q} 0.13 {c if q else 1}"][wall][j] for q in Ros], color=color, lw=2, label=name,
                       marker="o", ms=5, mec="white", mew=1)
            a.plot(Ros, [MESURE[q, 0.13][1 if i == 0 else 0][j] for q in Ros], "D", color="#191919", ms=8, mec="white",
                   mew=1.5, label="mesure NASA CR-4396", zorder=5)
            a.set_yscale("log")
            a.set_yticks([0.25, 0.5, 1, 2, 4], ["0.25", "0.5", "1", "2", "4"])
            a.minorticks_off()
            a.set(ylim=(0.2, 5.0), xlim=(-0.02, 0.5))
            a.grid(color="#ececec", lw=0.8)
            a.spines[["top", "right"]].set_visible(False)
            a.set_title(f"{title}\nà {x:.1f} diamètres de l'entrée" if j == 0 else f"à {x:.1f} diamètres", loc="left",
                        fontsize=9, color="#191919")
            if i:
                a.set_xlabel("Ωd / V")
        ax[i, 0].set_ylabel("Nu / Nu conduit établi immobile")
    f.legend(*ax[0, 0].get_legend_handles_labels(), loc="outside lower center", ncols=3, frameon=False)
    f.suptitle("Conduit carré chauffé tournant, Re = 25 000, Δρ/ρ = 0.13 : refroidissement de chaque paroi", x=0.01, ha="left",
               fontsize=11)
    f.savefig(image, dpi=150)


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    mode = sys.argv[1] if len(sys.argv) > 1 and "=" not in sys.argv[1] else ""
    kw = dict(a.split("=", 1) for a in sys.argv[2 if mode else 1:])
    if mode:
        {"tout": tout, "figure": figure}[mode](**kw)
    else:
        main(**{k: v if k in ("entree", "modele", "convection_turb") else float(v) for k, v in kw.items()})
