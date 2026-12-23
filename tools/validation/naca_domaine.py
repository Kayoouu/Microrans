"""NACA 0012, α = 4°, Re = 1e6, Spalart-Allmaras (exemple naca0012_sa) : effet de la taille
du domaine (rayon R du champ lointain) sur C_l et C_d, maillage en O et maillage en C, avec et
sans la correction du champ lointain (fv2d/farfield.py ; [boundary.farfield] vortex).

Maillage de l'exemple (128 mailles sur le profil, 1re maille 2e-5, 32 mailles de sillage en
C) ; R = 15, 30, 100, 300 avec 61, 64, 70, 76 mailles radiales (même raison de progression, 1.22).
Solveur couplé, résidus à 1e-9, sans arrêt sur les efforts.

    python tools/validation/naca_domaine.py <dossier> [R …]
    (variable d'environnement KINDS = "ogrid" ou "cgrid" : un seul des deux maillages)
"""
import copy
import json
import os
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from microrans.cli import examples_dir  # noqa: E402
from microrans.fv2d.case import run_case  # noqa: E402
from microrans.mesh2d.builder import load_config  # noqa: E402

OUT = Path(sys.argv[1]).resolve()
OUT.mkdir(parents=True, exist_ok=True)
N_RADIAL = {15.0: 61, 30.0: 64, 100.0: 70, 300.0: 76}
RADII = [float(a) for a in sys.argv[2:]] or list(N_RADIAL)
KINDS = os.environ.get("KINDS", "ogrid cgrid").split()


def run(kind, R, vortex):
    c = copy.deepcopy(load_config(examples_dir() / "naca0012_sa.toml"))
    c["mesh"].update(type=kind, farfield_radius=R, n_radial=N_RADIAL[R])
    c["boundary"]["farfield"]["vortex"] = vortex
    c["solver"].update(algorithm="coupled", max_iter=1000, monitor_tol=None, tol=1e-9,
                       log_every=100000)
    t0 = time.perf_counter()
    s = run_case(c, out_dir=OUT / f"{kind}_R{R:g}_{vortex}", verbose=False, plot=False)
    a = s["airfoil"]
    r = {"cellules": s["n_cells"], "Cd": a["Cd"], "Cl": a["Cl"], "Cd_pression": a["Cd_pressure"],
         "converge": s["converged"], "iterations": s["iterations"],
         "temps_s": round(time.perf_counter() - t0, 1)}
    print(f"== {kind} R = {R:g}, vortex = {vortex} : {r}", flush=True)
    return r


res = {kind: {v: {R: run(kind, R, v) for R in RADII} for v in ("auto", "none")} for kind in KINDS}
(OUT / f"naca_domaine_{'_'.join(KINDS)}.json").write_text(
    json.dumps(res, indent=1, ensure_ascii=False), encoding="utf-8")
