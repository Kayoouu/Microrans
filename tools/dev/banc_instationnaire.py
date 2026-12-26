"""Banc instationnaire : chaque calcul en temps doit rejoindre le calcul stationnaire du même cas.

    python tools/dev/banc_instationnaire.py [--cas sphere,cylindre] [--taches 2]

À lancer (en arrière-plan, ≈ 5 min à 2 tâches) avant toute poussée qui touche fv2d/solver.py, fvm.py,
gradient.py ou models/. Né au lot C61 : C55 avait rendu tous les schémas implicites instables sur
maille fine de paroi (cylindre Re = 20 : C_d = 29.9 au lieu de 2.01, sans message) ; la suite de
tests et le banc de turbulence, stationnaire, passaient. Pas de révision de référence à calculer : la
vérité est le calcul stationnaire de l'arbre de travail.

Code de sortie 1 si un cas s'arrête, s'écarte de plus que sa tolérance, ou avertit."""
from __future__ import annotations

import argparse
import sys
import tempfile
import time
import warnings
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

# nom : (exemple ou maillage, grandeur, Δt, t_end, schéma, n_outer, tolérance relative)
# tolérances : écart mesuré le 23 décembre 2026 (C61), arrondi au-dessus (écoulement pas tout à
# fait établi)
CAS = {
    "cylindre_bdf2": ("cylindre_re20", "cylinder.Cd", 0.5, 60, "backward", 1, 4e-3),
    "cylindre_cn": ("cylindre_re20", "cylinder.Cd", 0.5, 60, "crankNicolson", 1, 5e-3),
    "cylindre_euler": ("cylindre_re20", "cylinder.Cd", 0.5, 60, "euler", 2, 6e-3),
    "sphere": ("sphere_re100_axisym", "sphere.Cd", 0.5, 60, "backward", 2, 1e-3),
    "poreux": ("filtre_poreux_conduite", "wall.Cd", 0.2, 20, "backward", 2, 1e-3),
    "poreux_cn": ("filtre_poreux_conduite", "wall.Cd", 0.2, 20, "crankNicolson", 1, 1e-3),
    "carreau": ("sang_carreau_artere", "wall.Cd", 0.01, 1, "backward", 2, 1e-3),
    "tuyau_thermique": ("tuyau_thermique", "wall.Cd", 0.2, 20, "backward", 2, 1e-3),
    "convection_Nu": ("convection_naturelle_ra1e5", "chaud.Nu_mean", 0.01, 0.5, "backward", 2, 1e-3),
    "convection_p": ("convection_naturelle_ra1e5", "chaud.Cd", 0.01, 0.5, "crankNicolson", 1, 1e-3),
    "plaque_sa": ("plaque_plane_sa", "plate.Cd", 0.05, 5, "backward", 2, 1e-3),
    "tuyau_sst": ("tuyau_turbulent_sst", "wall.Cd", 0.2, 40, "backward", 2, 1e-3),
    "naca_sa": ("naca0012_sa", "airfoil.Cd", 0.1, 10, "backward", 2, 1e-3),
    "conduite_3d": ("conduite_carree_3d", "bottom.Cd", 0.5, 40, "backward", 2, 1e-3),
    "triangles": ("unstructured", "cyl.Cd", 0.5, 60, "backward", 2, 1e-3),
    "triangles_cn": ("unstructured", "cyl.Cd", 0.2, 60, "crankNicolson", 1, 2e-3),
    "hybride": ("hybrid", "cyl.Cd", 0.5, 60, "backward", 2, 1e-3),
    "hybride_cn": ("hybrid", "cyl.Cd", 0.2, 60, "crankNicolson", 1, 2e-3),
    # explicites (Δt adaptatif, valeur de départ ici) : aucun jusqu'à C63, qui y a trouvé des parois
    # traversées par le fluide dès qu'une force (flottabilité, poreux) leur était normale
    "convection_rk3": ("convection_naturelle_ra1e5", "chaud.Nu_mean", 1e-4, 0.05, "rk3", 1, 1e-3),
    "poreux_rk3": ("filtre_poreux_conduite", "wall.Cd", 1e-3, 20, "rk3", 1, 1e-3),
}


# partent du champ stationnaire (qui ne doit pas bouger) : depuis un écoulement uniforme, le régime
# demanderait plusieurs centaines de temps convectifs (profil : C_d +4 % à t = 30 c/U) ; convection_rk3 : pour la durée
DEPUIS_LE_STATIONNAIRE = ("plaque_sa", "naca_sa", "convection_rk3")


def _cylindre(kind: str) -> dict:
    m = {"type": kind, "h_max": 2.0, "h_surface": 0.08, "growth": 0.3}
    if kind == "hybrid":
        m["layers"] = {"n": 10, "first_height": 0.005, "ratio": 1.25}
    return {"mesh": m, "domain": {
                "type": "rectangle", "x0": -8.0, "x1": 16.0, "y0": -8.0, "y1": 8.0,
                "names": {"left": "in", "right": "out", "bottom": "bas", "top": "haut"}},
            "bodies": [{"type": "circle", "center": [0.0, 0.0], "radius": 0.5, "name": "cyl"}],
            "physics": {"reynolds": 20, "reference_velocity": 1.0, "reference_length": 1.0},
            "initial": {"U": [1.0, 0.0]},
            "boundary": {"cyl": {"type": "wall"}, "in": {"type": "inlet", "U": [1.0, 0.0]},
                         "out": {"type": "outlet"}, "bas": {"type": "symmetry"},
                         "haut": {"type": "symmetry"}},
            "solver": {}, "output": {"forces": ["cyl"]}}


def _calcul(nom: str) -> tuple:
    warnings.simplefilter("ignore")
    from microrans.cli import examples_dir
    from microrans.fv2d.case import run_case
    from microrans.mesh2d.builder import load_config
    source, cle, dt, t_end, schema, n_outer, tol = CAS[nom]
    t0 = time.perf_counter()

    def un(dossier, **solver):
        c = _cylindre(source) if source in ("unstructured", "hybrid") else load_config(
            examples_dir() / f"{source}.toml")
        if solver:
            c["solver"] = {**{k: v for k, v in c["solver"].items() if k in (
                "convection_U", "convection_T", "n_nonorth", "nonorth_limit")}, **solver}
            if nom in DEPUIS_LE_STATIONNAIRE:
                c["initial"] = {"restart": str(dossier / "s" / "checkpoint.npz")}
        c["output"] = {k: v for k, v in c.get("output", {}).items() if k in (
            "forces", "wall_heat_flux")} | {"vtk": False, "checkpoint": not solver}
        s = run_case(c, examples_dir(), out_dir=dossier / ("t" if solver else "s"), verbose=False,
                     plot=False)
        corps, grandeur = cle.split(".")
        return float(s[corps][grandeur]), [w for w in s.get("warnings", []) if "chaque pas" in w]

    with tempfile.TemporaryDirectory() as d:
        ref, _ = un(Path(d))
        try:
            val, avert = un(Path(d), mode="transient", time_scheme=schema, dt=dt, t_end=t_end,
                            n_outer=n_outer, log_every=10 ** 9, adjust_dt=schema.startswith("rk"))
        except (FloatingPointError, ValueError) as exc:
            return nom, ref, None, tol, str(exc)[:80], time.perf_counter() - t0
    return nom, ref, val, tol, "oscillations" if avert else "", time.perf_counter() - t0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("--cas", help="noms (ou débuts de noms) séparés par des virgules (défaut : tous)")
    ap.add_argument("--taches", type=int, default=2, help="calculs simultanés (défaut 2)")
    a = ap.parse_args()
    noms = [n for n in CAS if not a.cas or any(n.startswith(k) for k in a.cas.split(","))]
    mauvais = 0
    with ProcessPoolExecutor(max_workers=a.taches) as ex:
        for nom, ref, val, tol, note, t in ex.map(_calcul, noms):
            source, cle, dt, t_end, schema, n_outer, _ = CAS[nom]
            ecart = float("nan") if val is None else val / ref - 1.0
            ok = val is not None and abs(ecart) <= tol and not note
            mauvais += not ok
            print(f"{nom:16s} {cle:14s} Δt {dt:<5g} {schema:13s} stationnaire {ref:<11.5g} en temps "
                  + (f"{val:<11.5g} écart {100 * ecart:+.2f} %" if val is not None else "ARRÊT")
                  + f" (tolérance {100 * tol:.1f} %) {'ok' if ok else 'ÉCHEC'} {note} {t:.0f} s",
                  flush=True)
    print(f"{len(noms) - mauvais} / {len(noms)} cas rejoignent le calcul stationnaire")
    return 1 if mauvais else 0


if __name__ == "__main__":
    sys.exit(main())
