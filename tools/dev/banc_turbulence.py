"""Banc de cas turbulents stationnaires : une révision (A, HEAD par défaut) contre l'arbre de
travail (B) : divergence, convergence, itérations, efforts.

    python tools/dev/banc_turbulence.py [--ref HEAD] [--cas naca_O_sa,plaque_sst] [--taches 2]

À lancer (en arrière-plan ; ≈ 20 min de calcul, + autant la première fois pour la révision A, dont les
résultats sont gardés dans <tmp>/microrans_dev/banc_reference) avant toute poussée qui touche
fv2d/solver.py, fvm.py, gradient.py, coupled.py ou models/. Né au lot C38 à C40 : la relaxation
locale (C26) avait rendu le couplé divergent sur un maillage en C à champ lointain éloigné, et
k-ω et k-ε autour d'un profil ; la suite de tests passait.

Code de sortie 1 si un cas qui convergeait ne converge plus, demande 20 % d'itérations de plus,
ou si un effort change de plus de 0.1 % ; à expliquer avant de pousser."""
from __future__ import annotations

import argparse
import copy
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

RESULTAT = "@@banc "


def cas() -> dict:
    """Nom -> (exemple, modifications {section: {clé: valeur}}, incidence ou None)."""
    c = {}
    for grille, maillage in (("O", {}), ("C", {"type": "cgrid"})):
        for m in ("sa", "sst", "kw", "ke"):
            c[f"naca_{grille}_{m}"] = ("naca0012_sa", {"mesh": maillage, "physics": {"model": m}},
                                       None)
    loin = {"type": "cgrid", "farfield_radius": 100.0}
    c["naca_C_sa_R100"] = ("naca0012_sa", {"mesh": loin}, None)
    c["naca_C_sa_14deg"] = ("naca0012_sa", {"mesh": {"type": "cgrid"}}, 14.0)
    for m in ("sst", "kw"):
        c[f"naca_O_{m}_simplec"] = ("naca0012_sa", {"physics": {"model": m},
                                                    "solver": {"algorithm": "SIMPLEC"}}, None)
    for m in ("sa", "sst", "kw", "ke"):
        c[f"plaque_{m}"] = ("plaque_plane_sa", {"physics": {"model": m}}, None)
    for e in ("plaque_plane_loi_de_paroi", "plaque_plane_transition_t3a", "canal_turbulent_3d",
              "tuyau_turbulent_sst"):
        c[e] = (e, {}, None)
    return c


def un_cas(nom: str) -> dict:
    """Dans le processus fils, avec le microrans du PYTHONPATH."""
    import warnings

    from microrans.cli import examples_dir
    from microrans.fv2d.case import run_case
    from microrans.mesh2d.builder import load_config
    warnings.simplefilter("ignore")
    exemple, modifs, incidence = cas()[nom]
    c = copy.deepcopy(load_config(examples_dir() / f"{exemple}.toml"))
    for section, valeurs in modifs.items():
        c[section].update(valeurs)
    if incidence is not None:
        c["bodies"][0]["incidence"] = incidence
    c["solver"]["max_iter"] = min(c["solver"].get("max_iter", 800), 3000)
    with tempfile.TemporaryDirectory() as d:
        try:
            s = run_case(c, out_dir=d, verbose=False, plot=False)
        except FloatingPointError as e:
            return {"etat": str(e).split("(")[0].strip().replace("Le calcul a ", "")}
    efforts = {f"{k}.{q}": v[q] for k, v in s.items() if isinstance(v, dict) and "Cd" in v
               for q in ("Cd", "Cl") if abs(v[q]) > 1e-4}
    return {"etat": "convergé" if s["converged"] else "non convergé", "it": s["iterations"],
            "efforts": efforts}


def lancer(nom: str, racine: Path) -> dict:
    env = dict(os.environ, PYTHONPATH=str(racine), PYTHONSAFEPATH="1", OMP_NUM_THREADS="1",
               MPLBACKEND="Agg")
    r = subprocess.run([sys.executable, str(Path(__file__).resolve()), "--fils", nom], env=env,
                       capture_output=True, text=True, cwd=tempfile.gettempdir())
    for ligne in r.stdout.splitlines():
        if ligne.startswith(RESULTAT):
            return json.loads(ligne[len(RESULTAT):])
    return {"etat": "erreur : " + (r.stderr.strip().splitlines() or ["?"])[-1][:60]}


def lancer_ref(nom: str, racine: Path, cache: Path) -> dict:
    """Révision A : code figé, résultat gardé d'un banc à l'autre (un fichier par révision, par
    cas et par version de ce script)."""
    cle = hashlib.sha1(Path(__file__).read_bytes()).hexdigest()[:8]
    f = cache / f"{racine.name}_{nom}_{cle}.json"
    if f.is_file():
        return json.loads(f.read_text(encoding="utf-8"))
    r = lancer(nom, racine)
    if not r["etat"].startswith("erreur"):
        f.write_text(json.dumps(r), encoding="utf-8")
    return r


def verdict(a: dict, b: dict) -> str:
    if a["etat"] == "convergé" and b["etat"] != "convergé":
        return "RÉGRESSION"
    if b["etat"] != "convergé":
        return "—"
    if a["etat"] != "convergé":
        return "mieux"
    if b["it"] > 1.2 * a["it"] + 5:
        return f"PLUS LENT (×{b['it'] / a['it']:.2f})"
    e = max((abs(b["efforts"].get(k, 0.0) / v - 1.0) for k, v in a["efforts"].items()),
            default=0.0)
    return f"EFFORTS {100 * e:+.2f} %" if e > 1e-3 else "ok"


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--ref", default="HEAD", help="révision A (défaut HEAD)")
    p.add_argument("--cas", help="noms séparés par des virgules (défaut : tous)")
    p.add_argument("--taches", type=int, default=2, help="calculs simultanés (défaut 2)")
    p.add_argument("--fils", help=argparse.SUPPRESS)
    a = p.parse_args()
    if a.fils:
        print(RESULTAT + json.dumps(un_cas(a.fils)))
        return 0
    noms = a.cas.split(",") if a.cas else list(cas())
    inconnus = sorted(set(noms) - set(cas()))
    if inconnus:
        p.error(f"cas inconnus : {', '.join(inconnus)} ; possibles : {', '.join(cas())}")
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from _commun import copier_arbre, dossier_travail, instantane_revision
    ancien = instantane_revision(a.ref)
    mauvais = 0
    with tempfile.TemporaryDirectory(dir=dossier_travail("banc")) as t, \
            ThreadPoolExecutor(a.taches) as ex:
        nouveau = copier_arbre(Path(t))
        cache = dossier_travail("banc_reference")
        paires = [(n, ex.submit(lancer_ref, n, ancien, cache), ex.submit(lancer, n, nouveau))
                  for n in noms]
        for n, fa, fb in paires:
            ra, rb = fa.result(), fb.result()
            v = verdict(ra, rb)
            mauvais += v not in ("ok", "—", "mieux")
            txt = [f"{r['etat']} {r.get('it', '')}".strip() for r in (ra, rb)]
            ef = " ".join(f"{k}={x:.5g}" for k, x in rb.get("efforts", {}).items())
            print(f"{n:30s} {txt[0]:32s} -> {txt[1]:32s} {v:20s} {ef}", flush=True)
    return int(mauvais > 0)


if __name__ == "__main__":
    sys.exit(main())
