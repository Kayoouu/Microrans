"""Suite complète des tests sur une COPIE de l'arbre de travail.

On peut continuer d'éditer pendant qu'elle tourne (plus de course avec
test_reference_document_up_to_date quand on régénère la doc). Le résultat est enregistré
avec l'identifiant des sous-arbres microrans/ et tests/ testés : le contrôle avant poussée
(avant_push.py) vérifie que le code poussé est exactement celui qui a passé la suite.

    python tools/dev/suite.py                # à lancer en arrière-plan (5 à 8 min)
    python tools/dev/suite.py --parties 3    # suite complète, 3 fichiers de test à la fois
    python tools/dev/suite.py tests/test_x.py -k reprise   # arguments passés à pytest

--parties N : un processus pytest par fichier, N à la fois, les plus longs d'abord (durées du
passage précédent). Mêmes tests ; la suite passe seulement si tous les fichiers passent.

Sortie : journal complet dans <tmp>/microrans_dev/suite/suite.log, résumé en fin de sortie.
"""
from __future__ import annotations

import json
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _commun import (arbres_code, copier_arbre, dossier_travail,  # noqa: E402
                     env_microrans, git)

RESULTATS = "resultats_suite.json"


def resultats_enregistres() -> list:
    f = dossier_travail("suite") / RESULTATS
    try:
        return json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return []


def par_fichiers(copie, base, parties) -> tuple[int, str]:
    """(code de retour, journal) : un pytest par fichier de test, `parties` à la fois."""
    f_durees = base / "durees.json"
    try:
        durees = json.loads(f_durees.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        durees = {}
    fichiers = sorted((copie / "tests").glob("test_*.py"),
                      key=lambda f: -durees.get(f.name, f.stat().st_size / 1e3))

    def un(f):
        t0 = time.time()
        p = subprocess.run([sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider",
                            f"tests/{f.name}"], cwd=copie, env=env_microrans(copie),
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        return f.name, p.returncode, p.stdout, time.time() - t0
    t0 = time.time()
    with ThreadPoolExecutor(parties) as pool:
        res = list(pool.map(un, fichiers))
    f_durees.write_text(json.dumps({n: round(d, 1) for n, _, _, d in res}), encoding="utf-8")
    compte = {}
    for _, _, sortie, _ in res:
        fin = sortie.strip().splitlines()[-1] if sortie.strip() else ""
        for n, quoi in re.findall(r"(\d+) (passed|failed|skipped|errors?|warnings?)", fin):
            quoi = quoi.rstrip("s") if quoi.startswith(("error", "warning")) else quoi
            compte[quoi] = compte.get(quoi, 0) + int(n)
    # un fichier qui s'arrête sans compte de tests (plantage) est un échec
    plantes = [n for n, rc, sortie, _ in res if rc not in (0, 1)]
    ordre = [q for q in ("failed", "error", "passed", "skipped", "warning") if q in compte]
    fin = ", ".join(f"{compte[q]} {q}" for q in ordre) + f" in {time.time() - t0:.0f}s"
    texte = "".join(f"==== {n} ({d:.0f} s)\n{sortie}\n" for n, _, sortie, d in res)
    texte += "".join(f"ERROR {n} : pytest arrêté\n" for n in plantes) + fin + "\n"
    return max((rc for _, rc, _, _ in res), default=1), texte


def main(args) -> int:
    if args and args[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    parties = 1
    if args[:1] == ["--parties"]:
        parties, args = int(args[1]), args[2:]
        if args:
            sys.exit("--parties : suite complète seulement (pas d'autre argument)")
    base = dossier_travail("suite")
    copie = base / "copie"
    shutil.rmtree(copie, ignore_errors=True)
    arbres = arbres_code()
    copier_arbre(copie)
    sha = git("rev-parse", "--short", "HEAD")
    modifie = bool(git("status", "--porcelain", "--untracked-files=no"))
    journal = base / "suite.log"
    cmd = [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider", *args]
    t0 = time.time()
    if parties > 1:
        rc, texte = par_fichiers(copie, base, parties)
        journal.write_text(texte, encoding="utf-8")
    else:
        with open(journal, "w", encoding="utf-8") as fh:
            p = subprocess.Popen(cmd, cwd=copie, env=env_microrans(copie), stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, text=True)
            for ligne in p.stdout:
                fh.write(ligne)
            rc = p.wait()
    duree = time.time() - t0
    lignes = journal.read_text(encoding="utf-8").splitlines()
    resume = next((x for x in reversed(lignes) if " in " in x and
                   ("passed" in x or "failed" in x or "error" in x)), "(pas de résumé)")
    echecs = [x for x in lignes if x.startswith(("FAILED", "ERROR"))]
    complete = not args
    res = {"date": time.strftime("%Y-%m-%d %H:%M:%S"), "commit": sha, "arbre_modifie": modifie,
           "arbres": arbres, "rc": rc, "complete": complete, "resume": resume.strip("= "),
           "duree_s": round(duree)}
    if complete:
        hist = [r for r in resultats_enregistres() if r.get("arbres") != arbres][-9:]
        (base / RESULTATS).write_text(json.dumps(hist + [res], indent=1), encoding="utf-8")
    print("\n".join(echecs[:30]))
    print(f"Suite {'complète' if complete else 'partielle'} sur {sha}"
          f"{' + modifications non commitées' if modifie else ''} : {res['resume']} "
          f"({duree / 60:.1f} min) ; journal : {journal}")
    return rc


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
