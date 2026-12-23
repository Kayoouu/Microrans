---
name: lot
description: Procédure d'un lot de travail microrans (relance quotidienne, ou lot demandé par l'utilisateur) - départ, preuve que chaque test échoue sans la correction, comparaisons avant / après, suite complète, poussée, CI, mémoire, rétrospective. À suivre pour tout lot de a_faire.md.
---

# Procédure d'un lot

Un lot = une tâche de `.claude/memoire/a_faire.md`, dans l'ordre. Les règles de fond sont
dans `CLAUDE.md` ; cette page dit comment les appliquer avec les outils `tools/dev`.

## 1. Départ (5 min)

1. `git pull origin claude/sweet-knuth-tdnyri`. L'état de la CI du dernier commit poussé est
   affiché au démarrage (hook) ; sinon `python tools/dev/ci.py etat`. **CI rouge : la
   corriger d'abord**, c'est le lot du jour.
2. Lire la tâche dans `a_faire.md` et, pour un point d'audit, sa ligne dans
   `docs/audit_utilisateur.md` (reproduction).
3. Lundi (ou si la dernière campagne de non-régression notée dans `bilan_lots.md` date de
   plus de 7 jours) : relancer d'abord les campagnes c1, c6, c7, c8 de `tools/audit`
   (en arrière-plan) et comparer au dernier relevé.
4. Écrire le lot dans « En cours » de `a_faire.md` avec : points, critère « fait quand »,
   estimation (lots ou heures). Une reprise après compaction repart de là.

## 2. Chaque point

1. **Reproduire d'abord** (commande ou test qui montre le défaut), puis corriger.
2. **Le test prouve la correction** :
   `python tools/dev/echoue_avant.py tests/test_x.py::test_y`. Attendu : « échoue avant :
   OK ». « Preuve faible » (échec par fonction ou clé absente) : ajouter une assertion sur
   le comportement, qui échoue sur l'ancien code. Pour l'éviter d'emblée (F3) : importer
   un module nouveau à la fin du test, et poser dans le test la valeur qu'un exemple
   modifié apporte, au lieu de la lire dans l'exemple.
3. **Résultats inchangés là où ils doivent l'être** : `python tools/dev/ab.py egalite --
   run2d <exemple> -o {out} --no-plot -q --set solver.max_iter=30` sur les exemples
   touchés ; une différence doit être voulue et expliquée.
   Changement de la méthode numérique : comparer aussi les historiques de résidus (ancien /
   nouveau, un cas orthogonal et un non orthogonal) ; un arrêt sur les efforts cache un
   plateau (G1 : f9bc44e poussé avec des résidus du NACA 30 fois plus hauts). Y ajouter
   un balayage (polaire, continuation) : c9d3b09 a coûté +24 % d'itérations sur la polaire,
   invisible sur les exemples isolés. Comparer un balayage à une **référence menée à
   convergence** (tol 1e-11), pas à un autre balayage : en continuation, l'arrêt sur `tol`
   laisse jusqu'à 2 % d'erreur d'itération (C25 ; chiffres C24 du 15 octobre faussés).
   Turbulence, gradient ou solveur couplé touchés : `python tools/dev/banc_turbulence.py` en
   arrière-plan (20 cas, HEAD contre l'arbre) **avant** la poussée ; C26 poussé sans lui avait
   rendu le couplé divergent (C38), la suite passait.
   Opérateur changé partout : remesurer d'abord un profil en O et en C (C37).
   Solveur, gradient ou turbulence touchés : aussi `python tools/dev/banc_instationnaire.py` (18 calculs
   en temps contre leur calcul stationnaire) ; C55 poussé sans lui avait rendu l'implicite instable
   (C61 : C_d 29.9 au lieu de 2.01), la suite et le banc de turbulence passaient.
   Schéma en temps touché : d'abord `cylindre_re100_urans` jusqu'à t = 25 pour chaque schéma
   (30 s chacun ; C54 : Crank-Nicolson divergeait à t = 12.85, tous les tests passaient).
   Critère d'arrêt choisi sur des historiques enregistrés : le confirmer par le calcul réel
   complet (C25 : un 1er garde-fou bon sur 36 historiques a laissé passer 1.3e-3 à 12°).
   Script de comparaison (avant / après sur tous les exemples) : vérifier d'abord qu'il
   reproduit le défaut connu (G2 : lancé sans les types de frontières, il ne voyait
   pas le défaut de cadrage du tuyau).
4. **Tout chiffre écrit est mesuré** : temps et mémoire par
   `python tools/dev/ab.py temps --repet 2 -- …` (ordre A B B A, machine libre : la charge
   est affichée) ; préciser les conditions dans le texte. Étude de plusieurs minutes
   (convergence, balayage) : d'abord sur un cas à solution exacte et petits maillages
   (ordre, valeur exacte retrouvés ?), puis l'étude complète. Étude de convergence en
   maillage : mesurer d'abord l'erreur d'itération sur un maillage (deux longueurs de calcul
   ou deux réglages du solveur) ; un arrêt sur `monitor_tol` seul ne la garantit pas.
   Deux réglages du solveur donnent deux résultats « convergés » différents : contre-épreuve
   (audit 3, C24) — repartir de la solution convergée de l'un avec le réglage de l'autre ;
   si elle s'en éloigne puis se stabilise, c'est un autre point fixe (défaut de
   discrétisation), pas de l'erreur d'itération. Campagne : lire l'en-tête du script
   (arguments) avant de la lancer (c3c lancée avec un mauvais argument).
5. Relecture adverse du diff (`git diff`) avec la liste des défauts déjà trouvés par les
   audits : chemins 2D / 3D / axisymétrique, reprise (exacte ?), interface = ligne de
   commande, dossier courant ≠ dossier du cas, Windows (chemins, encodage, virgule
   décimale), Python 3.10, exécutable (imports cachés de PyInstaller), messages en
   français, documentation / référence des clés à jour.

## 3. Avant de pousser

1. `python tools/dev/suite.py` **en arrière-plan** (suite complète sur une copie : on peut
   éditer la doc pendant ce temps), **une fois le code du lot fini** (F3 : une suite lancée
   sur un arbre provisoire, à refaire ; G1 : en-têtes des exemples, dans microrans/, compris ;
   G2 : docstrings de microrans/ aussi : les mettre à jour avant de lancer la suite). Avant, si un format de sortie change (en-tête CSV,
   clé JSON, titre de figure) : `grep -rn "<ancien texte>" tests/` et mettre à jour les
   tests trouvés (F3 : en-tête de wall_*.csv figé dans test_case3d, vu après 10 min). Le hook avant poussée la **réclame** si microrans/ ou
   tests/ changent ; il vérifie aussi ruff, branche, force, tags, noms de modèles, tomllib.
2. Docs (README, référence des clés : `python -m microrans.fv2d.validate >
   docs/reference_cas.md` si une clé change), statuts de l'audit.
3. Commit en français : quoi, pourquoi, chiffres mesurés ; lignes d'attribution.
4. `git push -u origin claude/sweet-knuth-tdnyri`.

## 4. Après la poussée

1. `python tools/dev/ci.py attendre --executables` en arrière-plan (`--executables` si
   microrans/ ou packaging/ ont changé) : conclusion, étapes en échec, artefacts et ligne
   prête pour `etat.md`. Échec : `get_job_logs` (MCP) pour le détail, corriger, repousser.
2. Campagnes `tools/audit` concernées par le lot, relancées.

## 5. Fin du lot

1. Mémoire : `etat.md` (dernier lot, liens CI / exécutables), `a_faire.md` (« En cours »
   vidé, tâche retirée), `journal.md` (détail, chiffres), `bilan_lots.md` (ligne : estimé,
   réel = relance → dernier commit, tests ajoutés, rétro). Heures lues, jamais estimées :
   `git log -1 --format=%ad --date=format:%H:%M` et `date -u` (F2 : 04:48 écrit de tête,
   04:12 en réalité).
2. **Rétrospective (2 min)** : qu'est-ce qui a coûté du temps ou causé une erreur ? Si un
   outil, un hook ou une ligne de cette procédure l'évite : le faire tout de suite si
   c'est moins de 15 min, sinon l'ajouter aux « Petits travaux ». Noter le changement et,
   aux lots suivants, son effet constaté (sinon le retirer).
3. Compte rendu en français : fait / ne marche pas / chiffres / liens (CI, exécutables) /
   prochaine tâche. Lot suivant seulement si petit (< 1 h).
