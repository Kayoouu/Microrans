# Bilan des lots : estimé / réel, rétrospectives, indicateur du jalon A

À compléter à la fin de chaque lot (skill `lot`, étape « Fin »). Sert à :
1. comparer estimé et réel, pour que les délais donnés à l'utilisateur reposent sur des
   chiffres (jusqu'ici : estimations seulement) ;
2. suivre l'indicateur du jalon A (résultats faux silencieux trouvés par audit) ;
3. garder les changements de méthode issus des rétrospectives (et vérifier qu'ils servent).

## Lots

Réel = durée de session mesurée par l'heure de la relance et des commits (git log), pas le
temps de calcul de l'utilisateur. « Défauts après coup » : défauts introduits par ce lot
et trouvés plus tard (à remplir rétroactivement).

| Date | Lot | Estimé | Réel | Tests ajoutés | Défauts après coup | Rétro : ce qui a coûté → changement |
|---|---|---|---|---|---|---|
| 2026-10-04 | F1 (9 points) | 1 lot | ≈ 50 min (relance 03:53 → 04:41) | 11 | — | C15 bloqué sur une décision de l'utilisateur → poser la question tôt, continuer le reste |
| 2026-10-04 | C15 | 1 lot | ? (début non noté) | 3 | — | — |
| 2026-10-05 | F1b (5 points) | 1 à 2 lots | ≈ 45 min (03:53 → 04:35) | 6 | — | `git stash` à la main pour prouver chaque test, comparaisons avant / après réécrites à chaque fois, suite lancée pendant l'édition de la doc (course connue) → outils tools/dev (echoue_avant, ab, suite) |
| 2026-10-05 | Outillage (demande de l'utilisateur) | non estimé | ≈ 35 min (≈ 23:05 → CI verte 23:37) | 4 | — | 3 défauts des outils trouvés en les essayant (--ref avalé, erreurs déclarées identiques, « git push » cité pris pour une poussée) → essayer chaque outil sur un cas connu avant de s'y fier |
| 2026-10-06 | F2 (12 points) | 1 lot (F2 à F4 : 3 à 5) | 34 min (03:53 → CI verte 04:27 ; 2 commits, 2 suites, 2 constructions) | 12 | — | cas de reproduction mal écrits deux fois (compressible sans `compressible = true` ni état amont ; 3D sans faces d'extrusion) → partir d'un exemple existant modifié plutôt qu'écrire un cas à la main. Outils : echoue_avant 12 preuves en 1 appel, ab egalite 5 exemples en < 1 min : utiles |
| 2026-10-07 | F3 (7 points) | 1 à 2 lots | 55 min (03:53 → commit 04:48 ; 3 suites dont 2 en trop, 10 min chacune) | 8 (+1 outil) | — | suite lancée trop tôt et en-tête CSV figé dans un ancien test → skill § 3.1 (suite sur le code fini, grep de l'ancien format). Outils : echoue_avant a signalé 2 preuves faibles, corrigées ; ab.py amélioré (colonnes ajoutées) |
| 2026-10-08 | F4 (6 points) | 1 lot | 03:53 → commit 04:48 (dont 30 min de mesure du cylindre RK3 en arrière-plan et 10 min d'A/B raccourci ; 1 suite) | 5 | — | chiffre du README faux de ×1.7 le même code selon le jour → durées en fourchette datée (CLAUDE.md) ; écart inattendu → A/B raccourci d'abord |
| 2026-10-09 | GCI (3 cas + taille de domaine) | 1 lot | 03:53 → commit 04:46, CI verte 04:56 (étude de 12 calculs lancée 3 fois, ≈ 5 min chacune ; 1 suite) | 3 | — | étude complète relancée pour des erreurs visibles sur le cas exact (tol 3D, r de la conduite) → skill § 2.4 : cas exact et petits maillages d'abord |
| 2026-10-10 | Maillage en C, partie 1 | 1 à 2 lots (estimé à 1 au départ) | 03:53 → commit 04:45, CI verte 04:53 (≈ 25 min de calculs de diagnostic, étude O / C 7 min, 2 suites dont 1 arrêtée) | 6 | — | erreur d'itération mesurée après l'étude, pas avant → skill § 2.4 ; suite lancée avant le dernier test (§ 3.1 non suivi) |
| 2026-10-11 | Maillage en C, partie 2 (+ campagnes c1, c6, c7, c8) | 1 lot | 03:53 → commit 04:36, CI verte 04:43 (campagnes 35 min en parallèle du lot, étude de domaine 25 min) | 0 (script de validation) | conclusion « oscillation » du 2026-10-10 fausse (décroissance lente) | c6 et c8 lancées ensemble : faux écart (fichier temporaire de c8) → noté ; relire un historique complet avant de conclure « oscillation » |
| 2026-10-12 | Maillage en C, partie 3 (+ campagnes du lundi) | 1 lot | 03:53 → commit 03:58 (analyse sur les sorties de la veille), CI verte 04:05 ; campagnes jusqu'à 04:40 | 0 | — | sorties gardées dans le scratchpad la veille : analyse en 5 min sans recalcul ; campagnes ordonnées (c8 après c1 / c6) : pas de faux écart |
| 2026-10-13 | Audit 3, partie 1 (campagnes c2 à c16, nouvelle c17, figures) | 1 lot (audit complet : 2 à 4) | 03:53 → commit 04:53, CI verte 05:00 (campagnes en arrière-plan 03:55 → 04:47 ; c17 ≈ 35 min, ralentie par 3 calculs sur 4 cœurs ; contre-épreuve C24 5 min) | 0 (campagne c17) | — | c3c lancée avec un mauvais argument (relancée, 2 min) ; c17 longue (itérations après convergence 4 à 10 fois plus chères, calculs simultanés) ; contre-épreuve « repartir de la solution convergée » : a transformé une explication fausse du README en défaut précis (C24) en 5 min → skill § 2.4 |
| 2026-10-14 | G1 (C24), partie 1 : correction de Rhie-Chow | 1 lot (G1 : 2) | 03:53 → 1er commit 04:26 (f9bc44e, CI verte), 2e version 04:47 (c9d3b09), CI verte 04:53 (3 suites dont 1 arrêtée) | 2 (+1 resserré) | f9bc44e : résidus du NACA bloqués 30 fois plus haut (vu après la poussée, en finissant une mesure) | f9bc44e poussé en ne regardant que les résultats convergés et les itérations des exemples arrêtés sur les efforts → skill § 2.3 : changement numérique = historiques des résidus comparés (ancien / nouveau) sur un cas non orthogonal avant de pousser. Suite lancée avant la dernière modification de microrans/ (en-tête d'exemple) : relancée, ≈ 8 min perdues → skill § 3.1. Ce qui a servi : comparaison au solveur couplé (autre implémentation du même flux) : vérification décisive en 1 min ; copie de l'ancien code (git worktree) pour les comparaisons côte à côte |
| 2026-10-15 | G1 (C24), partie 2 : remesures | 1 lot | 03:53 → commit 04:46 (5b0d45d), CI verte 04:54 (5 études en parallèle 03:55 → 04:33, polaire de l'ancien code 04:13 → 04:24 ; 1 suite) | 0 (scripts : vahl_davis.py, sillage dans naca_o_c.py) | c9d3b09 (partie 1) : polaire +24 % d'itérations (×2 à ×3 à forte incidence) par le plateau de résidus — prévu comme coût, pas mesuré avant la poussée | la polaire n'était pas dans les 19 exemples comparés hier (continuation : arrêt sur les efforts au lieu des résidus) → comparer aussi les itérations des balayages, pas seulement des calculs isolés. Méthode du sillage proche (12 octobre) non écrite, irreproductible → toute mesure publiée passe par un script du dépôt (fait ici). Ce qui a servi : regarder la figure refaite à côté de l'ancienne (signe de C_m), polaire de l'ancien code côte à côte (attribution à C24 en 11 min) |
| 2026-10-16 | Limiteur non orthogonal (défaut ψ = 1) | 1 lot | 03:54 → commit 05:21 (470b2c3), CI verte 05:29 (études en parallèle 03:59 → 04:53 ; étude O / C arrêtée après 25 min ; 2 suites, la 1re avec un échec réel) | 1 (+1 resserré) | C25 rendu plus fréquent par ce lot (plateau qui masquait l'arrêt trop tôt des balayages) : contourné, correction au lot suivant | erreur d'itération ignorée deux fois : polaire « sans limiteur » à tol 1e-5 prise d'abord pour plus rapide (2 247 it) alors que ses points étaient faux, et chiffres C24 d'hier tirés d'une polaire ancienne arrêtée trop tôt → toute comparaison de balayage se fait contre une référence menée à convergence (fait : polaire tol 1e-11). Ce qui a servi : historique des efforts (it à 1e-3…1e-6 du final) pour choisir tol ; petit cas à 2 048 cellules pour le test (3 s) |
| 2026-10-17 | C25 : garde-fou des efforts sur l'arrêt par les résidus | 1 lot | 03:53 → commit 04:39 (643462f), CI verte 04:47 (historiques 20 min en parallèle, analyses sur historiques sans recalcul, 2 polaires réelles ; 1 suite + c17) | 2 (+1 revenu à tol 1e-5) | — | le premier garde-fou (dérive entre les bouts) validé sur les seuls historiques a laissé passer 1.3e-3 sur la polaire réelle (extremum) → toujours confirmer un critère par un calcul réel sur le balayage complet, pas seulement sur des historiques choisis. Ce qui a servi : enregistrer une fois les historiques (efforts + résidus à chaque itération) puis évaluer les critères après coup : 10 variantes comparées en secondes, et l'émulation a redonné exactement les itérations des calculs réels |
| 2026-10-18 | G2 : figures (L8 à L11) | 1 lot | 03:53 → commit 04:26 (e69803a), CI verte 04:34 (1 suite, 6.2 min ; figures regardées avant / après sur 7 exemples) | 7 (6 échouent avant, 1 preuve faible) | — | (1) docstring de microrans/fv2d/case.py modifiée pendant la suite (règle § 3.1 écrite, pas suivie) : vue à temps, annulée (sinon suite à refaire, 6 min) → skill § 3.1 : textes de microrans/ (docstrings) mis à jour avant la suite. (2) Script de comparaison du cadrage lancé sans les types de frontières : « aucun changement » pour le tuyau, en contradiction avec l'audit → corrigé ; règle : un script de comparaison doit d'abord reproduire le défaut connu (skill § 2.3). Ce qui a servi : mesurer avant de corriger (L9 : 3 des 5 cas de l'audit n'étaient pas du bruit) ; comparer sur tous les exemples (L10 : effet de bord sur 13 exemples vu avant les tests) |
| 2026-10-19 | Audit 3 partie 2 : `monitor_tol` (+ campagnes du lundi) | 1 lot | 03:53 → commit 04:17 (20b0f9d), CI verte 04:26 (analyses après coup sur les historiques du 17 : secondes ; 2 calculs réels ; campagnes 03:56 → ~04:45 ; 2 suites dont 1 arrêtée) | 0 (aucun comportement changé) | — | (1) `git add -A microrans` pendant c8 a pris un fichier temporaire de c8 → retiré avant la poussée, `.gitignore` complété. (2) Texte de la clé corrigé pendant la suite (« sans effet » trop absolu ; conseil 3e-4 écrit avant d'être mesuré) → suite arrêtée et relancée (+15 min, machine chargée) : mesurer tous les chiffres d'un texte avant de l'écrire dans microrans/. Ce qui a servi : historiques enregistrés le 17 réutilisés (6 variantes du critère en secondes) |
| 2026-12-23 | Sprint S1d : éventail du bord de fuite (C36) | non estimé (trouvé en cours de sprint) | 22/12 ≈ 23:30 → commit 23/12 ≈ 01:25 (≈ 40 calculs de profils ; 2 suites) | 5 | — | explication fausse du lot 30 (références choisies pour coller au résultat, une seule famille de maillage) → toujours un arbitre d'une autre famille avant d'« expliquer » un écart |
| 2026-12-23 | Sprint S7b : C37, puis C38 à C41 | non estimé | 23/12 ≈ 01:30 → ≈ 05:40 (≈ 4 h ; 8 suites dont 6 arrêtées ou refaites) | 20 | C26 (la veille) : couplé + SA divergent en maillage en C (C38), vu en remesurant ; versions intermédiaires de C37 et C38 : k-ω divergent, vu avant la poussée | (1) correction appliquée partout d'abord, dégradant les profils : vu seulement en remesurant tous les chiffres publiés → pour tout changement d'opérateur, remesurer d'abord les profils O / C (10 s chacun) ; (2) un banc de 11 cas turbulents aurait montré C38 et C40 dès C26 → le lancer avant toute poussée qui touche solver.py ou fvm.py |
| 2026-12-23 | Sprint, audit 4 : C42 à C51 (c18 à c21) | non estimé | 23/12 ≈ 05:40 → ≈ 08:10 (≈ 2 h 30 ; 5 suites dont 3 refaites, 3 bancs) | 38 | C37 (le matin même) : flux de chaleur affiché faux sur triangles à flux imposé (C50), vu en relisant tous les flux de paroi | une correction qui change une valeur au bord : relire chaque lecteur de cette valeur (`grep boundary_`), pas seulement l'équation |
| 2026-12-23 | Sprint, audit 4 : C52, C53 (c22) | non estimé | 23/12 ≈ 07:55 → ≈ 08:40 (≈ 45 min, en même temps que la poussée de C51 et le début de C54) | 3 | campagne compressible écrite avec deux cas mal posés, refaits ; suite lancée une fois sans l'environnement | valider une campagne nouvelle sur un cas bien posé avant de lire ses chiffres |
| 2026-12-23 | Sprint, audit 4 : C54 (c23, instationnaire) | non estimé | 23/12 ≈ 08:40 → ≈ 10:15 (≈ 1 h 35 ; 2 suites, 1 banc, 9 cylindres) | 11 | — | 1re version instable en Crank-Nicolson, invisible dans les tests courts : tout changement d'un schéma en temps passe d'abord par le cylindre Re 100 jusqu'à t = 25 (30 s), par schéma |
| 2026-12-23 | Sprint : C55 à C58 (précision, turbulence non orthogonale, révision, solveur linéaire de k, ω, ε) | non estimé | 23/12 ≈ 10:15 → ≈ 14:30 (≈ 4 h 15 ; 5 suites dont 3 refaites, 4 bancs dont 2 arrêtés, ≈ 60 calculs de profils) | 17 | C40 (le matin même) : diffusion tronquée, ordre 0.2 (C56) ; première version de C56 : k-ω bloqué à 128 mailles ; deuxième : k-ε divergent, vus au banc et par la suite, jamais publiées | deux correctifs de suite ont déplacé le défaut au lieu de le supprimer : la cause (tolérance du solveur linéaire) était en amont. Dès le 2e correctif qui échoue ailleurs, comparer chaque étape de l'itération à sa solution exacte |
| 2026-12-23 | Sprint : C59 (champ lointain d'un corps isolé, 2D et extrudé, incompressible et compressible) | non estimé | 23/12 ≈ 11:30 → ≈ 15:30 (≈ 4 h, en parallèle de C58 ; 3 suites, 1 banc, ≈ 70 calculs) | 1 (C59) | CI rouge (sympy absent, dû à C56) annoncée verte à tort ; corrigé dans la foulée |
| 2026-12-23 | Sprint : C60 (points de maillage sur un corps, profil lu dans un fichier) | non estimé | 23/12 ≈ 16:20 → ≈ 18:15 (≈ 2 h ; 2 suites, 1 banc, ≈ 120 calculs) | 1 (C60, présent depuis l'import de contours) | — |
| 2026-12-23 | Sprint : C61 (instationnaire implicite instable, régression de C55) | non estimé | 23/12 ≈ 18:20 → ≈ 21:15 (≈ 3 h ; 2 suites, 2 bancs, ≈ 200 calculs) | 1 (C61, dû à C55, non vu par la suite ni par le banc) | — |
| 2026-12-26 | C62 (compressible : faibles Mach, champ lointain, corps épais) | non estimé | 23/12 ≈ 21:15 → 22:45, puis 24/12 16:49 → 17:08 et 26/12 (≈ 4 h de travail, 1 suite) | 17 | — | correctif figé trop tôt deux fois (z = M, détecteur par face) : tableaux refaits 3 fois → mesurer les réglages « secondaires » de la doc (sans limiteur, K = 0.05) avant de figer |
| 2026-12-26 | T1 : repère tournant laminaire, C63 (schémas explicites) | non estimé | 26/12 ≈ 12:30 → ≈ 13:40 (4 suites dont 2 arrêtées et 1 avec 11 échecs, 2 bancs) | 36 | — | nom de fonction ou signature interne changés sans `grep` dans tests/, tools/ et gui/ : 2 suites perdues → chercher d'abord tous les usages, tests et campagnes compris. Ce qui a servi : exiger de chaque schéma en temps qu'il rejoigne le stationnaire (a trouvé C63) |
| 2026-12-26 | T2 : canal et conduite tournants, laminaires et turbulents ; C64, U22 | non estimé | 26/12 ≈ 13:45 → 16:07 (2 suites, 4 bancs) | 11 nouveaux ou élargis | — | SIMPLEC (3D) essayé en dernier ; deux chiffres annoncés trop tôt à l'utilisateur, corrigés |
| 2026-12-26 | T3 : thermique et flottabilité centrifuge ; C65 | non estimé | 26/12 ≈ 16:10 → ≈ 17:35 (1 suite, 2 bancs) | 16 | — | un essai de croissance d'instabilité jugé « non convergé » pendant une heure : la perturbation était sous la tolérance du solveur → vérifier l'amplitude et la tolérance avant d'accuser le schéma. « Convergé » affiché par un script alors que le débit visé n'était pas atteint : un script de réglage doit contrôler sa cible |
| 2026-12-26 | T4 trou radial tournant 3D (U23) | non estimé | 26/12 17:35 → 20:15 (1 suite, 2 bancs ; l'essentiel en calculs de validation) | 7 | — | cause d'une non-convergence écrite dans la doc avant l'essai qui la contredisait (réglage de l'algorithme, pas l'écoulement) ; exemple changé 3 fois après les calculs de référence, à refaire à chaque fois → figer l'exemple (y⁺, avertissements, figures regardées) AVANT de lancer les maillages fins ; avant d'accuser l'écoulement, comparer deux algorithmes |
| 2026-12-26 | T5 temps et mémoire du trou tournant ; C66 trouvé, pas corrigé | non estimé | 26/12 20:15 → ≈ 21:40 (mesures 30 min, machine libre ; pas de changement dans microrans/) | 0 | — | calcul ×2 muet attendu une heure alors qu'il tournait en rond → tout calcul de plus de 10 min écrit son historique (tools : `callback`) ; détour par C66 pendant l'attente : prototype jugé « bon » sur y⁺ ≤ 1.4 seulement, faux au-dessus → essayer un schéma de paroi de y⁺ 0.1 à 10 avant de l'intégrer |
| 2026-12-27 | T6 chaleur turbulente en rotation contre mesures NASA et DNS | non estimé | 27/12 07:55 → ≈ 10:35 (calculs 3D surtout ; 1 suite) | 0 | — | dernière itération d'un calcul qui oscille prise pour un résultat ; numéro de rapport écrit de mémoire
| 2026-12-28 | C66 ω à la paroi (« Corriger la chaleur ») | non estimé | 28/12 08:28 → ≈ 13:10 (6 suites, 5 bancs ; un tiers du temps à refaire les tableaux publiés) | 7 | 9e92c15 : CI rouge (arrondi de `g ** 3` sans AVX-512), corrigé dans l'heure | voir rétro ci-dessous |
| 2026-12-29 | C69 k-ε près des parois (agent `keps`) | non estimé | agent : 28/12 19:10 → 20:50, puis 29/12 10:50 → 10:56 ; relecture et intégration : 10:56 → 11:20 | 1 (intégration) | — | cinq agents à la fois ont épuisé la limite de tokens de 5 h en 1 h 40 → deux à la fois, consigne courte |
| 2026-12-29 | C67 Prandtl turbulent variable (agent `prandtl`) | non estimé | agent : 28/12 19:10 → 20:50, puis 29/12 10:50 → 11:39 ; relecture et intégration : 11:40 → 12:05 | 1 (intégration) | — | deux révisions intégrées dans le désordre (C69 avant C67) : le numéro ne distingue plus les résultats pendant quelques heures → numéroter à l'intégration, pas au lancement |
| 2026-12-29 | C70 convergence sans réglage caché (agent `robustesse`) | non estimé | agent : 28/12 19:10 → 20:50, puis 29/12 10:50 → 12:20 ; relecture et intégration : 12:20 → 13:00 | 1 (intégration) | — | l'agent a changé l'exemple, donc ses chiffres publiés : la fusion de trois lots les change encore → relancer l'exemple après chaque fusion et corriger la doc avant le commit |
| 2026-12-29 | C71 canal 1D, seuils y⁺, triangles aplatis (agent `un_d`) | non estimé | agent : 28/12 19:10 → 20:50, puis 29/12 10:50 → 12:35 ; relecture et intégration : 12:50 → 13:35 | 1 (régression de C66) | — | C66 validé sur quadrilatères seulement alors qu'il touchait tous les maillages → tout changement près d'une paroi se mesure aussi sur triangles aplatis et à y⁺ 3 ; mesurer par le chemin de l'utilisateur (`build_solver`), pas par `Solver2D` direct |
| 2026-12-29 | C68 chaleur en rotation (agent `rotation`) | non estimé | agent : 28/12 19:10 → 20:50, puis 29/12 12:20 → 13:30 ; relecture et intégration : 13:35 → 14:05 | 0 (comparaison trompeuse) | — | T6 avait conclu « erreur du modèle » en comparant un calcul 1D à une DNS 3D → avant d'accuser un modèle, vérifier que le calcul peut contenir ce que la référence contient |
| 2026-12-29 | C72 mailles de la chambre du trou | non estimé | 16:16 → 18:35, en parallèle du suivant (calculs 3D : 5 min à 40 min chacun) | 0 | — | l'accord de l'exemple avec le maillage fin, en rotation, était une compensation → un accord se vérifie en affinant aussi une direction à la fois |
| 2026-12-29 | U24 assistant intégré, C73 départ au repos | non estimé | 16:16 → 18:35 | 1 (constat faux écrit dans l'assistant, retiré avant publication) | — | « l'hybride diverge » : cas d'essai écrit à la main, différent des exemples par une ligne ; trois hypothèses testées avant de regarder OÙ la divergence commence → d'abord comparer le cas à un exemple qui marche, puis imprimer la maille où le champ est maximal |

## Indicateur du jalon A : résultats faux silencieux trouvés par audit

Définition : le calcul ou l'affichage se termine normalement, sans message, et le résultat
est faux ou trompeur. Les plantages et les messages obscurs ne comptent pas. Jalon A
atteint quand un audit complet en trouve 0. Les audits n'ont pas eu la même profondeur :
la tendance est indicative.

| Audit | Nombre | Points |
|---|---|---|
| 1 (avant D4) | 8 | C1, C4, C5, C6, C7, C8, C9, C10 |
| 2 | 3 | C13, U14, U17 |
| 2 approfondi | 2 (+1 limite) | C15, C21 ; limite : C17 (reprise annoncée exacte, ne l'était pas) |
| 3, partie 1 (2026-10-13) | 3 | C24 (solution convergée dépendant de `pseudo_cfl` : C_d +0.75 % ; `relax_U` : déjà écrit au README, mais pas l'effet de pseudo_cfl, expliqué à tort) ; figures : L8 (sondes tracées sous « résidu normalisé »), L9 (bruit 1e-15 tracé à pleine échelle dans les profils, comme U17). Partie 2 à faire |
| Sprint, avant l'audit 4 (22 et 23 décembre) | au moins 6 | C30 (compressible « convergé » à tort), C33 (hybride, C_d +49 %), C35 (loin de l'origine), C36 (profils en O, C_l +16 % à Re 100), C37 (triangles, hybride), C39 (k-ε laminaire). Tous antérieurs à l'audit 3, qui ne les avait pas vus : il comparait à des références et à lui-même, pas à une autre famille de maillage ni au même cas dans d'autres unités |
| 4, campagnes c18 à c23 (23 décembre, en cours) | 10 | C41 (unité de vitesse), C43 (état amont compressible), C45 (couple −36 %), C46 (swirl non newtonien, couple × 480), C47 (chaleur ÷ 3.5 en loi de paroi ; limite écrite, sans message), C49 (0.27 %), C50 (ordre 1 en maillage oblique ; flux affiché), C52 (masse, 0.2 %), C53 (q des parois mobiles), C54 (instationnaire dépendant de Δt : 0.9 à 5 % sur maillage grossier) |

Trouvés hors audit, en travaillant : 2026-10-07 (F3, en mesurant P2) figure de convergence
de la cavité illisible depuis toujours (résidu nul tracé à 1e-300 : axe sur 330 décades),
interface et ligne de commande. Affichage trompeur sans message : l'audit 3 doit regarder
les figures produites, pas seulement les chiffres. 2026-10-09 (lot GCI) : validation du
README trompeuse (pas un résultat du code) : « C_d 2.037 contre 2.045, écart 0.6 % » tenait
au rayon du domaine (R = 20 : 2.080 ; R = 80 : 2.019) → l'audit 3 doit aussi vérifier que
chaque accord de validation publié résiste au maillage et à la taille du domaine.
2026-10-10 (maillage en C) : avec `pseudo_cfl = 20`, « Convergé » (arrêt sur `monitor_tol`)
alors que les résidus ne descendent plus ; C_d à 0.7 % du calcul convergé sans pseudo_cfl
(NACA 0012, O-grid). Candidat « convergence annoncée trompeuse » pour l'audit 3. 2026-10-15 (G1 partie 2) :
figure de la polaire du README avec C_m de signe opposé au code depuis le 30 septembre
(convention changée, figure non refaite) ; ligne Ra = 1e6 de de Vahl Davis non reproductible
(0.11 %, réglages inconnus) ; mesure du sillage proche non reproductible (méthode non
écrite) : documentation trompeuse ou invérifiable, corrigée. 2026-10-16 (limiteur) : C25, balayage
par continuation annoncé « convergé » avec C_d jusqu'à 1.9 % d'erreur d'itération à
`tol = 1e-5` (masqué en partie par le plateau des résidus jusque-là). Corrigé le 2026-10-17 ; cause
réelle : le critère sur les résidus (même erreur au départ du repos), pas la continuation.
2026-12-26 (T1) : C63, schémas explicites faux près des parois dès qu'une force leur est normale (présent depuis
l'origine ; aucun des quatre audits ne l'avait vu : aucun cas explicite n'était comparé à son stationnaire).
2026-12-26 (T3) : C65, repère tournant sur triangles : vitesse fausse de 0.5 à 50 % sans message (publié le jour même).
2026-12-28 : C66, k-ω, SST et transition sur parois résolues : frottement −5 à −11 %, chaleur −2 à −5 % sans message (présent depuis le début) ; trouvé par une étude de maillage, pas par un audit.

## Campagnes de non-régression (tools/audit) : dernier relevé

Relancer le lundi (ou après 7 jours) ; écart avec la ligne ci-dessous = régression à
expliquer avant le lot. Sorties en dehors du dépôt (scratchpad), seulement le verdict ici.

| Campagne | Date | Résultat |
|---|---|---|
| c1, c6, c7 | 2026-12-23 | c1 26 / 26 ; c6 : seuls des chemins de fichiers diffèrent ; c7 : 0 différence, couplé compris (C42), Sod non découpable |
| c8 2D = 3D une couche (mené à convergence, SIMPLEC) | 2026-12-23 | plaque SA 3.5e-7, loi de paroi 8.3e-7, T3A 2.2e-4 (C_l, quasi nul) ; convection naturelle : écart relatif sur une vitesse moyenne nulle |
| c19 clés sans effet (nouvelle) | 2026-12-23 | 15 cas, chaque clé : C43, C44 ; restent muets des réglages numériques de modes non utilisés |
| c20 bilans globaux (nouvelle) | 2026-12-23 | 24 exemples : C49 ; détail docs/audit_utilisateur.md, Audit 4 |
| c21 solutions manufacturées (nouvelle) | 2026-12-23 | 7 physiques × 4 maillages : C50, C51 ; vitesse d'ordre 1.8 à 2.5 après corrections |
| c22 manufacturées compressibles (nouvelle) | 2026-12-23 | 7 cas × 4 maillages : C52, C53 ; ordre 1.3 à 2.1 après corrections |
| c23 ordre en temps et état final (nouvelle) | 2026-12-23 | 6 schémas, 4 physiques : C54 ; dérive ≤ 2e-9, BDF2 d'ordre 1.7 à 2.4 |
| c1 exemples en ligne de commande | 2026-10-19 (lundi) | 25 / 25 (code 0, convergés, sans valeur non définie ni avertissement ; polaire 448 s ; mémoire max 1 151 Mo, mesh_naca_multi) |
| c6 interface = ligne de commande | 2026-10-19 (lundi) | 22 exemples identiques, écarts seulement sur des chemins de fichiers, Sod ignoré (c8 lancée après c6) |
| c7 reprise exacte | 2026-10-19 (lundi) | 18 / 18 au bit près, Sod non découpable |
| c1 exemples en ligne de commande | 2026-10-12 (lundi) | 25 / 25 |
| c6 interface = ligne de commande | 2026-10-12 (lundi) | 22 exemples identiques au bit près hors chemins de fichiers, Sod ignoré (c8 lancée après c1 et c6 : pas de faux écart) |
| c7 reprise exacte | 2026-10-12 (lundi) | 18 / 18 au bit près, Sod non découpable |
| c8 2D = 3D une couche | 2026-10-19 (lundi) | comme le 12 : à 20 it, écarts relatifs sur des grandeurs nulles ; mené à 4 000 it (tol 1e-30), 4 cas : C_d ≤ 4e-6, C_m ≤ 1.0e-5 (9e-6 le 12), plaques SA 3.5e-7, lois de paroi 8.3e-7 ; C_l de T3A (−1.33e-3) 2.2e-4 relatif = 2.9e-7 absolu ; vitesse moyenne de la convection nulle (1e-14) |
| c8 2D = 3D une couche | 2026-10-12 (lundi) | identique au 2026-10-11 : convergé (4 000 it, 4 cas) C_d ≤ 4e-6, C_m ≤ 9e-6 ; à 20 it, écarts relatifs trompeurs sur des grandeurs nulles |
| c3b / c3c clés numériques (texte, −1) | 2026-10-13 (audit 3) | 92 / 92 et 24 / 24 refusés clairement avant le calcul (comme le 2026-10-06) |
| c2, c3, c4, c9, c9b, c10, c12, c13, c14, c16 | 2026-10-13 (audit 3) | pas de régression ; détail : docs/audit_utilisateur.md, Audit 3 |
| c17 convergence annoncée | 2026-10-17 (C25, 643462f) | 21 exemples convergés (résidus), efforts stables à ≤ 5.8e-5 après prolongation (compressible, hors garde-fou ; incompressibles ≤ 4.5e-5 ; sphère 4.6e-4 → 6.2e-8) ; paroi adiabatique de la convection : bruit (1.7e-6 contre 1 365) |
| c17 convergence annoncée (nouvelle) | 2026-10-13 | 21 exemples convergés, efforts stables à ≤ 4.6e-4 après prolongation ; variante pseudo_cfl = 20 : C24 |
| c11 Ctrl-C | 2026-10-13 (audit 3) | 3 / 3 : arrêt 0.2 à 1.7 s, fichiers écrits, reprise acceptée |
| c15 arrêts et durée de l'interface | 2026-10-13 (audit 3, machine partagée avec c17) | arrêt maillage 0.3 s, calcul 2.8 s (reprise exacte), balayage 1.0 s ; cavité interface 8.4 s / ligne de commande 8.6 s ; mémoire 343 → 335 Mo ; proche du relevé précédent (ligne suivante) |
| c15 (relevé du 2026-10-07) | 2026-10-07 (F3) | arrêt maillage 0.5 s après la demande (audit 2 : 21.8 s) ; cavité interface 9.8 s / ligne de commande 9.4 s (audit 2 : 10.2 / 4.9) ; arrêt calcul 4.4 s (2.4 s ; machine ≈ 2 fois plus lente ce jour : ligne de commande 9.4 s contre 4.9) ; balayage 1.2 s ; mémoire stable (347 → 340 Mo) |

## Changements de méthode (rétrospectives) et effet constaté

- 2026-10-05 : outils `tools/dev` (suite sur copie, echoue_avant, ab egalite / temps, ci,
  avant_push), hook avant poussée, hook de fin de tour (travail non poussé), état de la CI
  au démarrage, skill `lot`. Effet constaté au lot F2 (2026-10-06) : preuve des 12 tests en
  un appel (avant : un `git stash` par test) ; comparaisons avant / après sur 5 exemples
  sans script à écrire ; état de la CI lu au démarrage. Pas encore d'erreur évitée par le
  hook avant poussée.
- 2026-10-06 (rétro F2) : heure de fin écrite de tête (04:48, réel 04:12) → la procédure
  (skill `lot`, § 5) impose de lire les heures (git log, date -u). Effet constaté au lot F3 (2026-10-07) : heures lues (date -u) à chaque étape.
- 2026-10-07 (rétro F3) : suite complète lancée sur un arbre provisoire (à refaire) puis
  échec d'un ancien test qui figeait l'en-tête de wall_*.csv (vu après 10 min) : ≈ 20 min
  de suites en trop → skill `lot` § 3.1 : suite une fois le code fini ; format de sortie
  changé → `grep` de l'ancien texte dans tests/ avant. Preuves faibles évitées : import des
  modules nouveaux en fin de test (§ 2.2). Effet constaté au lot F4 (2026-10-08) : `grep` des anciens textes avant la suite
  (rien à corriger), une seule suite ; 5 preuves fortes sur 5 du premier coup.
- 2026-10-08 (rétro F4) : durée du README remesurée (30 min en arrière-plan, lancée tôt :
  bien) puis A/B raccourci (t_end = 10) contre la révision de l'ancienne mesure pour
  séparer code et machine (10 min) : variation de ×1.7 le même code → CLAUDE.md : durées
  publiées en fourchette de mesures datées ; écart inattendu → A/B raccourci d'abord.
- 2026-10-09 (rétro GCI) : étude complète lancée 3 fois (≈ 5 min chacune) : tol 1e-11
  jamais atteinte en 3D, puis ordre de la conduite faux (r calculé en 3D alors que seuls
  y, z étaient raffinés) vu seulement à la fin → skill `lot` § 2.4 : une étude longue
  passe d'abord par le cas à solution exacte sur petits maillages. Effet constaté au lot
  maillage en C (2026-10-10) : étude essayée d'abord sur le niveau 0 (1 min), chaîne bonne.
- 2026-10-10 (rétro maillage en C) : étude O / C lancée avant d'avoir mesuré l'erreur
  d'itération ; découverte ensuite (pseudo_cfl : 0.7 %, plus que la bande GCI) → chiffres de
  GCI non publiables, 25 min de calcul pour des tendances seulement → skill § 2.4 : erreur
  d'itération mesurée avant une étude de maillage. Suite lancée puis un test ajouté (règle
  § 3.1 déjà écrite, pas suivie) : suite relancée, 4 min perdues.
- 2026-10-11 (rétro maillage en C 2) : la veille, « le résidu plafonne, oscillation » écrit
  au README sur la foi d'une différence de champs sur 50 itérations ; l'historique complet
  (10 000 it) montrait une décroissance régulière → corrigé. Règle : un diagnostic de
  convergence se fait sur l'historique entier, pas sur un instantané. Erreur d'itération
  mesurée avant l'étude de domaine (règle du 2026-10-10 appliquée : chiffres publiables du
  premier coup).
- 2026-10-17 (rétro C25) : critère d'arrêt validé sur historiques puis contredit par le calcul
  réel (extremum à 12°) → skill § 2.3 : confirmer un critère par le balayage réel complet.
  `ci.py attendre --executables` relancé après un redémarrage de la session : construction
  en double (5 min de CI pour rien) → il suit désormais une construction existante du commit
  (`--relancer` pour en forcer une). Effet à constater au prochain redémarrage.
- 2026-10-18 (rétro G2) : skill § 3.1 (textes de microrans/ avant la suite) et § 2.3 (un script de comparaison reproduit d'abord le défaut connu). Effet à constater.
- 2026-10-19 (rétro monitor_tol) : `.gitignore` des fichiers temporaires de c8 ; règle : mesurer tous les chiffres d'un texte avant de l'écrire dans microrans/ (sinon suite à refaire). Effet de la rétro du 18 (§ 3.1, docstrings avant la suite) : appliquée au départ (docstring de case.py faite avant la suite), mais un texte corrigé après a quand même relancé la suite.
- 2026-12-23 (rétro C61) : C55 poussé avec 733 tests verts et 20 / 20 au banc, alors que l'instationnaire implicite était faux. Aucun contrôle ne comparait un calcul en temps à son état stationnaire → `banc_instationnaire.py`, skill § 2.3. Règle : pour chaque mode du solveur, un contrôle dont la réponse est connue sur un maillage de paroi réel (étiré), pas seulement sur des carrés.
- 2026-12-26 (rétro C62) : deux défauts du correctif vus seulement en refaisant les tableaux de la doc (décalage de C_l qui ne diminue pas ; cas sans limiteur qui ne converge plus). Règle : avant de figer un schéma, refaire **tous** les tableaux publiés qu'il touche sur le maillage moyen, pas seulement le cas visé.
- 2026-12-26 (rétro T2) : validation turbulente faite d'abord avec le couplé 2D ; l'échec de SIMPLEC, seul algorithme en 3D, vu en dernier → règle : valider d'abord avec l'algorithme du cas visé (ici 3D). « Tous convergent » annoncé sur 3 cas : annoncer seulement après la matrice complète (modèles × algorithmes × maillages).
- 2026-12-27 (rétro T6) : à Ωd/V = 0.475, « NON convergé » était affiché, mais la valeur de la dernière itération est allée dans le tableau ; l'historique montrait ± 10 %. Règle : une valeur d'un calcul non convergé n'est publiée qu'après lecture de son historique ; si elle oscille, calcul en temps et moyenne. Tout lien ou numéro de document cité est ouvert avant d'être écrit.
- 2026-12-28 (rétro C66) : (1) trois accords publiés avec des mesures (canal chauffé, tuyau, conduit NASA) tenaient à une erreur de maillage qui compensait celle du modèle → règle : pas d'accord avec une mesure publié sans un maillage deux fois plus fin à côté. (2) « Nouveau code moins bon » (transition) conclu d'abord sur un maillage non convergé au bord d'attaque → comparer deux schémas à leur limite, pas à maillage égal. (3) Test « identique au bit près » vert ici, rouge en CI : pour un tel test, le lancer aussi sans AVX-512 (`CLAUDE.md`, pièges). (4) Un script de comparaison importait le code courant au lieu de l'ancien → afficher `microrans.__file__` en tête de toute comparaison.
