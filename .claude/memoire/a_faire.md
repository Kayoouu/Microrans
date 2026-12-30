# Liste de travail (ordre = priorité ; mise à jour le 2026-12-29 ; allégée ce jour-là, texte complet d'avant : `git show e3ebcaa:.claude/memoire/a_faire.md`)

Méthode : mesurer d'abord, changer, mesurer côte à côte, tests, docs, commit, CI verte, mémoire, compte rendu. Une tâche à la fois. Tâche
impossible ou inutile (mesure à l'appui) : l'écrire dans le journal et passer à la suivante.

## PRIORITÉ de l'utilisateur (2026-12-26) : trou radial tournant

Textuel : « Nouvelle priorité : simuler sur mon PC un trou radial tournant (thermique, fluide, force centrifuge, Coriolis). […] Je t'autorise à
élargir le périmètre du projet pour ça. Dis-moi clairement ce qui n'est pas validé. » T0 à T6 faits. Puis (28 décembre) : « Corrige tout et
continue, utilise plusieurs agents » ; (29) « reprend les mais fais attention au token » → deux agents à la fois, consignes courtes.

1. [x] **Exécutables** reconstruits avec C67 à C73 et l'assistant (29 décembre, liens dans `etat.md`).
2. [x] Contrôle d'ensemble des cinq lots : conduit de la NASA et durées de `docs/repere_tournant.md` § 5, faits le 29 décembre.
3. [ ] Paroi opposée du conduit de la NASA (la plus chaude, la plus importante pour une pièce) : fausse de 17 à 62 %. **Écartés par mesure** : arrêt trop tôt
       (1 500 it = 500 it), `buoyancy_production` (n'aide qu'à 4.7 d), Prandtl turbulent, EARSM en canal. Restent : le coude en aval, le modèle à une viscosité.
       Résultat négatif possible.
4. [x] C72 (perte de charge du trou), C73 (départ au repos), assistant de l'interface (U24) : faits le 29 décembre.
5. [ ] Restes de C71 : SST + γ sur triangles aplatis (débit +42 %, non convergé) ; tétraèdres non mesurés ; k-ε en Python sans départ SST ;
       cylindre multi-blocs encore d'avant C55 dans le README.
6. [ ] S10 (e) cylindre Re = 100 : convergence en maillage et en taille de domaine (README § 8, point 7).
7. [ ] Divers : `docs/schemas_temps.md` et durées du README § 5.1 et 5.5 à remesurer, machine calme ; maillage en O 256 × 64 à 80 : pas convergé en 600 à
       800 it (avant C60, à revoir) ; compressible NACA M 0.7, α = 4° : pas convergé en 1 000 it.

Copies de secours du 28 décembre sur GitHub (`claude/sauvegarde-c67-prandtl` à `-c71-solveur-1d`) : lots intégrés (vérifié le 29 décembre : aucun
fichier absent de la branche principale), **à supprimer par l'utilisateur** : accord donné
le 30 décembre, mais la suppression de branche est refusée (403) depuis cet environnement, comme les tags. Ne pas contourner, ne plus le proposer.

Environnement d'un conteneur neuf : `apt-get update && apt-get install -y libegl1 libgl1 libglu1-mesa libxkbcommon0 libdbus-1-3 libfontconfig1` puis
`uv venv --python /usr/bin/python3.12 <scratchpad>/venv` et `uv pip install --python <venv>/bin/python numpy scipy matplotlib pyamg pytest PySide6 numba`.

## À faire ensuite, par jalons (ordre accepté par l'utilisateur le 2026-10-05 : A, puis B ; C non visé)

### Jalon A — 2D académique crédible (≈ 9 à 16 lots ; visé fin octobre à mi-novembre 2026)

Usages : TP, projets d'étudiants, études paramétriques 2D laminaire / RANS sur cas
classiques. **Atteint quand** : un audit complet ne trouve plus aucun résultat faux
silencieux, l'étude GCI (faite le 2026-10-09) et le maillage en C (fait du 10 au 12
octobre ; O et C réconciliés le 23 décembre, C36 ; NASA TMR : hôtes refusés par le réseau) sont
faits. Côté
utilisateur (je ne peux pas le faire) : publier une release, faire essayer l'exécutable
Windows par un humain sur un vrai PC (jamais fait : la CI vérifie seulement qu'il démarre).

1. **Audit 3, partie 2** : chaque accord de validation du README face au maillage et à la
   taille du domaine (cylindre et NACA déjà trouvés ; après G1, les chiffres ayant bougé) ;
   figures restantes (pression, vorticité, ν_t, maillages) ; interface (figures de la page
   Résultats). Convergence apparente trompeuse (C_l de l'O-grid, ordre apparent 5.8) à
   relire. Pseudo-temps (`pseudo_cfl`) sur maillage non orthogonal : lent sans
   limiteur (NACA 2 063 → > 3 000 it), lent aussi avec (résidus U_y 1e-4) : à comprendre ;
   étude O / C (naca_o_c.py, ψ = 0.5 fixé) à refaire sans pseudo_cfl (le README § 8.6 cite
   encore ses chiffres, dont « ordre apparent 5.8 » en O). `monitor_tol` : fait le 19
   (mesuré, pas de défaut d'extremum, documenté). Compressible : pas de garde-fou sur
   l'arrêt par les résidus, et son monitor_tol (autre critère) n'est pas mesuré. Puis audit 4 : le jalon A est atteint quand un audit complet trouve 0 résultat
   faux silencieux.

### Jalon B — 3D académique, petite géométrie (≈ 1.5 à 3 mois de plus ; janvier–février 2027)

Périmètre : incompressible RANS, jusqu'à ~10⁶ cellules, maillage fait dans Gmsh. Limite
mesurée : 10⁶ cellules = 8.5 à 14 s / itération, ~3 Go → un stationnaire prend des heures.

7. ~~Import de maillage 3D (Gmsh .msh)~~ : fait le 2026-12-23. Reste possible : périodicité
   lue dans le fichier, paroi mince interne, ordre 2, MSH 4.0 ; turbulence sur tétraèdres à
   comparer à une référence (avec le point 8).
8. **Cas 3D turbulent comparé à des données publiées** (vérifier d'abord que les données
   sont accessibles depuis l'environnement).
9. **Un calcul sur plusieurs cœurs.** Numba multi-fil mesuré plus lent avant P1 : refaire
   la mesure ; mesurer où part le temps (AMG pyamg mono-fil, assemblage) avant de choisir.
   Si pas de gain mesuré : l'écrire et s'arrêter. Ne rien promettre sans mesure.
10. **Compressible turbulent** : seulement si l'utilisateur le demande (5 à 10 lots).

### Jalon C — pré-industriel : non visé

Pas atteignable avec l'architecture actuelle : 10⁷ cellules ≈ 30 Go et 1.5 à 2 min /
itération (extrapolé, non mesuré) ; pas de mailleur 3D à couches prismatiques ni d'import
de CAO ; la confiance demande une validation par d'autres. MPI / cœur compilé = changement
d'architecture : décision de l'utilisateur, ne pas commencer seul. Position recommandée :
pré-dimensionnement et enseignement ; OpenFOAM ou SU2 pour les décisions.

## Plus tard (feuille de route du README § 9, non prioritaire)

Transition avec gradient de pression (T3C), corrections de courbure / rotation, loi de paroi
thermique, k-ε haut-Reynolds, compressible turbulent et axisymétrique, couplé avec énergie et
turbulence, viscoélasticité.

## Petits travaux

- Seuil du limiteur compressible par défaut (`venkat_k` 0.05) : remesurer Sod, rampe M = 2,
  plaque avec 0.1 et 0.3 ; changer le défaut seulement si ces cas restent bons (lot #30 :
  0.05 donne deux solutions stationnaires et biaise C_l sur le NACA).
- Balayage d'une clé `bodies.0.radius` : refusé clairement depuis F1 (« clé impossible à
  modifier ») ; à rendre possible si un besoin apparaît.
- Ctrl-C sous Windows (C19) : non vérifié (test ignoré sous win32) ; à essayer avec
  l'exécutable si l'occasion se présente.
- Audit 2, observations : `mesh_naca_multi` 14 233 triangles → pic 1.2 Go (cause à
  mesurer) ; pas de garde mémoire en ligne de commande pour un très gros maillage 3D ;
  `microrans mesh` écrit toujours dans results/mesh.
- Après F3 : la page Résultats de l'interface ne lit pas `[output] slice_axis` /
  `slice_value` (plan des figures en ligne de commande) ; un plan hors du domaine n'est
  signalé qu'après le calcul (figures omises, ATTENTION), pas avant.
- Cavité Re = 100 : u min converge vers −0.21395 ± 1e-4, à 1.4 % de Ghia (−0.21090) ;
  pas de référence plus fine vérifiée depuis l'environnement (recherche du 2026-10-09).
- Campagnes : c8 écrit des `_audit_*.toml` temporaires dans microrans/examples ; ne pas
  lancer c1 / c6 en même temps que c8 (c6 les a ramassés le 2026-10-11). Scripts à
  corriger (faux constats du 2026-10-13) : c2 ajoute `max_steps` (clé inconnue) et change
  `case_path` sans copier le contour de mesh_naca_multi ; c4 `box_depuis_cylindre` passe
  par `set_combo` (signaux bloqués) ; c14 limite à 900 s (RK3 du cylindre : 16 à 30 min).
- Après convergence, itérations 4 à 10 fois plus chères (résidus à l'arrondi ; plaque
  compressible, cavité cubique ; mesuré sur machine partagée) : remesurer seul, puis voir
  les tolérances des solveurs linéaires.
- NASA TMR (profils, plaque plane) : à faire si l'utilisateur autorise
  turbmodels.larc.nasa.gov (refusé du 10 au 12 octobre 2026).


## Décisions qui appartiennent à l'utilisateur (ne pas trancher seul)

- Rust ou C / C++ : mesuré, pas de réécriture utile (interpréteur 3 à 10 %) ; un noyau compilé d'essai en 3D reste possible, sur demande.
- Publier une release (tag refusé depuis l'environnement).
- Changer de langage / d'architecture (dont MPI ou cœur compilé, jalon C), supprimer une
  fonction, nouvelle dépendance lourde.
- Compressible turbulent (jalon B, point 10) : seulement sur demande.
- Jalon A, côté utilisateur : release, essai de l'exécutable Windows sur un vrai PC.
