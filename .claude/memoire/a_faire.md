# Liste de travail (ordre = priorité ; mise à jour le 2026-12-28 ; jalons A, B, C)

Méthode pour chaque tâche : mesurer d'abord (profil, chiffres de départ), changer, mesurer
côte à côte dans les mêmes conditions, tests, docs (README, chiffres), commit, CI verte,
mémoire à jour, compte rendu. Une tâche à la fois. Si une tâche s'avère impossible ou
inutile (mesure à l'appui), l'écrire dans le journal et passer à la suivante.

## PRIORITÉ de l'utilisateur (2026-12-26) : trou radial tournant

Pause levée le 26 décembre (« Go »), puis, textuel : « Nouvelle priorité : simuler sur mon PC un trou
radial tournant (thermique, fluide, force centrifuge, Coriolis). Termine C62 proprement, puis ajoute dans
l'ordre, en validant chaque étape avant la suivante : […] Je t'autorise à élargir le périmètre du projet
pour ça. Dis-moi clairement ce qui n'est pas validé. »

- [x] T0 C62 : fait le 26 décembre. NACA M 0.8 en C 384 × 128 : deux solutions convergées (C_l 0.346 et 0.355),
      documenté ; cylindre M = 3 sur 64 × 32 : résidus à 1e-5, documenté.
- [x] T1 Repère tournant en 2D et 3D (centrifuge et Coriolis), vérifié sur la rotation solide et la couche
      d'Ekman : fait le 26 décembre (C63). Reste : conduite carrée à Ω D / U ≈ 35 non convergée en 1 500 it.
- [x] T2 Canal ou conduite en rotation, laminaire puis turbulent, avec une correction de rotation du modèle
      de turbulence : fait le 26 décembre (C64). Reste : SST à 2Ωh/U ≥ 0.9, références à lire à la source.
- [x] T3 Thermique et flottabilité centrifuge : fait le 26 décembre (C65). Laminaire validé. Reste : échange de
      chaleur turbulent en rotation sans référence lisible (NASA CR-4396) ; champs `cp`, `gravity` de l'interface (avec T4).
- [x] T4 Maillage 3D d'un trou radial avec son entrée, un exemple prêt à lancer et l'interface : fait le 26 décembre
      (U23). Restes : (a) réglé par C66 ; (b) `relax_p` = 1 et `relax_U` = 0.9 par défaut en SIMPLEC tournent en rond sur maillage
      fin (trou à 145 536 mailles) : essayer 0.7 et 0.8 par défaut en 3D turbulent, et dans l'exemple (banc + exemples 3D) ; (c) `kappa` ne converge pas sur l'exemple.
- [x] T5 Mesure du temps et de la mémoire sur ce cas : fait le 26 décembre (docs § 5). 152 s et 0.28 Go pour l'exemple. L'oscillation
      lente de la bulle d'entrée a disparu avec C66. PC de l'utilisateur pas mesuré.
- [x] T6 Chaleur turbulente en rotation contre NASA CR-4396 et la DNS de Brethouwer : fait le 27 décembre (docs § 3.6, 3.18).
      Pistes (pas décidées) : (a) Prandtl turbulent variable en rotation ; (b) correction de rotation moins forte sur la paroi
      stable (la mesure est entre avec et sans) : ne rien régler sur ces 30 points seuls ; (c) deuxième branche (écoulement vers l'axe),
      même rapport, figure 30, et autres Re (essais 5, 6) ; (d) volume 2 et 3 : parois à perturbateurs.

- [x] **C66** : k-ω, SST, transition, erreur d'ordre 1 de ω à la paroi : fait le 28 décembre (« Corriger la chaleur »). ω résolu sous la
      forme g = 1/√ω, ν_t aux faces en puissance de y. Restes, par ordre d'intérêt :
      (a) **chaleur sur la paroi chaude en rotation** : erreur du modèle, pas du maillage ; pistes de T6 (Prandtl turbulent variable, correction de
      rotation moins forte côté stable) : à ne pas régler sur les 30 points de la NASA seuls ;
      (b) SST surestime la chaleur en conduit droit (+11 % sur la DNS du canal, +15 % sur Gnielinski) : essayer Pr_t variable (Kays) ;
      (c) k-ε : frottement qui dépend du maillage même résolu (tuyau Re_τ 550 : λ −3.5 % puis −7.5 % à y⁺ 8 fois plus petit), cause pas cherchée ;
      (d) solveur 1D : garde l'ancien ω à la paroi (débit +0.7 % à y₁⁺ = 0.2, +2.1 % à 0.8) ;
      (e) avertir dès y⁺ > 2 (aujourd'hui 5) : λ +5 à +7 % à y⁺ = 3 en k-ω et SST ; (f) `convection_turb` d'ordre 2 par défaut (chaleur de l'exemple : 4.7 % d'écart).

## En cours : « Corrige tout et continue, utilise plusieurs agents » (utilisateur, 28 décembre 2026, soir)

Cinq agents lancés le 28 décembre vers 19:10 UTC, chacun dans sa copie (`git worktree list`, sous `.claude/worktrees/`), commits locaux,
rapport dans `<scratchpad>/ag/<nom>/RAPPORT.md` ; consignes communes : `<scratchpad>/ag/CONSIGNES.md`. L'agent principal seul intègre
(un lot à la fois : relecture, suite, bancs, poussée, CI) et tient la mémoire. Conteneur remplacé = copies perdues : relancer.
- [x] C67 `prandtl` : Prandtl turbulent variable (Kays-Crawford), chaleur sans rotation (reste C66 b) : **intégré le 29 décembre**.
- [ ] C68 `rotation` : paroi chaude en rotation (reste C66 a, pistes T6) : flottabilité dans k et ω, corrections publiées, EARSM + flux
      algébrique ; jugé sur la DNS du canal, vérifié sans réglage sur la NASA. Résultat négatif possible.
- [x] C69 `keps` : k-ε dépendant du maillage (C66 c), k-ε sur profil (S10 c : limite du modèle) : **intégré le 29 décembre**.
- [x] C70 `robustesse` : réglages automatiques en 3D turbulent (T4 b, c), non-convergences en rotation : **intégré le 29 décembre**. Restes :
      `convection_turb` d'ordre 2 par défaut : non (k-ε diverge sur un profil) ; perte de charge du maillage léger : autre placement des mailles
      de la chambre, 133.5 au lieu de 136.0 (limite ≈ 130) en axisymétrique, à vérifier en 3D avant de changer l'exemple.
- [x] C71 `un_d` : solveur 1D (C66 d), avertissement y⁺ (C66 e), gradient de bord (S10 b : mesuré, laissé), lignes « avant C55 / C66 » (S10 d) :
      **intégré le 29 décembre**. Restes : SST + γ sur triangles aplatis (débit +42 %, non convergé) ; k-ω et SST y gardent −2 à −6 % ; tétraèdres pas
      mesurés ; `Solver2D(model="ke")` en Python sans départ SST : turbulence éteinte dès y⁺ 2.5 ; NACA hybrides et cylindre multi-blocs d'avant C55.
**Point d'étape du 28 décembre, 20:35 UTC** (chiffres des agents, pas encore revérifiés ; l'utilisateur prévient que les tokens peuvent
manquer, mais veut que les agents fassent leur travail jusqu'au bout : missions complètes, commits locaux fréquents, sorties courtes) :
- C67 : Kays-Crawford (Pr_t 1.7 à la paroi, 0.85 au loin) par défaut sauf k-ε : SST +9.9 → +2.7 % en moyenne (Pr 0.3 à 1.5, tuyau et canal,
  60 valeurs de DNS). Moins bon : conduite carrée (+0.3 → −6.8 %, Pr 1), SA à Pr > 1.5 (−2 → −7.4 %).
- C68 : l'écart à la DNS côté instable vient en partie du calcul 1D, qui ne contient pas les rouleaux longitudinaux. Calcul dans le plan (y, z),
  SST corrigé : Ro 0.15 : −5 à −1 % (3πh), Ro 0.45 : −9 %, Ro 0.65 : −37 % (1D : −18, −44, −59 %). EARSM : négatif (ne converge pas à
  Ro ≥ 0.45, frottement +15 à +46 %). Flottabilité dans k et ω : petit gain, calcul NASA pas convergé.
- C69 : termes D et E d'ordre 2 ; limite exacte du modèle en tuyau λ −7.48 % (le modèle est faible, plus le code). NACA k-ε : C_d −4.3 %.
- **29 décembre, 10:50 UTC : reprise.** Les cinq agents ont atteint la limite de tokens (5 h) le 28 vers 20:50 UTC, machine redémarrée ;
  copies intactes. L'utilisateur : « reprend les mais fais attention au token » → deux agents à la fois, consigne courte (finir, pas de
  nouvelle piste) : C69, C67, C70 et C71 intégrés ; C68 relancé, en cours. Relance par SendMessage avec l'identifiant de l'agent.
- **Copies de secours** envoyées le 28 décembre à 20:50 UTC (accord de l'utilisateur) : `claude/sauvegarde-c67-prandtl`, `-c68-rotation`,
  `-c69-keps`, `-c70-convergence`, `-c71-solveur-1d` ; [skip ci], provisoires. Conteneur perdu : repartir de là. Les remettre à jour sans
  envoi forcé : `git commit-tree <arbre> -p <tête de l'agent> -p <copie précédente>`. À supprimer par l'utilisateur une fois les lots intégrés.
Reste ensuite : S10 (e) cylindre Re 100 ; décisions de l'utilisateur (prototype d'interface, release, essai sur un vrai PC).

Une étape validée (référence exacte ou publiée, écart mesuré) avant de commencer la suivante ; à chaque
étape, dire ce qui est validé et ce qui ne l'est pas. Le reste de la liste (S10…) attend.

## Sprint du 2026-12-22 (interrompu le 24 par une pause, levée le 26)

Demande de l'utilisateur (22 décembre) : « Je suis extrêmement intéressé à ce que tu donnes
tout ce que tu peux sur l'outil en permanence, quite à épuiser les limites hebdomadaires et
journalières et ce pendant 3 jours » ; « tu peux faire du multiagent pour avancer plus vite
si besoin ». Lots enchaînés (pas de limite « 1 par jour »), relance horaire
`trig_01TrXXmeT4ZjrjHyvbAdMRkA`, arrêt automatique le 25 à 18:05 UTC. Règles inchangées
(mesures, tests, suite, CI ; demander avant : langage, architecture, releases, dépense).

Environnement du conteneur neuf (à refaire s'il est encore remplacé) :
`apt-get update && apt-get install -y libegl1 libgl1 libglu1-mesa libxkbcommon0
libdbus-1-3 libfontconfig1` puis `uv venv --python /usr/bin/python3.12 <scratchpad>/venv` et
`uv pip install --python <venv>/bin/python numpy scipy matplotlib pyamg pytest PySide6 numba`.
Suite : `python tools/dev/suite.py --parties 3`.

Plan (ordre ; cocher au fur et à mesure) :
- [x] **C61** (régression de C55), instationnaire implicite instable : fait le 23 décembre. Reste :
      `docs/schemas_temps.md` et durées du § 5.1 à remesurer, machine calme ; idée d'audit : poursuivre
      chaque exemple en temps (fait pour 12) ; reprise `restart_mode = "fields"` sur le même maillage :
      débits recalculés, C_d −0.14 % pendant 5 L/U (plaque SA), à garder si possible.
- [x] S1 **Relaxation locale de la turbulence** (`relax_turb_cfl`, C26) + garde-fou
      `forces_check` par composante (C27) : fait le 22. Reste : 4e niveau de l'étude O / C
      (131 000 et 196 000 mailles, machine calme) ; durées du tableau § 5.5 à remesurer.
- [x] S1b `algorithm = "auto"` : couplé en 2D jusqu'à 100 000 mailles, SIMPLEC si transition,
      flottabilité, 3D, carte graphique ; repli sur SIMPLEC si le couplé diverge ; pas de
      pseudo-temps h/u_τ en canal périodique SA.
- [x] S1c Mailleur : tailles ignorées près d'un petit corps (C33 : hybride et petites zones de
      raffinement ; triangles purs autour d'un corps non touchés), courbure du corps
      (`surface_angle`), triangles plats au bord (C34), géométrie loin de l'origine (C35).
- [x] S1d **C36, éventail du bord de fuite** (résultat faux silencieux) : maillage en O et couches
      hybrides ; O et C s'accordent (0.2 à 0.3 %) ; transsonique : C_l 0.3524 (réf. 0.3529) ;
      chiffres du README remesurés. Reste : GCI du NACA en 4 niveaux si machine calme.
- [x] S1e Campagne `tools/audit/c18_invariances.py` (translation, rotation, miroir, échelle,
      vitesse) : tous les cas faits le 23 (a trouvé C39 et C41 ;
      variantes inverses comprises, 5 cas : ≤ 1.2e-6 ; T3A, URANS : ≤ 1.6e-5). Fini.
- [x] S2 Critères d'arrêt : compressible (C30), `--continue` (C31), sauvegarde auto (C32), U21.
- [x] S2a Profils et sondes (C28, agent B) : points intérieurs perdus, valeurs sur les faces.
- [x] S2b Gradient axisymétrique dans le plan méridien (C29) : sphère 5 fois plus précise.
- [x] S3 Campagnes c1, c6, c7, c8 refaites le 23 : 26 / 26 ; interface = ligne de commande ; reprise
      exacte, couplé compris ; 2D = 3D une couche. Reste : figures restantes regardées.
- [ ] S4 Question de l'utilisateur « Rust ou C / C++ ? » : mesuré le 22 : interpréteur
      ≈ 2 ms / it (3 % à 16 000 mailles, ≈ 10 % sur le NACA 8 000), solveurs linéaires
      (C / C++) ≈ 40 %, Numba +13 à 18 % → pas de réécriture. Reste : noyau compilé d'essai
      en 3D (10⁶) et multi-cœur, gain chiffré → décision de l'utilisateur.
- [ ] S5 Question « interface intelligente comme Comsol ? » : prototype NON intégré (agent D,
      en cours) → décision de l'utilisateur (question posée le 22).
- [ ] S6 Audit 4 (jalon A : 0 résultat faux silencieux). Faits : c18 à c24 (C42 à C61) ; limites du
      README relues et remesurées. Reste : compressible turbulent (à voir).
- [x] S9 **Précision à maillage donné** (C55) : fait le 23 décembre.
- [ ] S10 Suites de C55 / C56, par ordre d'intérêt : (a) fait, sans changement de code : SIMPLEC lent
      en 3D sur 6 à 10³ mailles à valeurs imposées partout = `relax_U` 0.9 trop fort (0.7 : 37 à 50 it) ;
      0.9 reste le meilleur dès 16³ (cavité : 113 it contre 159 à 0.8 et 227 à 0.7) ;
      (b) gradient d'ordre 1 dans les mailles de bord et sur triangles (production de k, ν_t des
      limiteurs) ; (c) k-ε non convergé sur un profil à 192 mailles (C58 : ne diverge plus) ; (d) lignes du README marquées
      « avant C55 » : hybride NACA, NACA 2412, NASA α = 10° (en cours), T3A fin, T3A-, T3B ;
      (e) cylindre Re = 100 : convergence en maillage et en taille de domaine (README § 8, point 7 ; en cours).
- [x] S12 **C60**, points sur le corps, profil importé : fait le 23 décembre. Reste : maillage en O à 256
      mailles autour et 64 à 80 couches : pas convergé en 600 à 800 it (avant C60 ; à revoir).
- [x] S11 **C59**, erreur de taille de domaine des corps isolés en 2D : fait le 23 décembre.
- [x] S7 Jalon B : import de maillage 3D Gmsh (agent E, intégré le 23) ; `docs/maillage_3d_gmsh.md`.
- [x] S7b **C37**, gradient faux sur triangles, hybride, tétraèdres : Green-Gauss corrigé de
      l'asymétrie, localement. Trouvés en le vérifiant : C38 (couplé + SA, maillage en C), C39 (k-ε
      laminaire selon les unités), C40 (k-ω et k-ε divergents sur un profil). Reste : k-ε avec
      SIMPLEC sur profil ; compressible Green-Gauss, NACA O 96 × 32, M = 0.7, α = 4° : pas convergé
      en 1 000 it, avec ou sans correction (antérieur).
- [ ] S8 Bilan du sprint, exécutables, docs.

## À faire

Organisé en jalons, ordre accepté par l'utilisateur le 2026-10-05 (« oui écris ») : A, puis
B ; C non visé. Durées = estimations, pas des mesures. Demande de l'utilisateur : fouiller
les bugs et l'expérience **avant** de continuer la 3D. Un test par point corrigé ; détail
des points d'audit : `docs/audit_utilisateur.md` ; campagnes à relancer après chaque lot :
`tools/audit/`.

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

- Publier une release (tag refusé depuis l'environnement).
- Changer de langage / d'architecture (dont MPI ou cœur compilé, jalon C), supprimer une
  fonction, nouvelle dépendance lourde.
- Compressible turbulent (jalon B, point 10) : seulement sur demande.
- Jalon A, côté utilisateur : release, essai de l'exécutable Windows sur un vrai PC.
