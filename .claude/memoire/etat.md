# État du projet (mis à jour le 2026-12-29)

## Où on en est

- **Priorité depuis le 2026-12-26 : trou radial tournant** (thermique, fluide, centrifuge, Coriolis) sur
  le PC de l'utilisateur ; 5 étapes, texte exact en tête de `a_faire.md`. Périmètre élargi autorisé pour ça.
- **T1 fait (C63, 26 décembre)** : repère tournant `[rotation]` en 2D et 3D, laminaire, validé sur la rotation solide,
  Ekman, Taylor-Couette, cavité, oscillation d'inertie (`docs/repere_tournant.md`, `tools/validation/repere_tournant.py`).
  **C63** : schémas explicites faux sans message dès
  qu'une force est normale à une paroi (convection naturelle RK3 : vitesse fausse de 31 %, flux +5.6 %), corrigé.
- **T2 fait (C64, U22, 26 décembre)** : canal et conduite tournants. Laminaire : 0.04 à 0.33 % d'un code spectral ;
  turbulent : SST corrigé (Spalart-Shur) à 0 à 7 % de la DNS du canal, 2 à 3 % de la loi d'Ito et Nanbu ; SA jusqu'à 35 %
  trop bas. SST pas convergé à 2Ωh/U ≥ 0.9.
- **T3 fait (C65, 26 décembre)** : flottabilité centrifuge, échauffement par compression (`[energy] cp`). Laminaire validé
  (conduite chauffée tournante : ≤ 0.3 % d'un code spectral). **C65** : repère tournant faux sur triangles (vitesse 5 à 50 %).
- **T4 fait (U23, 26 décembre)** : `[mesh] type = "hole"` (trou + chambre, hexaèdres), exemple `trou_radial_tournant_3d`
  (18 192 mailles, 321 it depuis C70), formulaires de l'interface (trou, repère tournant, cp, gravité), table « Entrées et
  sorties » et perte de charge dans le résumé, `T.png`. Laminaire : ≤ 0.2 % (sans rotation), ≤ 0.9 % (établi, tournant).
  **Turbulent pas validé** (docs § 3.17).
  Depuis C70, plus aucun réglage de convergence à donner en 3D turbulent ; `relax_p = 0.7` est à retirer des fichiers.
- **T5 fait (26 décembre ; depuis C66 : exemple 193 s, ×2 avec `relax_U = 0.8` ≈ 425 it, docs § 5)** : exemple 152 s et 0.28 Go ; ×1.5 : 13 min 18, 0.57 Go ; ×2 : 6.3 s/it, 0.97 Go, avec `relax_p = 0.4`, `tol = 5e-5` ;
  ×3 : 22.7 s/it, 2.9 Go (docs/repere_tournant.md § 5). Les 5 étapes demandées sont faites. L'oscillation de la
  bulle d'entrée, en rotation, a disparu avec C66 (docs § 4 point 9).
- **C71 fait (29 décembre)** : **régression de C66 corrigée** (k-ω, SST sur triangles ou prismes aplatis à la paroi : débit −26 / −23 %, « convergé ») ;
  canal 1D k-ω et SST à 0.1 % (y₁⁺ 0.2) ; avertissement y⁺ : un seuil par modèle (SA 3.5, k-ω et SST 2.5, SST + γ 3, k-ε 1). Pas corrigé : SST + γ
  sur triangles aplatis (débit +42 %, non convergé). k-ε construit à la main en Python sans `start_solver` : turbulence éteinte dès y⁺ 2.5 (README § 8, point 5).
- **C70 fait (29 décembre)** : un calcul stationnaire qui tourne en rond baisse seul `relax_U` et `relax_turb` automatiques (`_watch_cycle`,
  trois fois au plus, message). Trou à 145 536 mailles, tous réglages par défaut : convergé en 797 it (bloqué à 5e-3 avant) ; canal SST à
  2Ωh/U 0.9 : 698 it. Exemple du trou au schéma par défaut : chaleur 9.92e-3, Nu 28.4, perte de charge 231.2 (docs § 3.17, § 4 point 9).
- **C67 fait (29 décembre)** : Prandtl turbulent de Kays-Crawford par défaut (sauf k-ε) : chaleur SST en tuyau et canal +10 → +3 % des DNS ;
  moins bon en conduite carrée (−6 à −7 %) et en canal tournant. Trou tournant : chaleur −5.6 %, Nu 28.7. `docs/chaleur_turbulente.md`.
- **C69 fait (29 décembre)** : k-ε à −0.1 % de la solution exacte de ses équations sur maillage fin (tuyau, 192 mailles) ; le modèle lui-même est à
  −7.5 % de Prandtl en tuyau, et a plusieurs solutions sur un profil : à ne pas utiliser pour ça.
- **C66 fait (28 décembre, « Corriger la chaleur »)** : ω résolu sous la forme g = 1/√ω (2D, 3D), ν_t aux faces en puissance de y. Tuyau : λ à
  0.7 % et Nu à 0.4 % de la limite des maillages fins jusqu'à y⁺ = 1.4 (avant : −11 et −5.4 %). Exemple du trou : chaleur 9.89 → 10.61e-3,
  mais perte de charge +6 % sur maillage léger (avant +0.5 %, limite 130). **Montre que SST surestime la chaleur** (canal +11 % sur la DNS, paroi
  bien refroidie du conduit NASA jusqu'à +24 %) : l'erreur de maillage le cachait. **Paroi chaude en rotation : pas corrigée** (modèle).
- **T6 fait (27 décembre)** : ntrs.nasa.gov et arxiv.org autorisés par l'utilisateur ; DNS de Brethouwer (1710.10931) et NASA CR-4396
  (NTRS 19910021175) lues. Chaleur turbulente en rotation, conduit carré, contre 30 mesures : paroi où pousse Coriolis −7 à +18 % (avant C66 ; depuis, voir docs),
  **paroi opposée refroidie jusqu'à 62 % trop peu** (sans correction de rotation : jusqu'à 86 % trop) ; mesure entre
  les deux calculs 25 fois sur 30. En canal plan, chaleur −20 à −60 % (Prandtl turbulent réel < 0.2, ici 0.85).
  `docs/repere_tournant.md` § 3.6 et 3.18, `tools/validation/conduit_carre_nasa.py`. Trou rond court à arête vive : aucune mesure trouvée.
- Toujours refusés par le réseau : cambridge.org, kth.se, ansyshelp, altair, openfoam.com, turbmodels.larc.nasa.gov, export.arxiv.org.
- Pause du 24 au 26 décembre, levée par l'utilisateur (« Go »). Les relances programmées restent
  désactivées (horaire `trig_01TrXXmeT4ZjrjHyvbAdMRkA`, fin `trig_01JSBfoaWDtZZ1uT2L5GFTGo`, quotidienne
  `trig_01RCTjquBZw82GuKW83rPuSG`) : ne pas les réactiver sans demande.
- **C62** (26 décembre) : **compressible faux à faible Mach sans message** (profil Re = 1 000, M = 0.05 :
  C_l +24 à 26 %), sillage freiné par le champ lointain, corps épais à M ≥ 2 incalculables ; tous corrigés
  (`low_mach`, `shock_fix`, pression imposée en sortie du champ lointain). `docs/compressible.md` § 3.7 à 3.9.
- `en_cours/prototype_interface.patch` : assistant de mise en données (`microrans/assistant.py`,
  `gui/assistant.py`, tests ; base 83054a7), écrit par un agent, non intégré : **attend la décision de
  l'utilisateur** (question posée le 22 décembre).
- microrans : outil RANS / URANS 1D, 2D, 3D (périmètre réduit) avec mailleur, interface
  PySide6 et exécutables PyInstaller Windows / Linux (CI GitHub Actions).
- **C61** (23 décembre) : **instationnaire implicite faux ou divergent depuis C55, souvent sans
  message** (cylindre Re = 20 : C_d 29.9 au lieu de 2.01) ; projection incrémentale rotationnelle, θ de
  Crank-Nicolson automatique (`cn_theta = "auto"`), message si la vitesse change de sens à chaque pas ; banc
  `tools/dev/banc_instationnaire.py` (20 cas depuis C63). **Les exécutables d'avant C61 sont concernés.**
- **C60** (23 décembre) : **profil lu dans un fichier, C_d jusqu'à 2.4 fois trop grand à 10°**
  (une maille au bord d'attaque) ; courbe lisse entre les points du fichier (`[[bodies]] smooth`), points
  resserrés selon la courbure et vers le bord de fuite pour tous les corps (`[mesh] surface_points`),
  avertissements : couches normales trop espacées, corps plus grand que le domaine, longueur de référence.
  O et C extrapolés : C_l 0.4310 / 0.4309, C_d 0.01145 / 0.01144 (NACA 0012 à 4°).
- **C59** (23 décembre) : champ lointain d'un corps isolé (2D, extrudé, compressible) corrigé de
  la vitesse induite ; `[boundary.<nom>] vortex = "auto"` (défaut), `"none"`, `[x, y]` ; efforts des profils :
  C_d −4 % à 4°, −13 % à 10 et 14° (R = 30). Cylindre Re = 20 : 2.011 (référence 2.000).
- **C55 à C58** (23 décembre) : schémas plus précis par défaut (`convection_U`,
  `convection_T = "kappa"`, κ `"auto"` : 0 sur triangles / tétraèdres, `rhie_chow = "auto"`, `wall_order = 2`,
  ν non newtonienne aux faces) ; diffusion de k, ω, ε d'ordre 2 sur maillage non orthogonal ; révision du
  code écrite dans chaque résultat ; k, ω, ε résolus avec une tolérance par maille, k-ε démarré depuis
  SST. Chiffres : README § 5.4, § 6, § 8 point 5. À refaire : `docs/calculs_a_refaire.md`.
- **Audit 4 en cours** : campagnes sans référence extérieure, c18 (invariances), c19 (clés sans
  effet), c20 (bilans), c21 et c24 (solutions manufacturées : 2D, turbulence, 3D), c22
  (compressible), c23 (ordre en temps). Défauts corrigés : C42 à C61 (une ligne chacun dans
  `docs/audit_utilisateur.md`).
- Avant, dans le sprint : C26 à C41, S1 à S7 ; avant le sprint : audits 1 à 3, G1, G2, F1 à F4 :
  `journal.md`.
- Exécutables de **b060bd4** (C66 compris) : run
  https://github.com/Kayoouu/Microrans/actions/runs/52292930395 (Windows : artefact 18047704877,
  Linux : 18050020179 ; expirent le 2027-03-28). L'utilisateur a demandé « je peux
  tester l'outil ? » le 23 : traiter ses retours en premier.
- Suite de tests : 890 passés, 3 ignorés, 17.6 min en deux parties (29 décembre, C67), deux agents calculant en même temps (seule : ≈ 10 min).
- Objectif accepté le 2026-10-05 : jalon A (2D académique crédible), puis B (3D
  académique, petite géométrie) ; C (pré-industriel) non visé. Détail : `a_faire.md`.
- Méthode outillée (2026-10-05) : skill `lot`, `tools/dev/`, hooks avant poussée et fin de
  tour, CI au démarrage, `bilan_lots.md` (estimé / réel, rétrospectives). Commit b81d766, CI
  verte : https://github.com/Kayoouu/Microrans/actions/runs/37388788153
- Aucune release publiée depuis cet environnement (tag refusé) : c'est à l'utilisateur.
- Autonomie : routine quotidienne `trig_01RCTjquBZw82GuKW83rPuSG` (cron `53 3 * * *` UTC,
  dans cette session), 1 lot par jour sauf exception ; première relance 2026-10-03.

## Chiffres mesurés de référence (machine virtuelle 4 cœurs, jusqu'à ×1.7 selon le jour)

| Cas | Mesure |
|---|---|
| 3D, 10⁶ hexaèdres, laminaire, exe Linux | 13.8 s / itération, pic 3.09 Go, 461 s pour maillage + distance paroi + 10 it + VTK |
| Même cas en Python, côte à côte | 13.6 s / it, 3.18 Go, 456 s → **exe = Python** |
| Même cas, mesure antérieure (machine plus rapide ce jour-là) | 8.5 s / it, 2.9 Go, préparation 31 s + 172 s |
| 3D 64³ (262 144) dans l'interface | maillage + vue 11.6 s, 3 it en 65.5 s (solveur 10 s), figures < 1 s, pic 1.19 Go |
| fields.vtk 10⁶ cellules (E3, côte à côte) | texte 14.0–15.1 s, 173 Mo → binaire 0.31–0.35 s, 121 Mo |
| Distance à la paroi 10⁶ cellules (E2, côte à côte) | 206 s → 25.5 s, identique au bit près |
| Calcul complet 10⁶ cellules, 10 it (E2, côte à côte) | 375 s → 195 s (préparation 254 s → 78 s) |
| Distance à la paroi 2D, 490 000 cellules | 91 s → 2.7 s |
| NACA 0012 Euler M = 0.8, exemple (venkat_k 0.3), résidus < 1e-8, C62 | 192 × 64 : 451 it, 41 s ; 384 × 128 : 955 it, 538 s (3 calculs à la fois) |
| Même cas (C62), C_l ; C_d (O, 384 × 128, bord de fuite fermé) | 0.3522 ; 0.02266 (avant C62 : 0.3527 ; 0.02273 ; référence atelier High-Order CFD, lue dans un extrait : 0.3529 ; 0.02275) ; ancien 0.3333 faux |

Préparation 3D maintenant dominée par la construction du maillage (~35 s à 10⁶) ; un
calcul stationnaire 10⁶ cellules = quelques centaines d'itérations ≈ 1 à 1.5 h.

## Décisions prises (et pourquoi)

- Critère d'arrêt stationnaire (2026-10-17) : résidus < tol ET efforts stables à
  forces_check = 1e-4 (amplitude sur la fenêtre, pas l'écart entre ses bouts : extremum) ;
  coût +5 % mesuré ; plus fiable que baisser tol (1e-7 : erreurs jusqu'à 1.5e-4).
- Correction non orthogonale sans limiteur par défaut (2026-10-16) : ψ = 0.5 bloquait les
  résidus (borne = partie implicite) ; ψ = 1 mesuré stable sur 5 cas (O, C, hybride,
  triangles, multi-corps), efforts ≤ 0.11 % ; ψ < 1 reste disponible (pseudo_cfl : 0.5).
- Pas de changement de langage : l'exécutable va aussi vite que Python (mesuré) ; le coût
  est dans les algorithmes (distance à la paroi, SIMPLE), pas dans l'emballage.
- Distance à la paroi : exacte, k-d (8 voisins, `workers=-1`) + arbre de boîtes
  (`mesh2d/bvh.py`) + borne par face ; une descente « vers la boîte la plus proche » sans
  k-d a été essayée et rejetée (64³ : 228 s, vecteurs changés aux égalités).
- Numba désactivé par défaut (`[solver] numba = false`) et exclu de l'exécutable : ~10 % de
  gain mesuré, multi-fil plus lent sur la machine de test.
- Vitesse de référence (C15, 2026-10-04) : `fv2d.solver.choose_reference_velocity`, une
  seule règle pour ν = U L / Re, coefficients, γ̇_ref, C_T : `reference_velocity` donnée,
  sinon vitesse d'entrée (débitante, la plus grande + avertissement), sinon paroi mobile,
  sinon 1 ; jamais la vitesse initiale ; interface : champ vide = auto.
- BLAS : 1 fil par calcul, fixé dans `microrans/__init__.py` avant l'import de NumPy
  (F1 ; 6 cas mesurés A/B/B/A, aucun plus lent ; 2 calculs simultanés 9 s au lieu de
  137 s). La mesure « Numba multi-fil plus lent » datait d'avant : à refaire.
- 3D : figures en coupe plane — interface : x, y ou z = cte (`mesh3d/slice.py` :
  `PlaneSlice` polygones d'intersection, tous types de cellules, 0.4 s à 10⁶ ; `ZSlice`
  inchangé pour z, maillages en couches) ; ligne de commande : `[output] slice_axis` /
  `slice_value` (F3, défaut plan z médian) ; champs
  complets dans `fields.vtk` (ParaView). Compressible, couplé, poreux, swirl, disques,
  animations, axisymétrique : refusés en 3D avec message.
- VTK : binaire par défaut (`[output] vtk_format = "ascii"` = ancien texte, identique
  octet pour octet) ; `read_vtk` dans `mesh2d/io.py` (lecteur minimal, tests) ; pas de
  dépendance à VTK/meshio (test avec le lecteur VTK officiel ignoré s'il est absent).
- Compressible : seuil du limiteur `venkat_k` = 0.3 dans l'exemple NACA (0.05 = défaut du
  solveur, comme SU2 : deux solutions stationnaires et C_l −5 % sur 96 × 32) ; défaut non
  changé (rampe M = 2, Sod non remesurés). NACA : `trailing_edge = closed | open | sharp`.
- Rhie-Chow en stationnaire (C24, 2026-10-14) : coefficient V / a_P physique (sans
  relax_U ni pseudo-temps) : correction de Majumdar pour relax_U (exacte, sans gradient
  explicite), terme explicite pour le pseudo-temps (`_pressure_correction(steady_ref=…)`) ;
  plateau de résidus plus haut sur maillage non orthogonal (limiteur, voir a_faire) ;
  pas d'option pour revenir à l'ancien comportement (résultat dépendant des réglages) ;
  instationnaire inchangé (ddtCorr).
- Extrusion multi-couches ≠ 2D exact (Rhie-Chow : diffusion z dans a_P) ; une couche entre
  deux plans de symétrie = 2D exact. Documenté (README § 8, limite 17).

## Limites ouvertes importantes (détail : README § 8)

- **Défauts connus non encore corrigés (audit 3)** : figures L8 à L11 (lot G2). C24 corrigé
  le 2026-10-14 (chiffres publiés à remesurer, G1 partie 2).

- Un calcul = un cœur (BLAS limité à 1 fil depuis F1) ; SIMPLE lent sur maillages fins étirés.
- NACA 0012 transsonique : l'« explication » du lot 30 était fausse ; l'écart venait du maillage
  en O (C36). Références lues seulement dans des extraits (articles bloqués par le proxy).
- Profil : 256 mailles autour ; à 128 (exemples), C_d +0.8 % en O (4°).
- Transition γ validée seulement sur plaques sans gradient de pression.
- 3D : pas de mailleur général ; import Gmsh (tétraèdres : ×2 par cellule, turbulence non validée).
- k-ε autour d'un profil : pas convergé avec SIMPLEC (800 it) ni en maillage en C ; plusieurs
  solutions voisines (C_d 0.0126 à 0.0135) : déconseillé (README § 8, limite 5).
- À refaire par l'utilisateur : `docs/calculs_a_refaire.md` (C36, C37, C39, C55 à C63).

## Fichiers clés

- Solveur incompressible 2D/3D : `microrans/fv2d/solver.py` ; cas : `fv2d/case.py` ;
  vérification des cas : `fv2d/validate.py` ; compressible : `fv2d/compressible*.py`.
- Maillage 2D : `microrans/mesh2d/` ; 3D : `microrans/mesh3d/` (`mesh.py` dont distance à
  la paroi, `generators.py` pavé et extrusion, `slice.py` coupes planes).
- Interface : `microrans/gui/app.py` (auto-test `_selftest`, lancé par la CI sur les exe),
  `gui/widgets.py`. Exemples : `microrans/examples/*.toml`, catalogue `microrans/catalog.py`.
- CI : `.github/workflows/tests.yml`, `build.yml` ; spec PyInstaller dans `packaging/`.
