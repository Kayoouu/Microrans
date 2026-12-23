# État du projet (mis à jour le 2026-12-23)

## Où on en est

- **SPRINT de 3 jours en cours** (demande de l'utilisateur, 2026-12-22 18:05 → 12-25 18:05
  UTC) : plan et environnement dans `a_faire.md`. Relance horaire
  `trig_01TrXXmeT4ZjrjHyvbAdMRkA` ; fin `trig_01JSBfoaWDtZZ1uT2L5GFTGo`. L'ancienne relance
  quotidienne `trig_01RCTjquBZw82GuKW83rPuSG` reste désactivée (pause du 19 octobre).
- microrans : outil RANS / URANS 1D, 2D, 3D (périmètre réduit) avec mailleur, interface
  PySide6 et exécutables PyInstaller Windows / Linux (CI GitHub Actions).
- **Audit 4 en cours** (23 décembre) : campagnes de cohérence sans référence extérieure, c18
  (invariances), c19 (clés sans effet), c20 (bilans globaux), c21 (solutions manufacturées, 2D
  incompressible). Défauts corrigés : C42 reprise couplée exacte ; C43 état amont compressible ;
  C44 clés sans effet (`fv2d/unused.py`) ; C45 couple des parois tournantes ; C46 swirl + non
  newtonien ; C47 loi de paroi thermique (Kader) ; C48 `relax_T` auto ; C49 Roe à la paroi ; C50
  ordre 1 sur maillages à lignes obliques aux frontières, flux affiché en triangles ; C51
  convergence des fluides non newtoniens ; c22 (compressible) : C52 masse des enceintes fermées,
  C53 flux de chaleur des parois mobiles ; c23 : C54 instationnaire, résultat indépendant de Δt et
  ordre 2 (`turbulence_every_outer = true`). À refaire par l'utilisateur : README § 8, audit C43 à C54.
- Lots du sprint (22 et 23 décembre ; détail : `journal.md`) : C37 gradient corrigé (triangles,
  hybride, tétraèdres ; local, `gradient = "auto"`) ; C38 couplé + SA (`SOURCE_RATE`) ; C39 k-ε
  laminaire selon les unités ; C40 k, ε, ω positifs (`FVM.assemble(monotone=True)`) ; C41 système
  couplé sans dimension ; S7 import
  Gmsh 3D ; S1d éventail du bord de fuite
  (C36 : maillages en O et hybride) ; S1c mailleur (C33 à C35,
  `surface_angle`) ; S1b `algorithm = "auto"` ; S2 critères d'arrêt (C30 à C32) ; S2b gradient
  axisymétrique (C29) ; S2a profils et sondes (C28).
  Avant : **S1, relaxation locale de la turbulence** (2026-12-22, C26, C27) :
  `relax_turb_cfl = 20` ; maillage en C convergé (couplé, 1e-9 en 71 à 113 it), canaux fins
  sans O(N²), couplé NACA 109 → 65 it ; `forces_check` par composante, fenêtre it/5.
  Avant : **audit 3 partie 2, `monitor_tol`** (2026-10-19) : mesuré sur 24
  historiques + 2 calculs réels : pas d'arrêt faussé par un extremum ; erreur restante
  jusqu'à 2.8 × monitor_tol ; ne se déclenche pas si une composante est nulle
  (cylindre) ; pas de changement de code, docs précisées. Campagnes c1, c6, c7, c8 sans
  régression. Avant : **G2, figures** (2026-10-18) : L8 sondes hors de convergence.png (figure
  probes.png) ; L9 bruit d'arrondi des profils tracé constant avec mention (< 1e-9 |U|max ;
  1e-9 à 1e-2 : taille relative) ; L10 tuyau montré en entier ; L11 bande (Sod) : figures
  de champs omises ; 7 tests ; sorties identiques au bit près. Avant : **C25** (17 oct.) :
  garde-fou `forces_check = 1e-4` (arrêt sur les résidus seulement si les efforts sont
  stables ; ≤ 5e-5 d'erreur, +5 % d'itérations, sphère ×2.2) ; **limiteur non
  orthogonal** (16) : défaut `nonorth_limit = 1`, plus de plateau des résidus (pseudo_cfl :
  garder 0.5) ; **G1 / C24** (14-15) : Rhie-Chow sur la diagonale physique, SIMPLE =
  couplé ; audit 3 partie 1 (13) ; maillage en C, GCI, F1 à F4, audit 2 : `journal.md`.
- Exécutables de b88956d (C42 à C51 compris, **avant C52**) : run
  https://github.com/Kayoouu/Microrans/actions/runs/51284168229 (Windows : artefact 17642915052,
  Linux : 17641723466 ; expirent le 2027-03-23). Lien donné à l'utilisateur le 23 décembre
  (« je peux tester l'outil ? ») : attendre et traiter ses retours en premier.
- Suite de tests : 698 (695 réussis, 3 ignorés), 10 min avec d'autres calculs en parallèle (23 décembre).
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
| NACA 0012 Euler M = 0.8, exemple (venkat_k 0.3), résidus < 1e-8 | 192 × 64 : 452 it, 50 s ; 384 × 128 : 868 it, 409 s (avant, K 0.05 : 1 011 it / 112 s ; ~13 min) |
| Même cas après C36 (23 déc.), C_l ; C_d (384 × 128, bord de fuite fermé) | 0.3524 ; 0.02266 (référence atelier High-Order CFD, lue dans un extrait : 0.3529 ; 0.02275) ; ancien 0.3333 faux |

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
- Profil en O : 256 mailles autour pour C_d à 0.5 % ; à 128 (exemples), +2.5 %.
- Transition γ validée seulement sur plaques sans gradient de pression.
- 3D : pas de mailleur général ; import Gmsh (tétraèdres : ×2 par cellule, turbulence non validée).
- k-ε autour d'un profil : pas convergé avec SIMPLEC (800 it) ni en maillage en C ; plusieurs
  solutions voisines (C_d 0.0126 à 0.0135) : déconseillé (README § 8, limite 5).
- À refaire par l'utilisateur : calculs antérieurs au 23 décembre sur triangles ou en hybride
  (C37), profils en O (C36), k-ε (C39).

## Fichiers clés

- Solveur incompressible 2D/3D : `microrans/fv2d/solver.py` ; cas : `fv2d/case.py` ;
  vérification des cas : `fv2d/validate.py` ; compressible : `fv2d/compressible*.py`.
- Maillage 2D : `microrans/mesh2d/` ; 3D : `microrans/mesh3d/` (`mesh.py` dont distance à
  la paroi, `generators.py` pavé et extrusion, `slice.py` coupes planes).
- Interface : `microrans/gui/app.py` (auto-test `_selftest`, lancé par la CI sur les exe),
  `gui/widgets.py`. Exemples : `microrans/examples/*.toml`, catalogue `microrans/catalog.py`.
- CI : `.github/workflows/tests.yml`, `build.yml` ; spec PyInstaller dans `packaging/`.
