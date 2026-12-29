# État du projet (mis à jour le 2026-12-29 ; allégé ce jour-là, texte complet d'avant : `git show e3ebcaa:.claude/memoire/etat.md`)

## Où on en est

- microrans : RANS / URANS 1D, 2D, 3D (périmètre réduit), mailleur, interface PySide6, exécutables PyInstaller Windows / Linux (CI).
- **Priorité depuis le 26 décembre : trou radial tournant** sur le PC de l'utilisateur (texte exact dans `a_faire.md`). Les 5 étapes T1 à T5 sont
  faites, et T6 (comparaison à des mesures). Exemple `trou_radial_tournant_3d` : 23 136 mailles (C72), 322 it, 4 min 46, 0.32 Go (145 536 mailles : 822 it, 1 h 27, 1.29 Go) ; chaleur 9.94e-3, Nu 28.5,
  perte de charge 229.7 (maillage fin : 231.2 ; sans rotation 134.0, limite ≈ 130). **Laminaire validé (≤ 0.9 %) ; turbulent PAS validé** (aucune mesure trouvée pour cette géométrie). `docs/repere_tournant.md`.
- **« Corrige tout », cinq lots d'agents, tous intégrés le 29 décembre** (détail : `journal.md`) :
  - C69 k-ε près des parois ; C67 Prandtl turbulent de Kays-Crawford par défaut (sauf k-ε) ; C70 un calcul qui tourne en rond baisse seul ses
    sous-relaxations (trou à 145 536 mailles : converge, réglages par défaut) ;
  - C71 **régression de C66 corrigée** (k-ω, SST sur triangles ou prismes aplatis à la paroi : débit −18 à −26 %), canal 1D, un seuil y⁺ par modèle ;
  - C68 canal tournant : la chaleur trop faible venait surtout du calcul à une dimension, sans rouleaux longitudinaux ; option `buoyancy_production`.
- **Pas corrigé** : paroi opposée du conduit tournant de la NASA (refroidissement 17 à 62 % trop faible : ni la convergence ni, pour l'essentiel, la flottabilité) ; canal à 2Ωh/U = 0.65 (−38 à −55 %) ;
  SST + γ sur triangles aplatis (débit +42 %, non convergé) ; `Solver2D(model="ke")` en Python sans `start_solver` (turbulence éteinte dès y⁺ 2.5).
- Prandtl turbulent en rotation : 0.85 plus près de la DNS du canal, Kays-Crawford meilleur sur la paroi bien refroidie de la NASA : défaut gardé, encadrer.
- À refaire par l'utilisateur : `docs/calculs_a_refaire.md`. Défauts corrigés, une ligne chacun : `docs/audit_utilisateur.md`.
- Exécutables de **0988fc5** (C67 à C71 compris) : https://github.com/Kayoouu/Microrans/actions/runs/52534245642 (Windows : artefact 18149074136,
  Linux : 18150712130 ; expirent le 2027-03-29). **Ceux d'avant (b060bd4) ont la régression de C66 sur triangles.** Jamais essayés sur un vrai PC.
  L'utilisateur a demandé « je peux tester l'outil ? » le 23 décembre : traiter ses retours en premier.
- **Assistant de mise en données dans l'interface** (29 décembre, accord de l'utilisateur) : `microrans/assistant.py` (règles, sans Qt), `microrans/gui/assistant.py`.
  Quand une règle de précision change (y⁺, domaine, schémas), relire `assistant.py` : ses chiffres sont écrits en dur.
- **Relances programmées désactivées, ne pas les réactiver sans demande** : horaire `trig_01TrXXmeT4ZjrjHyvbAdMRkA`, fin
  `trig_01JSBfoaWDtZZ1uT2L5GFTGo`, quotidienne `trig_01RCTjquBZw82GuKW83rPuSG`.
- Réseau : ntrs.nasa.gov et arxiv.org autorisés ; refusés : cambridge.org, kth.se, ansyshelp, altair, openfoam.com, turbmodels.larc.nasa.gov, export.arxiv.org.
- Suite de tests : 962 passés, 3 ignorés, 9 min en deux parties (29 décembre, C73).
- Aucune release publiée depuis cet environnement (tag refusé) : c'est à l'utilisateur.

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

- Un calcul = un cœur (BLAS limité à 1 fil) ; SIMPLE lent sur maillages fins étirés ; 3D : pas de mailleur général (trou, pavé, extrusion, import Gmsh).
- k-ε : à ne pas utiliser sur un profil (autant de solutions que de départs). Transition γ validée seulement sans gradient de pression.
- Profil : 256 mailles autour ; à 128 (exemples), C_d +0.8 % en O (4°). Turbulence sur tétraèdres : non validée.

## Fichiers clés

- Solveur incompressible 2D/3D : `microrans/fv2d/solver.py` ; cas : `fv2d/case.py` ;
  vérification des cas : `fv2d/validate.py` ; compressible : `fv2d/compressible*.py`.
- Maillage 2D : `microrans/mesh2d/` ; 3D : `microrans/mesh3d/` (`mesh.py` dont distance à
  la paroi, `generators.py` pavé et extrusion, `slice.py` coupes planes).
- Interface : `microrans/gui/app.py` (auto-test `_selftest`, lancé par la CI sur les exe),
  `gui/widgets.py`. Exemples : `microrans/examples/*.toml`, catalogue `microrans/catalog.py`.
- CI : `.github/workflows/tests.yml`, `build.yml` ; spec PyInstaller dans `packaging/`.
