# Écoulements compressibles : solveur en densité (Euler, Navier-Stokes laminaire)

Document technique (le README en reprend l'essentiel). Tous les chiffres ci-dessous ont été
mesurés avec ce code ; les écarts aux références sont donnés tels quels. Tableaux
reproductibles : `python -m microrans.fv2d.compressible_validation --out docs`
(4.5 min sans le NACA, mesuré ; le NACA ajoute ~15 min, estimé d'après les temps
par itération du § 4).

## 1. Ce que c'est, ce que ce n'est pas

- **2D plan**, gaz parfait (γ, R, Pr constants ; air sec par défaut), grandeurs **SI
  dimensionnelles** (Pa, K, kg/m³, m/s). Mêmes maillages que le solveur incompressible
  (structurés, triangles, hybrides, importés, périodicité comprise).
- **Euler** (non visqueux) ou **Navier-Stokes laminaire** (μ constante ou loi de
  Sutherland, conduction de Fourier, dissipation visqueuse).
- Stationnaire (pas de temps local : Runge-Kutta ou **implicite**) et instationnaire
  (Runge-Kutta SSP d'ordre 3, pas global).
- **Pas de turbulence** (ni RANS ni LES) : un écoulement compressible turbulent n'est pas
  calculable. **Pas d'axisymétrique**, **pas de carte graphique** (CPU seulement), pas de
  gaz réel, de combustion, ni de multi-espèces.

Activation : `[physics] compressible = true` ; `run_case` délègue alors tout le calcul à
`fv2d/compressible_case.py`. Mêmes sorties que l'incompressible (`summary.json`,
`history.csv`, `wall_<patch>.csv` avec Cp, C_f, y⁺, T, q, aire, normale et vecteur
frottement (F = Σ ((p − p∞) n + τ) × aire redonne les efforts du résumé) ; `fields.vtk` avec ρ, U, p, T,
Mach, Cp, entropie ; figures ; `checkpoint.npz` et reprise exacte ou interpolée).

## 2. Méthodes (et pourquoi)

| Élément | Choix | Référence |
|---|---|---|
| Flux convectifs | Roe (défaut) avec correction d'entropie de Harten (δ = 0.1 c̃) ; HLLC en option ; **faible Mach** : saut de vitesse normale multiplié par le Mach local (`low_mach`, § 3.7) ; **chocs forts** : mélange avec le flux HLL (`shock_fix`, § 3.9) | Roe 1981 ; Blazek (2015) éq. 4.89-4.91 ; Toro (2009) § 10.4 ; Rieper 2011 ; Thornber et al. 2008 ; Quirk 1994 |
| Paroi | pression de la solution exacte du problème de Riemann avec l'état miroir (choc ou détente) | Toro (2009) § 4.2, 6.3.3 |
| Ordre 2 | reconstruction MUSCL des variables primitives, gradient de Green-Gauss, corrigé de l'asymétrie du maillage si besoin (triangles, profils : `[solver] gradient`) | Blazek § 5.3 |
| Limiteur | Venkatakrishnan (seuil ε de Wang : indépendant des unités ; `venkat_k` = 0.05 par défaut, comme SU2, **0.3 pour les profils** : § 3.5), Barth-Jespersen, aucun ; gel optionnel (`limiter_freeze`, **à éviter** : voir § 3.5) | Venkatakrishnan 1995 ; Wang 2000 ; SU2 |
| Garde-fous | ρ et p reconstruits à ± 50 % au plus de la valeur de la maille ; pas implicite : une maille qui deviendrait non physique garde son état et le CFL baisse (arrêt après 50 pas de suite) | |
| Flux visqueux | gradient aux faces moyen + correction selon PN | Blazek § 5.4 ; Weiss et al. 1999 |
| Temps (instationnaire) | SSP-RK3, pas global au CFL | Shu & Osher 1988 |
| Stationnaire | pas local ; RK3, RK5 (van Leer, Tai & Powell 1989) ou **implicite** : Euler implicite linéarisé, jacobienne d'ordre 1 (dissipation de Roe exacte), GMRES préconditionné par Gauss-Seidel symétrique par blocs, CFL adaptatif (plafond divisé par 2 seulement si la solution oscille sans converger : § 3.5) | Blazek § 6.2 ; SU2 |
| Conditions | champ lointain (invariants de Riemann ; pression imposée aux faces sortantes subsoniques en stationnaire, § 3.8) + **vitesse induite par le corps** (automatique, en stationnaire subsonique), entrée subsonique (p0, T0, direction), sortie subsonique (p), entrée / sortie supersoniques, paroi glissante, paroi adhérente adiabatique ou isotherme (mobile), symétrie, périodicité | Blazek § 8.4-8.5 ; Thomas & Salas 1986 |

**Champ lointain corrigé de la vitesse induite par le corps** (C59, 23 décembre 2026 ; automatique
pour un corps isolé, `[boundary.<champ lointain>] vortex = "none"` pour l'enlever, `[x, y]` pour
imposer le point d'application) : la vitesse d'un tourbillon Γ = L′/(ρ∞U∞) (Kutta-Joukowski) et
d'une source Q = D′/(ρ∞U∞) · (1 + (γ − 1) M∞²) (déficit de débit du sillage), avec les facteurs de
Prandtl-Glauert, est ajoutée à l'état amont des faces de champ lointain ; pression et masse
volumique suivent à enthalpie totale et entropie amont. Mesuré (NACA 0012, Euler, α = 1.25°, même
maillage près du profil ; 64 mailles autour à M = 0.5, 96 à M = 0.8) :

| Distance du champ lointain | 10 cordes | 30 cordes | 100 cordes | écart |
|---|---:|---:|---:|---:|
| M = 0.5, C_l sans correction | 0.1579 | 0.1622 | 0.1638 | 3.7 % |
| M = 0.5, C_l avec correction | 0.1647 | 0.1646 | 0.1646 | 0.1 % |
| M = 0.8, C_l sans | 0.2994 | 0.3290 | 0.3405 | 12 % |
| M = 0.8, C_l, tourbillon seul (avant C59, sur demande) | 0.3420 | 0.3442 | 0.3448 | 0.8 % |
| M = 0.8, C_l avec tourbillon et source | 0.3432 | 0.3445 | 0.3449 | 0.5 % |
| M = 0.8, C_d sans / tourbillon / les deux | 0.02072 / 0.02298 / 0.02322 | 0.02254 / 0.02338 / 0.02346 | 0.02325 / 0.02350 / 0.02352 | 11 / 2.2 / 1.3 % |

## 3. Validation

### 3.1 Tube à choc de Sod (instationnaire, Euler)

Bande de 1 maille d'épaisseur, t = 0.2 L/√(p_L/ρ_L), solution exacte (problème de Riemann,
Toro 2009 chap. 4).

| Flux | Mailles | L1(ρ) | L1(u)/a | L1(p)/p_L | choc (exact 0.8504) | contact (0.6855) | milieu de détente (0.3747) | masse |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Roe | 100 | 5.69e-3 | 9.25e-3 | 4.13e-3 | 0.8514 | 0.6850 | 0.3765 | −1e-10 |
| Roe | 200 | 3.18e-3 | 4.82e-3 | 2.17e-3 | 0.8509 | 0.6858 | 0.3756 | −8e-15 |
| Roe | 400 | 1.85e-3 | 2.58e-3 | 1.16e-3 | 0.8507 | 0.6861 | 0.3751 | −1e-14 |
| HLLC | 100 | 5.78e-3 | 9.39e-3 | 4.20e-3 | 0.8514 | 0.6849 | 0.3763 | −1e-10 |
| HLLC | 200 | 3.22e-3 | 4.90e-3 | 2.21e-3 | 0.8509 | 0.6858 | 0.3755 | −8e-15 |
| HLLC | 400 | 1.87e-3 | 2.62e-3 | 1.18e-3 | 0.8507 | 0.6861 | 0.3751 | −1e-14 |

(Remesuré le 26 décembre 2026, C62 ; avant : erreurs 3 à 17 % plus grandes.)

Ordre observé en L1(ρ) : 0.84 puis 0.78 — attendu inférieur à 1 avec des discontinuités
(l'ordre 2 ne vaut que dans les zones régulières). Roe est un peu plus précis que HLLC.
Petit dépassement (~1 %) en tête et en queue de détente (limiteur de Venkatakrishnan,
qui n'est pas strictement monotone).

![Sod](compressible_sod.png)

### 3.2 Rampe de compression supersonique (stationnaire, Euler)

M = 2, θ = 10°, théorie du choc oblique (NACA Report 1135) : β = 39.31°, p2/p1 = 1.7066,
M2 = 1.6405.

| Cellules | β | p2/p1 | M2 | C_d de la rampe (exact 0.0445) | Itérations (implicite) |
|---:|---:|---:|---:|---:|---:|
| 1 350 | 39.28° | 1.708 | 1.639 | 0.04449 | 55 |
| 5 400 | 39.33° | 1.707 | 1.640 | 0.04449 | 75 |
| 21 600 | 39.30° | 1.707 | 1.640 | 0.04450 | 88 |

![Rampe](compressible_rampe.png)

### 3.3 Plaque plane laminaire (Navier-Stokes)

M = 0.2, Re_L = 1e5, paroi adiabatique ; Blasius C_f = 0.664/√Re_x (effet de
compressibilité < 1 % à ce Mach).

| Cellules | C_d (Blasius 0.00420) | écart C_f x = 0.1 | 0.4 | 0.8 | 0.95 | écart moyen (0.1 < x < 0.95) |
|---:|---:|---:|---:|---:|---:|---:|
| 3 840 | 0.004205 | −0.7 % | −0.6 % | −0.8 % | +0.7 % | 0.6 % |
| 15 360 | 0.004211 | −0.1 % | −0.4 % | −0.9 % | −1.9 % | 0.4 % |

(C62 ; avant : écarts moyens 1.1 et 0.8 %, C_d 0.004225 et 0.004227.) L'écart près du bord de fuite
**ne diminue pas** avec le maillage : c'est la sortie à pression imposée placée au bord de fuite
(x = 1), qui perturbe la couche limite sur les derniers pourcents ; il faudrait prolonger le domaine
en aval.

![Plaque](compressible_plaque.png)

### 3.4 Écoulement de Couette avec dissipation visqueuse

μ constante, parois isothermes, T = T_w + Pr U²/(2c_p) η(1 − η) (White, « Viscous Fluid
Flow », § 3-2) : vitesse exacte à 1e-8, température à 0.2 % de ΔT_max, frottement et flux
de chaleur pariétaux à 4e-8 (208 itérations implicites, 0.7 s).

### 3.5 Profil NACA 0012 (Euler)

Profil **fermé** (coefficient −0.1036 au lieu de −0.1015 de l'équation NACA : définition
des workshops « High-Order CFD », `trailing_edge = "closed"`, défaut), maillage en O,
champ lointain à 30 cordes avec correction de tourbillon, Roe + MUSCL + Venkatakrishnan
**K = 0.3** (limiteur non gelé ; pourquoi K = 0.3 : plus bas), schéma implicite ; hauteur
de 1re maille 2e-3 × 192 / n_autour. Tous les calculs ci-dessous sont convergés (résidus
relatifs < 1e-7).

**M = 0.8, α = 1.25°** (transsonique : choc à l'extrados vers x = 0.64, choc faible à
l'intrados vers x = 0.34), remesuré le 26 décembre 2026 (C62) ; entre parenthèses, avant C62 :

| Maillage | Cellules | C_l | C_d | Itérations |
|---|---:|---:|---:|---:|
| O 96 × 32 | 3 072 | 0.3474 (0.3472) | 0.02307 (0.02332) | 216 (195) |
| O 192 × 64 (exemple) | 12 288 | 0.3516 (0.3517) | 0.02273 (0.02280) | 451 (352) |
| **O 384 × 128** | 49 152 | **0.3522** (0.3527) | **0.02266** (0.02273) | 955 (748) |
| C 96 × 32 | 5 120 | 0.3528 (0.3526) | 0.02304 (0.02330) | 284 (283) |
| C 192 × 64 | 20 480 | 0.3511 (0.3504) | 0.02263 (0.02266) | 570 (538) |
| C 384 × 128 | 81 920 | 0.3460 **ou** 0.355 (0.3548), voir plus bas | 0.0223 ou 0.0228 (0.02282) | 1 393 (1 147) |
| référence de l'atelier High-Order CFD (RWTH) | | 0.35291 | 0.022746 | |

Coefficient de moment au quart de corde (cabreur > 0) : −0.0371 (O 96 × 32) et −0.0379 (O 192 × 64).

![NACA 0012 M = 0.8](compressible_naca0012_M0.8.png)

**C_l à −0.2 % et C_d à −0.4 % de la référence en O** (384 × 128) : prendre 0.5 % comme
incertitude en O, **2 % en C sur maillage fin**.

**Maillage en C, 384 × 128 : deux solutions stationnaires des mêmes équations** (trouvé le 26 décembre
2026). Depuis l'écoulement uniforme, le calcul arrive à C_l = 0.3460 (−2.0 %) ; il arrivait à 0.3548
(+0.5 %) avant C62, et y arrive encore si l'on retire l'une des corrections de C62 (`low_mach` ou la
pression imposée en sortie), sans effet propre sur ce cas : reparti du champ à 0.355, le code actuel
y reste (0.3547 après 800 itérations) ; reparti du champ à 0.346, l'ancien réglage y reste (0.3462). Les
deux champs diffèrent au choc de l'extrados (x ≈ 0.64) et au bord de fuite, où la première perd 0.9 % de
plus en entropie. En fluide parfait, rien d'autre que la dissipation du schéma ne fixe le décollement au
bord de fuite : les résidus ne signalent pas ce cas. Le maillage en O donne une suite régulière (0.3474,
0.3516, 0.3522) : le préférer pour un profil transsonique, et comparer deux maillages.

C62 fait gagner sur la traînée du maillage grossier, pas sur ce cas fin, et demande un quart
d'itérations de plus. La référence
(C_l = 0.3529140, C_d = 0.02274636) est citée dans un document du 3e atelier international
High-Order CFD (2015) ; elle a été **lue dans un extrait de recherche**, le document n'a pas pu
être ouvert depuis la machine de développement (accès réseau filtré).

**Ce que ce document disait avant était faux.** Jusqu'au 23 décembre 2026 il donnait
C_l = 0.3333 (384 × 128) « à +0.1 % de la référence 0.333 », valeur attribuée à un article
(Dolejší & Roskovec 2021) lui aussi lu dans un résumé. L'accord était un hasard : le maillage
en O ne couvrait le bord de fuite et le sillage que par 5 rangées de mailles, quel que soit
le raffinement (C36), et les trois maillages « convergeaient » vers une valeur 5.6 % trop basse.
Le maillage en C, qui n'a pas ce défaut, donnait déjà 0.349 sur 96 × 32. Les deux
explications avancées alors (lot 30) ne tiennent plus une fois le maillage corrigé :

(Tableaux ci-dessous mesurés avant C59 et C60 ; O 192 × 64 depuis : C_l +0.0011, C_d +0.00001.)

1. **Bord de fuite** (`trailing_edge`) : l'effet est de 1.3 %, et non de 4 %.

   | Bord de fuite, O 192 × 64 | C_l | C_d | C 192 × 64 : C_l ; C_d |
   |---|---:|---:|---:|
   | `closed` (−0.1036, défaut) | 0.3505 | 0.02272 | 0.3478 ; 0.02246 |
   | `sharp` (équation d'origine prolongée jusqu'à épaisseur nulle, puis ramenée à la corde : Vassberg & Jameson 2010) | 0.3515 | 0.02257 | 0.3524 ; 0.02249 |
   | `open` (équation d'origine, AGARD) | 0.3551 | 0.02340 | (pas de maillage en C) |

   Pour `sharp`, un extrait de recherche attribue à Vassberg & Jameson C_L ≈ 0.347 et
   C_D = 0.022453 : ce code est à +1.3 % et +0.5 % (O), +1.6 % et +0.2 % (C). Article non lu.
2. **Seuil du limiteur** (`venkat_k`) : effet de 0.15 % au plus, et non de 5 %.

   | C_l (C_d) | K = 0.05 | 0.1 | 0.3 | sans limiteur |
   |---|---:|---:|---:|---:|
   | 96 × 32, implicite | 0.3434 (0.02388) | 0.3437 (0.02370) | 0.3438 (0.02348) | 0.3439 (0.02340) |
   | 192 × 64, implicite | 0.3501 (0.02279) | 0.3502 (0.02274) | 0.3505 (0.02272) | 0.3506 (0.02272) |
   | 96 × 32, RK3 | 0.3436 (0.02385) | | 0.3440 (0.02344) | |

   RK3 et implicite donnent la même solution pour les deux seuils ; les « deux solutions
   stationnaires » (0.3139 et 0.3162 à K = 0.05) signalées ici auparavant n'existent plus.

   L'exemple garde `venkat_k = 0.3` : moins d'itérations (192 × 64 : 375 contre 492), au prix
   d'une maille en dépassement juste avant le choc (visible sur la figure).

Constaté sur l'ancien maillage et non remesuré : une couche d'entropie parasite dans la 1re
maille le long de la paroi, créée au bord d'attaque (écart 3.8e-3 sans limiteur à 192 × 64,
moins de 3e-5 à 0.02 corde de la paroi) ; et des effets relatifs faibles sur C_l : champ lointain à
100 cordes +0.06 %, flux HLLC −0.03 %, sans correction d'entropie −0.06 %.

**M = 0.5, α = 1.25°** (subsonique : traînée nulle en Euler, toute traînée calculée est
une erreur numérique)

| Maillage | Cellules | C_l (K = 0.3) | C_d (exact : 0) | C_l (K = 0.05) | C_d (K = 0.05) | C_l (sans limiteur) |
|---|---:|---:|---:|---:|---:|---:|
| O 96 × 32 | 3 072 | 0.1753 | 0.00067 | 0.1745 | 0.00088 | 0.1755 |
| O 192 × 64 | 12 288 | 0.1778 | 0.00014 | 0.1774 | 0.00018 | 0.1778 |
| C 96 × 32 | 5 120 | 0.1752 | 0.00046 | | | |
| C 192 × 64 | 20 480 | 0.1779 | 0.00007 | | | |

(Remesuré avec C62 ; avant, C_d de 0.00125 et 0.00023 en O, 0.00103 et 0.00016 en C.)

Même en écoulement régulier, K = 0.05 limite au bord d'attaque et augmente la traînée
parasite (+31 % sur 96 × 32). Contrôle indépendant du C_l
subsonique : méthode des panneaux (Hess-Smith, vérifiée sur des profils de Joukowski et de
Kármán-Trefftz à solution exacte) sur le même profil : C_l incompressible = 0.15093 ; à
M = 0.5, Prandtl-Glauert 0.1743, Kármán-Tsien (appliqué aux C_p) 0.1821 : la valeur
calculée (≈ 0.178) est dans cet intervalle, trop large pour une vérification plus fine.

**Convergence : deux pièges, corrigés** (mesurés sur 192 × 64, M = 0.8, avec l'ancien
seuil K = 0.05 et le maillage d'avant C36) :

1. **Limiteur gelé trop tôt = solution fausse.** Avec `limiter_freeze = 200` (ancien
   réglage de l'exemple), le limiteur est figé alors que le choc n'est pas encore en place
   (C_l = 0.296 à l'itération 200) : les résidus tombent ensuite à 1e-10, mais vers
   **C_l = 0.3238 (−3.4 %)**. Le limiteur de Venkatakrishnan converge ici sans être gelé ;
   ne geler (`limiter_freeze`) que si les résidus cyclent, et seulement une fois les
   efforts stabilisés.
2. **Plafond de CFL réduit pendant le démarrage.** Le schéma implicite divisait le
   plafond de CFL par 2 dès que les résidus stagnaient 25 itérations — ce qui arrive
   normalement au démarrage, pendant que le choc se déplace. Le CFL tombait à 6.25 et
   n'en remontait pas : pas de convergence en 3 000 itérations. Le plafond n'est plus
   réduit que si la solution **oscille** pendant la stagnation :
   ‖Q_n − Q_début‖ / Σ‖ΔQ_k‖ < 0.2 (mesuré : 0.38 à 0.92 aux stagnations du démarrage,
   0.03 à 0.11 dans le vrai cycle limite à CFL 100 ; seuil calibré sur ce cas et sur la
   plaque plane seulement). `cfl_cuts = 0` supprime toute réduction.

| Pilotage du CFL (limiteur non gelé) | C_l à ±0.001 dès l'itération | résidus < 1e-6 dès |
|---|---:|---:|
| ancienne règle, plafond 50 (réduit à 6.25) | non atteint en 1 500 | non atteint en 1 500 |
| CFL fixe 25 | 690 | non atteint en 1 000 (3e-6) |
| CFL fixe 50 | 390 | 630 |
| CFL fixe 100 | 250 | jamais (cycle limite, ~3e-3) |
| **nouvelle règle, plafond 100 (exemple)** | **250** | **510** |

Test de non-régression : `test_implicit_cfl_cap_kept_during_transonic_startup` (échoue
avec l'ancienne règle : 2 réductions en 120 itérations).

### 3.6 Critères d'arrêt (mesuré le 2026-12-22)

« Convergé » est annoncé dans deux cas :

- **résidus** : les quatre résidus relatifs sont sous `tol` **et** chaque composante de
  l'effort de chaque paroi est restée à `forces_check` = 1e-4 près (relatif) de sa valeur
  actuelle sur le dernier quart des itérations. Tant que ce n'est pas le cas, le calcul continue (journal :
  « résidus < tol, mais efforts encore en variation »). `forces_check = 0` : résidus seuls ;
- **efforts stabilisés** (`monitor_tol`, facultatif) : même mesure avec le seuil
  `monitor_tol`, sur les max(`monitor_window` = 200, un quart des itérations) dernières.

Pas d'arrêt pendant la phase d'ordre 1 (`first_order_iter`).

Mesure : 52 historiques (3 exemples ; NACA 0012 et 4412, M = 0.3 à 0.8, α = 0 à 5°,
maillages de 442 à 12 288 cellules, Euler et laminaire ; cylindre, canal à bosse, plaque,
rampe ; implicite, RK3, RK5), menés à des résidus de 1e-11 (quatre s'arrêtent entre 1e-10
et 3e-7 ; cinq en cycle limite : moyenne du dernier dixième) ; critères appliqués après coup, 20
calculs complets refaits (mêmes arrêts, à 2 itérations près). Erreur : écart relatif de C_d
et C_l à la valeur finale.

| Critère | Avant | Maintenant | Itérations (moyenne) |
|---|---|---|---:|
| `tol = 1e-5` | 22 cas sur 48 à plus de 1e-3 ; pire : C_d 2.1 %, C_l 1.4 % | ≤ 1e-4 (C_d et C_l) | × 1.69 |
| `tol = 1e-6` (défaut) | 2 cas sur 47 à plus de 1e-3 (C_d d'Euler subsonique, 2.1e-3) | ≤ 3.3e-5 (C_d et C_l) | × 1.32 |
| `monitor_tol` de 1e-3 à 1e-5 | erreur jusqu'à 114 × `monitor_tol` en RK3 (C_l −11 % à 1e-3), 780 × sur un cycle limite | ≤ 2.1 × `monitor_tol` ; pas de déclenchement sur les cycles limites | × 1.31 à 1.57 |

Sur les exemples : NACA 317 → 387 itérations, plaque 266 → 347, rampe 722 (inchangé).

Pourquoi un quart des itérations et pas une fenêtre fixe : la convergence demande 50
itérations (rampe, implicite) à 45 000 (plaque 960 cellules, RK3). Sur 200 itérations d'un
calcul RK3 lent, l'effort varie jusqu'à 17 fois moins que son erreur ; sur la moitié des
itérations, un calcul implicite rapide double sa durée. Avec un huitième, un cycle limite
(NACA M = 0.7, α = 4°, RK3, 96 × 32) est encore déclaré convergé à `monitor_tol = 1e-3`.

Chaque composante est jugée relativement à elle-même (plancher : 3 % de l'effort de la paroi
et un coefficient de 1e-3, pour la portance nulle d'un corps symétrique). Juger la norme de
l'effort coûte 5 % d'itérations de moins, mais laisse jusqu'à 1.9e-4 d'erreur sur C_l.

Limites : les champs loin des parois ne sont pas contrôlés. Sans paroi, seuls les résidus
comptent.

### 3.7 Faibles nombres de Mach (`low_mach`, C62)

Avec le flux d'origine de Roe ou de HLLC, la dissipation sur le saut de vitesse normale vaut ρ c Δq/2,
sans rapport avec ρ U² quand M → 0 : l'erreur grandit comme 1/M. Ce saut est maintenant multiplié par le
Mach local ; à la paroi, la réduction n'agit que sous un Mach local de 0.5. `low_mach = false` rend le
flux d'origine. NACA 0012 en fluide parfait, α = 1.25°, O 96 × 32 (C_d exact : 0) :

| M | C_d, flux d'origine | C_d, `low_mach` | C_l, flux d'origine | C_l, `low_mach` | Itérations (`low_mach`) |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 0.00125 | 0.00067 | 0.1749 | 0.1753 | 159 |
| 0.3 | 0.00178 | 0.00063 | 0.1559 | 0.1563 | 212 |
| 0.2 | 0.00249 | 0.00062 | 0.1513 | 0.1518 | 296 |
| 0.1 | 0.00458 | 0.00061 | 0.1492 | 0.1492 | 591 |
| 0.05 | 0.00857 | 0.00061 | 0.1496 | 0.1486 | 1 276 |

En laminaire, comparé au solveur incompressible sur le même maillage :

| Cas | Incompressible | M = 0.05, flux d'origine | M = 0.05, `low_mach` | M = 0.1 | M = 0.3 |
|---|---:|---:|---:|---:|---:|
| NACA 0012, Re = 1 000, 4°, 48 mailles : C_l | 0.2400 | 0.3374 (+41 %) | 0.2485 (+3.5 %) | 0.2473 | 0.2446 |
| idem, 96 mailles : C_l | 0.2196 | 0.2775 (+26 %) | 0.2242 (+2.1 %) | 0.2238 | 0.2217 |
| idem, 96 mailles : C_d | 0.1267 | 0.1439 (+14 %) | 0.1284 (+1.3 %) | 0.1285 | 0.1305 |
| Cylindre Re = 20, 96 mailles : C_d | 2.0113 | 2.0948 (+4.2 %) | 2.0126 (+0.1 %) | 2.0164 | 2.0631 |

L'écart restant sur le profil diminue avec le maillage (3.5 → 2.1 % sur C_l) : les deux solveurs n'ont
pas le même schéma. Le coût, lui, augmente quand M diminue : 145, 409 et 1 009 itérations à M = 0.3,
0.1 et 0.05 (NACA laminaire, 96 mailles), contre 29 en incompressible.

### 3.8 Sillage et champ lointain (C62)

Les invariants de Riemann prennent le déficit de vitesse Δu d'un sillage pour une onde de pression
ρ c Δu/2, ce qui freine sa sortie. En stationnaire, les faces sortantes subsoniques d'un champ lointain
imposent maintenant la pression amont (corrigée du tourbillon et de la source). Cylindre à Re = 20,
64 mailles autour, C_d selon la distance R du champ lointain (en diamètres) :

| | R = 20 | R = 40 | R = 80 | écart 20 / 80 |
|---|---:|---:|---:|---:|
| incompressible | 2.0336 | 2.0162 | 2.0103 | 1.2 % |
| M = 0.1, avant C62 | 2.1096 | 2.0570 | 2.0358 | 3.6 % |
| M = 0.1 | 2.0359 | 2.0243 | 2.0204 | 0.8 % |
| M = 0.4, avant C62 | 2.2044 | 2.1533 | 2.1331 | 3.3 % |
| M = 0.4 | 2.1246 | 2.1198 | 2.1181 | 0.3 % |

En fluide parfait sans correction de tourbillon (`vortex = "none"`), la pression imposée faisait moins
bien : les invariants y sont gardés. En instationnaire aussi, pour laisser sortir les ondes.

### 3.9 Corps épais en supersonique (`shock_fix`, C62)

Cylindre complet en fluide parfait, O 64 × 32, champ lointain à 6 diamètres du centre, implicite
(`cfl = 2`, `cfl_max = 50`). Jusqu'à C61, tous ces calculs s'arrêtaient dès les premières itérations.
Pression d'arrêt exacte : formule de Rayleigh ; distance du choc : corrélation de Billig (approchée).

| M | Flux | p d'arrêt / p∞ (exact) | Choc devant le corps, en rayons (Billig) | C_d | Itérations | Sans `shock_fix` : p d'arrêt ; C_l ; convergé |
|---:|---|---:|---:|---:|---:|---|
| 2 | Roe | 5.617 (5.640) | 1.33 (1.24) | 1.450 | 369 | 5.643 ; −0.005 ; oui |
| 2 | HLLC | 5.617 | 1.33 | 1.450 | 324 | 5.655 ; −0.005 ; oui |
| 3 | Roe | 12.133 (12.061) | 0.69 (0.65) | 1.348 | > 2 000 | 12.015 ; +0.016 ; oui |
| 3 | HLLC | 12.134 | 0.69 | 1.348 | > 2 000 | 12.874 ; +0.004 ; non |
| 6 | Roe | 45.996 (46.815) | 0.45 (0.44) | 1.266 | 405 | 45.903 ; +0.005 ; non |
| 6 | HLLC | 45.993 | 0.45 | 1.266 | 1 008 | 48.333 ; −0.002 ; non |

C_l (exact : 0) : au plus 1.4·10⁻⁶ avec `shock_fix`. **À M = 3 sur ce maillage, les résidus plafonnent vers
10⁻⁵** : « non convergé » est annoncé, alors que la pression d'arrêt et C_l ne bougent plus ; avec 42 couches au
lieu de 32, le calcul converge (676 itérations en Roe, 415 en HLLC ; p d'arrêt 11.96). M = 10 converge aussi sur ce second
maillage (532 itérations, p d'arrêt 126.7).

`shock_fix` mélange le flux HLL sur les faces des mailles où la pression fait plus que tripler entre une
maille et ses voisines, complètement si elle est multipliée par 5. Un profil transsonique n'y arrive pas
(choc à M = 0.8 : ≈ 2.4), une rampe à M = 2 non plus (1.7).

## 4. Performances (un cœur)

Machine de développement (4 cœurs logiques Intel Xeon 2.1 GHz virtualisés), un seul
calcul à la fois ; mémoire = maximum résident du processus (Python et bibliothèques
compris, ~120 Mo).

| Cas | Cellules | Schéma | ms / itération | µs / itération / cellule | Mémoire |
|---|---:|---|---:|---:|---:|
| NACA 0012 (Euler) | 3 072 | implicite | 23.8 | 7.7 | 144 Mo |
| NACA 0012 (Euler) | 12 288 | implicite | 98.7 | 8.0 | 200 Mo |
| NACA 0012 (Euler) | 49 152 | implicite | 449 | 9.1 | 422 Mo |
| NACA 0012 (Euler) | 12 288 | RK3 (pas local) | 44.2 | 3.6 | 151 Mo |
| Plaque plane (Navier-Stokes) | 3 840 | implicite | 34.9 | 9.1 | 149 Mo |
| Plaque plane (Navier-Stokes) | 3 840 | RK3 (pas local) | 19.3 | 5.0 | 131 Mo |

Une itération implicite coûte ~2 itérations RK3 (assemblage de la jacobienne, GMRES),
mais il en faut beaucoup moins : NACA 96 × 32 convergé (résidus < 1e-6) en 213
itérations implicites (~5 s) contre 16 136 itérations RK3 (177 s, mesuré avec un autre
calcul en parallèle ; ancien seuil `venkat_k` = 0.05). Durées totales de l'exemple
(implicite, `venkat_k` = 0.3, résidus < 1e-8, machine libre, 2026-10-03) : 50 s pour
12 288 cellules (452 itérations ; 112 s et 1 011 itérations avec l'ancien seuil 0.05, même
jour), 6 min 50 s pour 49 152 cellules (868 itérations ; ~13 min avant). Depuis C62 (26 décembre
2026, trois calculs à la fois sur 4 cœurs) : 41 s et 451 itérations ; 9 min et 955 itérations.

## 5. Limites

1. **Pas de turbulence** (ni RANS ni LES), **pas d'axisymétrique**, **CPU seulement**,
   gaz parfait. Un écoulement compressible turbulent (profil à Reynolds de vol, tuyère
   réelle) n'est pas calculable.
2. **Transsonique (NACA 0012, M = 0.8)** : C_l à −0.2 % et C_d à −0.4 % (384 × 128) d'une
   référence **lue seulement dans un extrait** (§ 3.5). Chocs vers x = 0.64 (extrados) et 0.34 (intrados),
   comme dans la littérature (≈ 0.6 et ≈ 0.35) ; forme de C_p non comparée point par point.
   Maillage en C de 384 × 128 : deux solutions possibles, C_l 0.346 ou 0.355 (§ 3.5).
   Le résultat dépend un peu de la définition du bord de fuite (ouvert : +1.3 % sur C_l) ; le
   seuil du limiteur compte pour 0.15 % au plus (§ 3.5).
3. **`limiter_freeze`** : un gel avant que la solution soit établie donne une solution
   convergée mais fausse, sans que les résidus le signalent (§ 3.5).
4. **Pilotage du CFL implicite** calibré sur deux cas (NACA transsonique, plaque plane).
   Si les résidus cyclent : baisser `cfl_max` ; `cfl_cuts` règle le nombre de réductions
   automatiques.
5. **Plaque plane** : C_f −1.9 % près du bord de fuite sur le maillage fin (sortie placée au bord
   de fuite, § 3.3).
6. **Bas Mach** : précis depuis C62 (§ 3.7), mais **lent** : pas de préconditionnement du pas de
   temps, donc de plus en plus d'itérations quand M diminue (profil à Re = 1 000, 96 mailles :
   145, 409 et 1 009 itérations à M = 0.3, 0.1 et 0.05). En dessous de M ≈ 0.3, le solveur incompressible reste le
   bon outil : 29 itérations sur le même maillage.
7. **Coût** : ~8-9 µs par itération et par cellule en implicite ; au-delà de ~50 000
   cellules, compter plus de 10 minutes par calcul stationnaire.
8. **Le limiteur dépend un peu des axes** : il agit sur chaque composante de la vitesse
   séparément. Le même cas tourné de 37°, à convergence (résidus à 1e-8), s'écarte dans une
   maille isolée de 1.3 % (rampe M = 2, pression) ou de 0.6 % (plaque plane, vitesse), mais
   de 0.004 % et 0.0002 % en moyenne ; sans limiteur, de 1e-13 et 3e-8. Le seuil par défaut
   est `venkat_k = 0.05` ; les cas à chocs forts (rampe M = 2, Sod) n'ont pas été mesurés avec
   0.3, employé pour les profils.
9. **Couverture de la validation** : pas de cas visqueux avec choc (interaction choc /
   couche limite), un seul cas instationnaire (Sod).
10. **Instationnaire** : pas de correction du champ lointain (ni vitesse induite, ni pression imposée
    aux faces sortantes) : un sillage y est freiné comme avant C62 (§ 3.8). Placer la frontière loin.
11. **Corps épais en supersonique** (§ 3.9) : validés en fluide parfait seulement, pression d'arrêt et
    distance du choc ; le culot d'un écoulement sans viscosité n'a pas de référence.
