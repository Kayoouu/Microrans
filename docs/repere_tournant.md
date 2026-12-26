# Repère tournant (`[rotation]`)

Pour un écoulement vu d'une machine qui tourne (canal de refroidissement d'une aube, disque, conduite sur
un rotor) : le maillage tourne avec la machine, le calcul se fait dans son repère. Incompressible, 2D plan et
3D, vitesse de rotation constante, stationnaire ou en temps.

**Où en est le projet « trou radial tournant »** (26 décembre 2026) : étapes 1 (repère tournant) et 2 (canal et
conduite en rotation, laminaires puis turbulents) sur 5. **La thermique en rotation (étape 3) n'est ni programmée ni
validée** : avec `[energy]`, l'air chaud n'est pas poussé vers l'axe. En turbulent, les écarts avec les références
sont de 3 à 7 % sur le frottement avec SST (§ 3.6) ; ces références n'ont été lues que dans des extraits (§ 4).

## 1. Écrire un cas

```toml
[rotation]
omega = [0.0, 0.0, 100.0]     # rad/s ; 3D : [Ωx, Ωy, Ωz] ; 2D : un nombre (axe z, sens trigonométrique positif)
# rpm = 955                   # au lieu d'omega : tours par minute ; en 3D, axis = [0, 0, 1]
center = [0.0, 0.0, 0.0]      # un point de l'axe (défaut : l'origine)

[boundary.entree]
type = "inlet"
U = [1.0, 0.0, 0.0]           # vitesse RELATIVE, vue de la machine (défaut)

[boundary.carter]
type = "wall"
frame = "absolute"            # paroi qui ne tourne pas : U (ici 0) est donnée dans le repère fixe
```

| Grandeur | Sens |
|---|---|
| `U` (conditions, résultats, sondes) | vitesse relative ; `U_absolute` (VTK) = U + Ω×r |
| paroi sans `U` | tourne avec la machine |
| `frame = "absolute"` (paroi, entrée à `U` imposée) | `U` donnée dans le repère fixe |
| `p` (conditions, efforts, sondes, figures) | pression statique (divisée par ρ), centrifuge comprise |
| `p0` (`pressure_inlet`) | pression totale relative : p + ½\|U relative\|² |
| `p_reduced` (VTK) | p − ½\|Ω×r\|² : la pression qui met le fluide en mouvement |

`p` croît comme ½Ω²r² : sur une figure, cette part masque souvent le reste ; regarder alors `p_reduced`.

**Sortie d'une conduite qui tourne** : écrire `p_mean = 0.0` au lieu de `p = 0.0`. Coriolis crée une différence de
pression en travers de la conduite ; une pression uniforme en sortie la contredit et déforme l'écoulement près de
la sortie. Avec `p_mean`, seule la moyenne est imposée (un avertissement le propose).

**Conduite longue sans entrée ni sortie** : maillage `type = "disk"` (section ronde en quadrilatères) extrudé d'une
maille, périodique en z, et `body_force` (gradient de pression moteur).

**Turbulence** : prendre `model = "sst"`. Avec `[rotation]`, SST et Spalart-Allmaras reçoivent d'office la correction de
rotation de Spalart et Shur (`[physics.model_options] rotation_correction = false` pour l'enlever) : la rotation
renforce la turbulence près d'une paroi du canal et l'amortit près de l'autre. Le champ `f_rotation` (VTK) montre où
elle agit : 1, sans effet. Les autres modèles (k-ε, k-ω, transition) ignorent la rotation ; un avertissement le dit.

Refusés, avec un message : axisymétrique (utiliser `swirl`, repère fixe), champ lointain `farfield` (un
écoulement uniforme n'est pas une solution dans un repère tournant), compressible.

## 2. Ce qui est résolu

∂U/∂t + ∇·(UU) = −∇p + ∇·τ − 2 Ω×U − Ω×(Ω×r)

- **Force centrifuge** : à masse volumique constante, elle dérive d'un potentiel, ½|Ω×r|². Le solveur
  calcule la pression réduite p − ½|Ω×r|² : elle est donc prise en compte **exactement**, sans erreur de
  maillage, quelle que soit la vitesse de rotation.
- **Force de Coriolis** : calculée avec les débits des faces et intégrée de maille en maille. En 2D, elle vaut alors
  exactement la différence de 2Ωψ (ψ, fonction de courant) : la pression l'équilibre sans erreur, et la vitesse
  d'un écoulement 2D fermé ne dépend plus de Ω, comme elle le doit. La première version (−2Ω×U au centre des
  mailles, C63, publiée quelques heures) laissait une fausse force le long d'un canal : 6.6 % de la force motrice.
- **Solveur couplé (2D)** : la pression suit la variation de 2Ωψ à chaque itération ; le nombre d'itérations ne
  dépend pas de Ω.
- **SIMPLEC (3D)** : Coriolis implicite, les trois composantes résolues ensemble (BiCGStab, préconditionné par l'inverse
  exact du bloc de chaque maille). Le pseudo-pas de temps est borné par 1 / 2Ω ; la solution convergée n'en
  dépend pas (écart ≤ 5e-7).
- **Turbulence** : production calculée avec la vorticité absolue (rot U + 2Ω) dans Spalart-Allmaras, et multipliée par la
  fonction f_r1 de Spalart et Shur, bornée à [0 ; 1.25] pour SST (Smirnov et Menter 2009).
- **Schémas explicites** : 2ΩΔt entre dans la limite de stabilité (`adjust_dt`, choix automatique, message).

## 3. Validation

Tous les chiffres : 26 décembre 2026, `python tools/validation/repere_tournant.py` (§ 3.1 à 3.4),
`conduite_tournante.py` (§ 3.5, 3.7) et `canal_tournant.py` (§ 3.6, 3.8).

### 3.1 Solutions exactes

**Rotation solide.** Boîte tournant avec son fluide : vitesse relative nulle et p = ½|Ω×r|² à l'arrondi près
(2D à Ω = 20, 3D autour de l'axe (1, 2, −1)). Fluide au repos dans le repère fixe, parois absolues (2D,
Ω = 1, ν = 0.05) : écart de vitesse 3.0e-4, 3.3e-5, 4.2e-6 sur 8², 16², 32² (ordre 3).

**Couche d'Ekman** (solution exacte ; paroi, symétrie à 6 δ, δ = √(ν/Ω)) :

| Mailles sur 6 δ | Erreur max de vitesse | Ordre | Erreur de frottement |
|---:|---:|---:|---:|
| 12 | 0.85 % | | 1.39 % |
| 24 | 0.32 % | 1.4 | 0.34 % |
| 48 | 0.10 % | 1.7 | 0.10 % |
| 96 | 0.029 % | 1.8 | 0.03 % |

Mêmes valeurs pour une paroi normale à x, y ou z.

**Taylor-Couette** (solution exacte ; intérieur r = 0.5 à Ω = 1, extérieur r = 1 fixe), calculé dans le repère du
cylindre intérieur puis dans le repère fixe :

| Maillage | Vitesse, tournant / fixe | Pression, tournant / fixe | Couple, tournant / fixe |
|---|---:|---:|---:|
| 32 × 8 | 1.7 / 1.6 % | 7.0 / 7.0 % | +5.0 / +4.8 % |
| 64 × 16 | 0.44 / 0.43 % | 1.8 / 1.8 % | +2.8 / +2.8 % |
| 128 × 32 | 0.11 / 0.11 % | 0.46 / 0.46 % | +1.5 / +1.5 % |

Le couple ne converge qu'à l'ordre 1, dans les deux repères : l'écart vaut environ la hauteur de la première
maille divisée par le rayon (défaut connu, sans rapport avec la rotation ; négligeable avec des couches fines).

### 3.2 Écoulement 2D fermé : la vitesse ne doit pas dépendre de Ω

Cavité entraînée, Re = 100, 16² à 64², Ω L / U = 1, 10 et 100 : écart maximal de vitesse avec Ω = 0 inférieur à 1e-9,
en 17 à 21 itérations (solveur couplé). Première version (C63) : 0.13 à 2.2 % à Ω L / U = 1, 13 à 56 % à 100.

### 3.3 Oscillation d'inertie : ordre en temps

**Oscillation d'inertie** (3D, axe (1, 2, 2)/3, solution exacte) : ordre 0.91 (Euler), 1.96 (BDF2), 1.99
(Crank-Nicolson), 2.09, 3.05, 4.11 (RK2, RK3, RK4), 2.07 (AB2) : l'ordre de chaque schéma est conservé.

### 3.4 Disque tournant dans un cylindre fermé

R = H, Re = 100, 3D contre le calcul axisymétrique 64² ; écart quadratique moyen, rapporté à la vitesse du bord du disque :

| Maillage 3D | Repère | u_z | u_r | u_θ |
|---|---|---:|---:|---:|
| 4 908 prismes | tournant / fixe | 0.41 / 0.25 % | 0.55 / 0.23 % | 1.0 / 0.75 % |
| 17 928 prismes | tournant / fixe | 0.16 / 0.12 % | 0.21 / 0.09 % | 0.41 / 0.33 % |

Sur des triangles extrudés, le repère tournant est donc 1.2 à 2.4 fois moins précis que le repère fixe (la première
version, C63, faisait jeu égal) : c'est le prix du calcul de Coriolis par les débits. L'écart décroît à l'ordre 2 environ.
Référence calculée par le même code (axisymétrique) : c'est une vérification croisée, pas une référence
extérieure. Coût : 1.4 à 1.6 fois plus d'itérations et 1.9 à 2.3 fois plus de temps que dans le repère fixe.

**En temps** : un canal tournant (sortie `p_mean`) rejoint son calcul stationnaire à 4e-11 près en Euler, BDF2,
Crank-Nicolson, RK3 et AB2.

### 3.5 Conduite ronde tournante, laminaire établi

Axe de rotation perpendiculaire à la conduite. Référence : un code spectral écrit à part (Tchebychev × Fourier, Newton,
dans `conduite_tournante.py`), indépendant de sa propre grille et exact sur Poiseuille (3e-14).
λ / λ₀ : frottement rapporté à celui de la conduite immobile au même Re ; K_l = (2Ωd²/ν)(U d/ν).

| K_l | Re | λ/λ₀ spectral | loi d'Ito et Nanbu | débit, microrans − spectral : 320 / 720 / 1 280 mailles | vitesse secondaire (rms) |
|---:|---:|---:|---:|---:|---:|
| 1e3 | 100 | 1.051 | 1.086 | −0.15 / −0.07 / −0.04 % | −0.86 / −0.50 / −0.30 % |
| 1e5 | 1 000 | 1.988 | 1.987 | +2.11 / +0.68 / +0.33 % | −0.11 / −0.66 / −0.48 % |

Le frottement n'est pas uniforme sur le tour : de 0.83 à 1.18 fois sa moyenne à K_l = 1e3, de 0.41 à 1.47 fois à K_l = 1e5.
Les coefficients de la loi d'Ito et Nanbu (1971) sont cités de mémoire.

### 3.6 Canal plan tournant, turbulent (Re_b = 20 000)

Vitesse de frottement de chaque paroi, divisée par celle du canal immobile. Simulation directe (DNS) : Brethouwer,
valeurs relevées dans des extraits de l'article, pas dans l'article.

| 2Ωh/U | Paroi | SST (64 / 128 mailles) | SA (64 / 128) | sans correction, SST | sans correction, SA | DNS |
|---:|---|---:|---:|---:|---:|---:|
| 0.15 | instable | 1.028 / 1.029 | 0.991 / 0.992 | 1.000 | 0.970 | non trouvé |
| 0.15 | stable | 0.769 / 0.769 | 0.708 / 0.711 | 1.000 | 1.046 | 0.825 |
| 0.45 | instable | 0.924 / 0.922 | 0.787 / 0.789 | 1.000 | 1.004 | 0.988 |
| 0.45 | stable | 0.575 / 0.576 | 0.385 / 0.386 | 1.000 | 1.122 | 0.594 |

- **SST corrigé : 3 à 7 % sous la DNS.** Sans correction, il ne voit pas la rotation : + 21 % et + 68 % sur la paroi stable.
- **SA corrigé : bon sens, mais 14 % (0.15) et 35 % (0.45) trop bas sur la paroi stable, 20 % sur l'autre (0.45)** :
  préférer SST.
- **À 2Ωh/U = 0.9, SST ne converge pas** (SA converge).
- Bilan : la somme des frottements égale la force motrice (1.0000).

### 3.7 Conduite ronde tournante, turbulente (Re = 20 000, y⁺ ≈ 0.7, 832 mailles)

λ / λ₀ contre la loi expérimentale d'Ito et Nanbu (de mémoire). λ₀ calculé : 0.02531 (SST), 0.02690 (SA) ; Blasius : 0.02661.

| 2Ωd/U | loi | SST | SST sans correction | SA |
|---:|---:|---:|---:|---:|
| 0.1 | 1.117 | 1.140 | 1.128 | 1.080 |
| 0.25 | 1.235 | 1.266 | 1.231 | 1.171 |
| 0.5 | 1.346 | 1.385 | 1.350 | 1.276 |

Dans une conduite, l'écoulement secondaire créé par Coriolis domine : la correction de rotation n'améliore pas le
frottement moyen (SST : 2 à 3 % au-dessus de la loi avec, 0.3 à 1 % sans). Un seul maillage : l'erreur de
maillage n'est pas chiffrée.
1 630 à 2 138 itérations, 29 à 71 s par point (machine virtuelle, quatre calculs en parallèle).

### 3.8 Le même écoulement turbulent dans deux repères

Couette circulaire (cylindre intérieur Ω = 1, extérieur fixe, Re ≈ 25 000), SST, couple intérieur calculé dans le repère fixe
puis dans le repère tournant ; l'écart doit être nul :

| Mailles sur le tour | sans correction | avec correction |
|---:|---:|---:|
| 32 | −14 % | −33 % |
| 64 | −1.9 % | −4.9 % |
| 128 | −0.1 % | −0.5 % (un des deux calculs pas au bout de sa convergence) |

L'écart vient du maillage et s'annule quand on le raffine : **il faut au moins 64 mailles sur un tour** quand toute la
vitesse vient de la rotation. Spalart-Allmaras n'a pas convergé sur ce cas en 4 000 itérations.

## 4. Pas validé, ou limites

1. **Thermique** : la flottabilité centrifuge (air chaud poussé vers l'axe) n'existe pas encore : avec `[energy]`,
   seule la pesanteur imposée agit. Étape 3.
2. **Références non lues à la source** : DNS de Brethouwer, coefficients d'Ito et Nanbu et constantes de la correction
   de rotation viennent d'extraits de moteur de recherche ou de mémoire (articles inaccessibles depuis la machine
   de développement). La forme de D⁴ utilisée dans Spalart-Allmaras, (½(S² + W²))², n'a pas pu être vérifiée.
   **Aucune comparaison directe avec une expérience.**
3. **Conduite turbulente avec entrée** (trou court) : pas validée ; seul l'écoulement établi l'est.
4. **Rotation très forte** : SST ne converge pas dans un canal à 2Ωh/U ≥ 0.9. SIMPLEC (3D) converge jusqu'à Ω D / U = 20 dans
   un conduit carré laminaire (364 itérations) ; il ralentit quand Ω augmente (cavité 2D à Ω L / U = 100 : pas
   convergée en 1 500 itérations ; le solveur couplé y met 17 à 21). Une aube est vers 0.1 à 0.5.
5. **Canal turbulent périodique en SIMPLEC** : 3 400 (SST) et 4 800 itérations (SA) à 2Ωh/U = 0.45 sur 48 mailles ;
   le solveur couplé en met 800 à 900 sur 64 mailles.
6. **Correction de rotation** : pas en axisymétrique ; terme ∂S/∂t négligé en instationnaire ; inactive dans les
   mailles de paroi avec lois de paroi (non validé avec elles).
7. **Triangles extrudés** : 1.2 à 2.4 fois moins précis que dans le repère fixe (§ 3.4) ; préférer des hexaèdres.
8. **Vitesse de rotation constante** ; pas d'interface entre une zone fixe et une zone tournante.
