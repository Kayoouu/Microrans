# Repère tournant (`[rotation]`)

Pour un écoulement vu d'une machine qui tourne (canal de refroidissement d'une aube, disque, conduite sur
un rotor) : le maillage tourne avec la machine, le calcul se fait dans son repère. Incompressible, 2D plan et
3D, vitesse de rotation constante, stationnaire ou en temps.

**Où en est le projet « trou radial tournant »** (26 décembre 2026) : étape 1 sur 5, le repère tournant
**laminaire et sans thermique**. La turbulence en rotation (étape 2) et la flottabilité centrifuge (étape 3)
ne sont ni programmées ni validées : ne pas se servir des résultats turbulents ou thermiques avec
`[rotation]` pour l'instant (un avertissement le rappelle en turbulent).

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

Refusés, avec un message : axisymétrique (utiliser `swirl`, repère fixe), champ lointain `farfield` (un
écoulement uniforme n'est pas une solution dans un repère tournant), compressible.

## 2. Ce qui est résolu

∂U/∂t + ∇·(UU) = −∇p + ∇·τ − 2 Ω×U − Ω×(Ω×r)

- **Force centrifuge** : à masse volumique constante, elle dérive d'un potentiel, ½|Ω×r|². Le solveur
  calcule la pression réduite p − ½|Ω×r|² : elle est donc prise en compte **exactement**, sans erreur de
  maillage, quelle que soit la vitesse de rotation.
- **Force de Coriolis** : implicite. Les composantes de la vitesse sont résolues ensemble (BiCGStab,
  préconditionné par l'inverse exact du bloc de chaque maille), ou dans la matrice du solveur couplé (2D). Reprise
  de l'itération précédente, elle amplifierait les oscillations d'inertie.
- **Schémas explicites** : 2ΩΔt entre dans la limite de stabilité (`adjust_dt`, choix automatique, message).

## 3. Validation

Tous les chiffres : 26 décembre 2026, `python tools/validation/repere_tournant.py`.

**Rotation solide.** Boîte tournant avec son fluide : vitesse relative nulle et p = ½|Ω×r|² à l'arrondi près
(2D à Ω = 20, 3D autour de l'axe (1, 2, −1)). Fluide au repos dans le repère fixe, parois absolues (2D,
Ω = 1, ν = 0.05) : écart de vitesse 2.7e-4, 3.3e-5, 4.2e-6 sur 8², 16², 32² (ordre 3).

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
| 32 × 8 | 1.7 / 1.6 % | 6.4 / 7.0 % | +5.0 / +4.8 % |
| 64 × 16 | 0.44 / 0.43 % | 1.7 / 1.8 % | +2.8 / +2.8 % |
| 128 × 32 | 0.11 / 0.11 % | 0.43 / 0.46 % | +1.5 / +1.5 % |

Le couple ne converge qu'à l'ordre 1, dans les deux repères : l'écart vaut environ la hauteur de la première
maille divisée par le rayon (défaut connu, sans rapport avec la rotation ; négligeable avec des couches fines).

**Cavité 2D fermée** (Re = 100) : à masse volumique constante, Coriolis ne change que la pression ; la
vitesse doit rester celle de Ω = 0. Écart maximal, rapporté à la vitesse de la paroi :

| Ω L / U | 16² | 32² | 64² |
|---:|---:|---:|---:|
| 1 | 2.2 % | 0.53 % | 0.13 % |
| 10 | 19 % | 5.4 % | 1.3 % |
| 100 | 56 % | 34 % | 13 % |

L'erreur décroît à l'ordre 2 mais grandit avec Ω : **à rotation forte (Ω L / U > 10), il faut un maillage fin**.

**Oscillation d'inertie** (3D, axe (1, 2, 2)/3, solution exacte) : ordre 0.91 (Euler), 1.96 (BDF2), 1.99
(Crank-Nicolson), 2.09, 3.05, 4.11 (RK2, RK3, RK4), 2.07 (AB2) : l'ordre de chaque schéma est conservé.

**Disque tournant dans un cylindre fermé** (R = H, Re = 100), 3D contre le calcul axisymétrique 64² ; écart
quadratique moyen, rapporté à la vitesse du bord du disque :

| Maillage 3D | Repère | u_z | u_r | u_θ |
|---|---|---:|---:|---:|
| 4 908 prismes | tournant / fixe | 0.24 / 0.25 % | 0.26 / 0.23 % | 0.74 / 0.75 % |
| 17 928 prismes | tournant / fixe | 0.11 / 0.12 % | 0.12 / 0.09 % | 0.34 / 0.33 % |

Référence calculée par le même code (axisymétrique) : c'est une vérification croisée, pas une référence
extérieure. Coût : 1.4 à 1.6 fois plus d'itérations et 1.6 à 2.2 fois plus de temps que dans le repère fixe.

**En temps** : cavité, Taylor-Couette, canal et conduite 3D tournants rejoignent leur calcul stationnaire (écart
≤ 3e-8) en Euler, BDF2, Crank-Nicolson, RK3 et AB2.

## 4. Pas validé, ou limites

1. **Turbulence** : les modèles ignorent la rotation (amplification d'un côté du canal, amortissement de
   l'autre). Étape 2.
2. **Thermique** : la flottabilité centrifuge (air chaud poussé vers l'axe) n'existe pas encore : avec `[energy]`,
   seule la pesanteur imposée agit. Étape 3.
3. **Rotation très forte** : conduite carrée tournante, 20² mailles, Ω D / U ≈ 35 : pas convergée en 1 500
   itérations (résidus 1e-4 ; débit à 0.06 % près selon la tolérance linéaire). À Ω D / U ≤ 3.5 : autant d'itérations que sans rotation.
   Une aube est vers 0.1 à 0.5.
4. **Vitesse de rotation constante** ; pas d'interface entre une zone fixe et une zone tournante.
5. **Pas de comparaison avec une expérience** à ce stade.
