# Repère tournant (`[rotation]`)

Pour un écoulement vu d'une machine qui tourne (canal de refroidissement d'une aube, disque, conduite sur
un rotor) : le maillage tourne avec la machine, le calcul se fait dans son repère. Incompressible, 2D plan et
3D, vitesse de rotation constante, stationnaire ou en temps.

**Où en est le projet « trou radial tournant »** (28 décembre 2026) : étapes 1 (repère tournant), 2 (canal et
conduite en rotation), 3 (thermique et flottabilité centrifuge), 4 (maillage du trou, exemple, interface) et 5 (temps et
mémoire, § 5) faites.

| | Validé ? |
|---|---|
| Laminaire : frottement, débit, température | **oui**, à moins de 0.5 % de références exactes ou indépendantes |
| Turbulent, frottement (SST) | à 1 à 7 % d'une simulation directe (§ 3.6) |
| Turbulent, chaleur, canal plan (SST) | −10 à +3 % à 2Ωh/U = 0.15, jusqu'à −26 % à 0.45 et −55 % à 0.65, rouleaux longitudinaux résolus ; −21 à −60 % à une dimension (§ 3.6) |
| Turbulent, chaleur, paroi vers laquelle Coriolis pousse l'air | trop forte de 4 à 24 % par rapport aux mesures de la NASA, conduit carré (§ 3.18) |
| Turbulent, chaleur, paroi opposée (la plus chaude) | **non** : refroidissement jusqu'à 60 % trop faible ; à encadrer par deux calculs (§ 3.18) |
| Trou rond court, entrée à arête vive, turbulent | **non** : aucune mesure trouvée (§ 3.17) |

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
**Pour la chaleur, faire deux calculs, avec et sans cette correction** : sur la paroi la plus chaude, la valeur mesurée est presque toujours entre les deux (§ 3.18).

**Chaleur** : `[energy]` avec `beta` (1/K ; gaz : 1 / T en kelvins) ajoute la flottabilité centrifuge.

```toml
[energy]
Pr = 0.71
beta = 0.0014                 # air à 700 K
T_ref = 700.0                 # température moyenne attendue
cp = 1005.0                   # J/(kg K) : échauffement du fluide comprimé par la force centrifuge
```

- `gravity` vaut 0 par défaut en rotation : vue de la machine, la pesanteur tourne ; seule une pesanteur parallèle
  à l'axe est acceptée avec `beta`.
- Sans `cp`, l'échauffement Δ(½Ω²r²) / c_p est négligé ; un message donne sa valeur pour de l'air quand elle dépasse 1 K.
- Un message prévient si β|T − T_ref| dépasse 0.1, ou si la pression centrifuge ferait varier la masse volumique
  de plus de 10 % (les deux sont supposés petits).

**Trou radial avec son entrée** : maillage 3D `type = "hole"`, tout en hexaèdres.

```toml
[mesh]
type = "hole"
diameter = 0.01               # trou d'axe z, de z = 0 (entrée à arête vive) à z = length
length = 0.1
chamber_diameter = 0.04       # chambre cylindrique qui l'alimente, en z < 0
chamber_length = 0.02
n_side = 6                    # mailles : 4 n_side sur le tour
n_radial = 10                 # couches autour du carré central du trou
nz = 36                       # le long du trou
n_chamber = 16                # couronnes de la chambre
nz_chamber = 20
first_height = 5.3e-5         # première maille à la paroi du trou
first_dz = 4.2e-5             # première maille contre la face percée

[rotation]
rpm = 3000.0
axis = [0.0, 1.0, 0.0]        # perpendiculaire au trou
center = [0.0, 0.0, -0.25]    # l'axe passe à 0.25 m sous l'entrée : le trou va de R = 0.25 à 0.35 m
```

Frontières : `inlet` (fond de la chambre), `chamber` (sa paroi latérale), `plate` (face percée), `hole` (paroi du trou),
`outlet`. Vitesse d'entrée = vitesse voulue dans le trou × (diameter / chamber_diameter)². Le résumé donne le débit, les
pressions, la perte de charge et la température de mélange. Cas prêt à lancer : `microrans run2d trou_radial_tournant_3d`
(interface : Accueil, groupe « 3D »).

En turbulent, un seul réglage de l'exemple est à garder : `convection_turb = "linearUpwindLimited"` (ordre 2 pour k et ω ; avec `upwind`, le
défaut, la chaleur est 4.7 % plus forte sur ce maillage). `convection_U`, `relax_p` et `relax_U` n'ont plus à être donnés, quel que soit le
maillage essayé (jusqu'à 145 536 mailles). Si le calcul tourne en rond, le programme baisse seul les sous-relaxations de la vitesse et de la turbulence, et le dit
(« le calcul tourne en rond… ») ; une valeur donnée dans le fichier n'est jamais changée. **`relax_p = 0.7`, conseillé ici jusqu'au 28 décembre, est à retirer** des
fichiers de cas : à 145 536 mailles, avec `relax_U` = 0.9, il entretient l'oscillation (§ 4, point 9).

Non prévu par ce mailleur : trou incliné, congé à l'entrée, plusieurs trous, sortie dans un écoulement transversal. Pour ces formes :
Gmsh ([`maillage_3d_gmsh.md`](maillage_3d_gmsh.md)).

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
- **Triangles, maillages asymétriques** (C65) : ces forces sont calculées avec le même opérateur que le gradient de
  pression, qui les équilibre donc exactement ; avant, la vitesse d'une cavité fermée changeait de 5 % à Ω L / U = 10 et de 50 %
  à 100.
- **Flottabilité centrifuge** : −β(T − T_ref)∇φ, φ = ½|Ω×r|² (+ pesanteur) : le fluide froid est poussé vers l'extérieur, le
  chaud vers l'axe. Approximation de Boussinesq : β(T − T_ref) est négligé devant 1 partout ailleurs, y compris dans
  Coriolis. À température uniforme, la pression l'équilibre exactement (vitesse ≤ 1e-12).
- **Énergie** : avec `cp`, terme U·∇(½|Ω×r|²) / c_p : c_p T − ½Ω²r² se conserve le long d'un trou adiabatique. L'énergie
  cinétique relative et l'échauffement visqueux sont négligés.
- **Solveur couplé (2D)** : la pression suit la variation de 2Ωψ à chaque itération ; le nombre d'itérations ne
  dépend pas de Ω.
- **SIMPLEC (3D)** : Coriolis implicite, les trois composantes résolues ensemble (BiCGStab, préconditionné par l'inverse
  exact du bloc de chaque maille). Le pseudo-pas de temps est borné par 1 / 2Ω ; la solution convergée n'en
  dépend pas (écart ≤ 5e-7).
- **Turbulence** : production calculée avec la vorticité absolue (rot U + 2Ω) dans Spalart-Allmaras, et multipliée par la
  fonction f_r1 de Spalart et Shur, bornée à [0 ; 1.25] pour SST (Smirnov et Menter 2009).
- **Turbulence produite ou amortie par la flottabilité** (C68, SST, **désactivée par défaut** :
  `[physics.model_options] buoyancy_production = true`) : G_k = −β g_i u_i'T' ajouté à k, γ ω/k G_k à ω ; g : centrifuge, ou pesanteur ;
  u_i'T' = −0.3 k/ε u_i'u_j' ∂T/∂x_j (Daly et Harlow, constante de mémoire ; forme de G_k et de son terme dans ω lue dans arXiv 2512.01308). Nul dans les mailles
  de paroi avec lois de paroi. Mesuré : convection naturelle entre deux parois verticales (Ra = 2e7, `convection_naturelle.py`), Nu −21 % puis −18 % de la DNS
  (−16 puis −12 % avec `Pr_t = 0.85`) : mieux, pas juste. En rotation (conduit
  de la NASA, § 3.18), elle ne corrige qu'un point sur trois de la paroi chaude.
- **Schémas explicites** : 2ΩΔt entre dans la limite de stabilité (`adjust_dt`, choix automatique, message).

## 3. Validation

Tous les chiffres : 26 décembre 2026, `python tools/validation/repere_tournant.py` (§ 3.1 à 3.4),
`conduite_tournante.py` (§ 3.5, 3.7), `canal_tournant.py` (§ 3.6, 3.8), `thermique_tournante.py` (§ 3.9 à 3.14) et
`conduit_carre_nasa.py` (§ 3.18).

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
Triangles (h = 0.1 et 0.05) : écart ≤ 2e-10 de Ω L / U = 1 à 100 (0.5 à 50 % et 0.3 à 31 % avant C65) ; à 300, le maillage
h = 0.1 ne converge pas.

### 3.3 Oscillation d'inertie : ordre en temps

**Oscillation d'inertie** (3D, axe (1, 2, 2)/3, solution exacte) : ordre 0.91 (Euler), 1.96 (BDF2), 1.99
(Crank-Nicolson), 2.09, 3.05, 4.11 (RK2, RK3, RK4), 2.07 (AB2) : l'ordre de chaque schéma est conservé.

### 3.4 Disque tournant dans un cylindre fermé

R = H, Re = 100, 3D contre le calcul axisymétrique 64² ; écart quadratique moyen, rapporté à la vitesse du bord du disque :

| Maillage 3D | Repère | u_z | u_r | u_θ |
|---|---|---:|---:|---:|
| 4 908 prismes | tournant / fixe | 0.40 / 0.25 % | 0.47 / 0.23 % | 0.85 / 0.75 % |
| 17 928 prismes | tournant / fixe | 0.16 / 0.12 % | 0.17 / 0.09 % | 0.37 / 0.33 % |

Sur des triangles extrudés, le repère tournant est donc 1.1 à 2.0 fois moins précis que le repère fixe (la première
version, C63, faisait jeu égal) : c'est le prix du calcul de Coriolis par les débits. L'écart décroît à l'ordre 2 environ.
Référence calculée par le même code (axisymétrique) : c'est une vérification croisée, pas une référence
extérieure. Coût : 1.4 à 1.6 fois plus d'itérations et 1.9 à 2.3 fois plus de temps que dans le repère fixe.

**En temps** : un canal tournant (sortie `p_mean`) rejoint son calcul stationnaire à 4e-11 près en Euler, BDF2,
Crank-Nicolson, RK3 et AB2.

### 3.5 Conduite ronde tournante, laminaire établi

Axe de rotation perpendiculaire à la conduite. Référence : un code spectral écrit à part (Tchebychev × Fourier, Newton,
dans `conduite_tournante.py`), indépendant de sa propre grille et exact sur Poiseuille (3e-14).
λ / λ₀ : frottement rapporté à celui de la conduite immobile au même Re ; K_l = (Ωd²/ν)(U d/ν).

| K_l | Re | λ/λ₀ spectral | loi d'Ito et Nanbu | débit, microrans − spectral : 320 / 720 / 1 280 mailles | vitesse secondaire (rms) |
|---:|---:|---:|---:|---:|---:|
| 1e3 | 100 | 1.051 | 1.086 | −0.10 / −0.05 / −0.03 % | −1.72 / −0.79 / −0.45 % |
| 1e5 | 1 000 | 1.988 | 1.987 | +1.72 / +0.52 / +0.25 % | +0.93 / 0.00 / −0.06 % |

Le frottement n'est pas uniforme sur le tour : de 0.83 à 1.18 fois sa moyenne à K_l = 1e3, de 0.41 à 1.47 fois à K_l = 1e5.
Les coefficients de la loi d'Ito et Nanbu (1971) sont cités de mémoire.

### 3.6 Canal plan tournant, turbulent (Re_b = 20 000)

Vitesse de frottement de chaque paroi, divisée par celle du canal immobile. Référence : simulation directe (DNS) de
[Brethouwer](https://arxiv.org/abs/1710.10931), tableau I de l'article.

| 2Ωh/U | Paroi | SST (64 / 128 mailles) | SA (64 / 128) | sans correction, SST | sans correction, SA | DNS |
|---:|---|---:|---:|---:|---:|---:|
| 0.15 | instable | 1.028 / 1.029 | 0.991 / 0.992 | 1.000 | 0.970 | 1.107 |
| 0.15 | stable | 0.769 / 0.769 | 0.708 / 0.711 | 1.000 | 1.046 | 0.825 |
| 0.45 | instable | 0.923 / 0.921 | 0.787 / 0.789 | 1.000 | 1.004 | 0.964 |
| 0.45 | stable | 0.573 / 0.574 | 0.385 / 0.386 | 1.000 | 1.122 | 0.594 |
| 0.65 | instable | 0.811 / 0.812 | 0.650 | – | – | 0.851 |
| 0.65 | stable | 0.499 / 0.499 | 0.355 | – | – | 0.505 |
| 0.9 | instable | 0.660 / 0.660 | – | – | – | 0.677 |
| 0.9 | stable | 0.416 / 0.417 | – | – | – | 0.365 |

- **SST corrigé : 1 à 7 % sous la DNS jusqu'à 2Ωh/U = 0.65 ; à 0.9, 3 % sous la DNS d'un côté, 14 % au-dessus de l'autre.** Sans correction, il ne voit pas la rotation : + 21 % et + 68 % sur la paroi stable.
- **SA corrigé : bon sens, mais 14 à 35 % trop bas sur la paroi stable, 10 à 24 % sur l'autre** : préférer SST.
- **À 2Ωh/U = 0.9, SST converge depuis C70** (29 décembre 2026). Avant, k oscillait sans fin vers y = 0.43 h (résidu de 5e-4 encore après
  4 000 itérations, 64 mailles). C'était l'algorithme, pas l'écoulement : une sous-relaxation plus forte de la turbulence suffit, et le
  programme la choisit maintenant seul (698 itérations à force motrice fixée ; 32 mailles : résidu de 7e-6 à 1 500 itérations, pas fini).
- Bilan : la somme des frottements égale la force motrice (1.0000).
- Avant le 27 décembre, ce tableau donnait 0.988 au lieu de 0.964 (valeur prise dans un extrait de moteur de recherche).

**Chaleur, calcul à une dimension (y seul) : mauvais.** Même canal, parois à deux températures fixes, Pr = 0.71, sans flottabilité. Nombre de
Nusselt de l'article (figure 17a) : Nu d'une paroi à l'autre, Nu* de chaque côté ; écart à la DNS entre parenthèses.

| 2Ωh/U | | DNS | SST corrigé | SST sans correction | SA corrigé |
|---:|---|---:|---:|---:|---:|
| 0 | Nu* | 23.1 | 24.1 (+4 %) | – | 23.9 (+4 %) |
| 0.15 | Nu* instable | 40.7 | 31.2 (−23 %) | 24.1 (−41 %) | 30.0 (−26 %) |
| 0.15 | Nu* stable | 11.8 | 9.4 (−21 %) | 24.1 (+104 %) | 7.1 (−40 %) |
| 0.45 | Nu* instable | 44.6 | 24.1 (−46 %) | 24.1 (−46 %) | 17.8 (−60 %) |
| 0.45 | Nu* stable | 4.42 | 3.05 (−31 %) | 24.1 (+444 %) | 1.02 (−77 %) |
| 0.65 | Nu* instable | 41.2 | 16.4 (−60 %) | – | 10.0 (−76 %) |
| 0.65 | Nu* stable | 2.89 | 1.99 (−31 %) | – | 0.98 (−66 %) |

(64 mailles ; sur 128 mailles et une première maille deux fois plus fine, SST change d'au plus 1.2 %. Prandtl turbulent par défaut, C67.)

**Cause principale (C68, 29 décembre 2026) : ce calcul exclut les rouleaux longitudinaux.** La DNS montre, côté instable, de grands tourbillons
allongés dans le sens de l'écoulement ; ils transportent la chaleur vers la paroi. Un calcul en y seul ne peut pas les contenir. Refait dans la
section (x, y), périodique en travers, départ perturbé, SST corrigé, le même modèle les entretient seul. Écart à la DNS, minimum et maximum sur le
dernier tiers de 3 000 itérations (les rouleaux ne se fixent pas toujours) :

| 2Ωh/U (largeur, mailles) | | y seul, défaut (0.85) | rouleaux, défaut (Kays-Crawford) | rouleaux, `Pr_t = 0.85` |
|---|---|---:|---:|---:|
| 0.15 (3πh, celle de la DNS ; 144 × 64) | Nu* instable | −23 (−19) % | −10 % | **−5 à −4 %** |
| | Nu* stable | −21 (−15) % | −6 à −4 % | **+1 à +3 %** |
| | Nu d'une paroi à l'autre | (−24) % | −7 à −5 % | **−1 à +1 %** |
| 0.45 (3πh/8, une paire ; 24 × 64) | Nu* instable | −46 (−43) % | −14 % | **−9 %** |
| | Nu* stable | −31 (−22) % | −26 à −25 % | **−17 à −16 %** |
| | Nu d'une paroi à l'autre | (−44) % | −32 à −31 % | **−25 à −24 %** |
| 0.65 (3πh/8, une paire ; 24 × 64) | Nu* instable | −60 (−58) % | −55 à −38 % | **−53 à −34 %** |
| | Nu* stable | −31 (−20) % | −30 à −16 % | **−18 à −2 %** |
| | Nu d'une paroi à l'autre | (−50) % | −48 à −43 % | **−41 à −35 %** |

Frottement (u_τ, paroi instable ; stable), le même pour les deux réglages : −3 à −2 % ; 0 à +1 % (0.15), +5 % ; +2 à +3 % (0.45), +1 à +8 % ; +4 à
+7 % (0.65).

- **Rouleaux résolus, `Pr_t = 0.85` est plus près de la DNS que le défaut**, dans les neuf lignes : le défaut transporte 5 à 9 points de moins à
  0.15 et 0.45. À 0.65 les deux restent mauvais. Contre la NASA (§ 3.18), c'est l'inverse sur la paroi bien refroidie, à la seule condition refaite,
  et rien ne les départage sur l'autre.
- **Sans correction de rotation**, à 0.15 (largeur πh) : Nu* stable +84 à +92 % (0.85 : +96 à +104 %), u_τ stable +23 %. Les rouleaux ne remplacent pas la correction.
- **La largeur compte** (0.85) : à 0.15 sur πh, une seule paire oscille : Nu* −5 à +15 % côté instable, −10 à +6 % de l'autre ; à 0.45 sur πh, Nu* instable −31 à
  −12 % au lieu de −9 %. La largeur 3πh/8 est l'espacement vu dans la DNS à 0.45, repris à 0.65 ; le domaine entier de la DNS (3πh) n'a été calculé qu'à 0.15. Maillage : 96 × 96 à
  0.15 (πh), Nu* de −2 à +18 % et −9 à +1 % ; 48 mailles au lieu de 24 à 0.45, rien ne change.
- **Ce qui reste** : à 0.45 et 0.65, la DNS donne un nombre de Prandtl turbulent sous 0.2 côté instable, jamais inférieur à 0.85 ici. Une part de
  cette valeur vient des rouleaux, que la DNS compte dans la turbulence ; l'autre part manque au modèle.
- **Dans un conduit fermé ou un trou, le calcul 3D contient déjà l'écoulement secondaire** : cette erreur-là est celle du calcul à une dimension, pas celle
  d'un vrai trou (§ 3.18).
- **Essayé, pas gardé** : modèle algébrique explicite des contraintes (EARSM, Wallin et Johansson, avec k-ω de Hellsten). Avec rouleaux et
  `Pr_t = 0.85`, Nu d'une paroi à l'autre plus près de la DNS à 0.45 (−9 à −8 %) et 0.65 (−33 à −30 %), mais Nu* instable +18 à +20 %, et frottement moins bon que
  SST corrigé : +10 à +14 % à 0.45 au lieu de +2 à +5 %, +7 à +8 % côté stable à 0.15 au lieu de 0 à +1 %.

### 3.7 Conduite ronde tournante, turbulente (Re = 20 000, y⁺ ≈ 0.7, 832 mailles)

λ / λ₀ contre la loi expérimentale d'Ito et Nanbu (de mémoire). λ₀ calculé : 0.02744 (SST), 0.02678 (SA) ; Blasius : 0.02661.

| 2Ωd/U | loi | SST | SST sans correction | SA |
|---:|---:|---:|---:|---:|
| 0.1 | 1.117 | 1.143 | 1.132 | 1.082 |
| 0.25 | 1.235 | 1.263 | 1.234 | 1.171 |
| 0.5 | 1.346 | 1.374 | 1.345 | 1.279 |

Dans une conduite, l'écoulement secondaire créé par Coriolis domine : la correction de rotation n'améliore pas le
frottement moyen (SST : 2 % au-dessus de la loi avec, au plus 1.4 % sans). Un seul maillage : l'erreur de
maillage n'est pas chiffrée.
1 554 à 2 242 itérations, 29 à 61 s par point (machine virtuelle, trois à quatre calculs en parallèle).

### 3.8 Le même écoulement turbulent dans deux repères

Couette circulaire (cylindre intérieur Ω = 1, extérieur fixe, Re ≈ 25 000), SST, couple intérieur calculé dans le repère fixe
puis dans le repère tournant ; l'écart doit être nul :

| Mailles sur le tour | sans correction | avec correction |
|---:|---:|---:|
| 32 | −13 % | −32 % |
| 64 | −1.8 % | −4.7 % |
| 128 | −0.1 % | −0.4 % (un des deux calculs pas au bout de sa convergence) |

L'écart vient du maillage et s'annule quand on le raffine : **il faut au moins 64 mailles sur un tour** quand toute la
vitesse vient de la rotation. Spalart-Allmaras n'a pas convergé sur ce cas en 4 000 itérations.

### 3.9 Fluide stratifié au repos

Anneau 1 < r < 2, intérieur chaud (stable) : le fluide doit rester immobile. Vitesse parasite maximale, rapportée à la vitesse
de chute libre Ω√(βΔT r L), identique à Ω = 1 et à Ω = 100 :

| Mailles sur la largeur | 8 | 16 | 32 |
|---|---:|---:|---:|
| quadrilatères | 1.3e-3 | 1.6e-4 | – |
| triangles | 3.6e-4 | 1.3e-4 | 3.1e-5 |

### 3.10 Loin de l'axe, la force centrifuge est une pesanteur

Cavité chauffée latéralement, à la distance R de l'axe, Ω²R = g. Nombre de Nusselt : 2.2396 (Ra = 1e4, 40²) et 4.5154 (Ra = 1e5,
60²) avec la pesanteur (publié : 2.243 et 4.519) ; en rotation, écart de 0.011 % au plus à R = 10 L, 0.000 % à 100 et 1 000 L.

### 3.11 Seuil de la convection centrifuge

Anneau 1 < r < 2 chauffé à l'extérieur : le fluide se met en mouvement au-dessus d'un nombre de Rayleigh critique, calculé ici par un
code spectral séparé (Ra_c = 1 777, cinq paires de rouleaux). Taux de croissance d'une petite perturbation :

| Maillage | à 0.8 Ra_c | à 1.5 Ra_c | Ra_c déduit |
|---|---:|---:|---:|
| 96 × 16 | +7.0 % | −6.4 % | +2.1 % |
| 192 × 32 | +1.2 % | −3.0 % | +0.66 % |
| 384 × 64 | +0.3 % | −2.7 % | +0.47 % |

Le reste d'écart à 1.5 Ra_c ne vient pas surtout du maillage : à 192 × 32, un pas de temps 4 fois plus petit, ou 6
itérations par pas au lieu de 2, le ramène à −2.0 %, et une perturbation 3 fois plus petite à −2.6 %.

### 3.12 Conduite radiale chauffée, laminaire, établie

Re ≈ 200, Pr = 0.7, 2Ωd/U ≈ 0.5, R = 25 d, chaleur uniforme, même gradient de pression. Référence : code spectral indépendant. La
flottabilité change le débit du simple au triple. Écarts à 320 / 720 / 1 280 mailles :

| Cas | débit spectral | débit | température de mélange | vitesse secondaire |
|---|---:|---:|---:|---:|
| sans chaleur | 0.844 | +0.84 / +0.24 / +0.11 % | – | −0.27 / −0.39 / −0.27 % |
| paroi chaude | 1.166 | +1.18 / +0.35 / +0.16 % | +0.16 / +0.03 / 0.00 % | −0.30 / −0.44 / −0.30 % |
| paroi froide | 0.365 | +1.22 / +0.49 / +0.26 % | −0.60 / −0.29 / −0.16 % | +1.45 / +0.50 / +0.23 % |

### 3.13 Échauffement par compression

Canal radial adiabatique, r = 1 à 2 : température de mélange en sortie, exacte à 5e-5 près sur 3 ; sur l'axe du canal, écart maximal
2.9e-2, 2.2e-3 et 2.2e-4 (10², 20² et 40² mailles).

### 3.14 Conduite ronde turbulente chauffée, établie : sans référence directe

Re = 20 000, Pr = 0.71, SST, R = 49 d, 832 mailles. Immobile : Nu = 55.3, soit 7 % au-dessus de la corrélation de Gnielinski (51.8,
précise à 10 % environ) ; avant C67, avec un Prandtl turbulent de 0.85 partout : 59.6 (+15 %). Le reste vient surtout de ce maillage léger : le même
tuyau en axisymétrique, 96 mailles par rayon, est à +2 %. En rotation, aucune mesure en conduite ronde et établie n'a été trouvée ; pour un conduit carré avec son
entrée, voir § 3.18. Nu rapporté au cas immobile :

| 2Ωd/U | β ΔT (paroi − mélange) | moyenne | quart de tour stable | quart de tour instable | frottement |
|---:|---:|---:|---:|---:|---:|
| 0.24 | 0 | 1.18 | 0.45 | 1.72 | 1.26 |
| 0.48 | 0 | 1.26 | 0.36 | 1.93 | 1.36 |
| 0.24 | 0.105 | 1.16 | 0.39 | 1.82 | 1.30 |
| 0.48 | 0.053 | 1.23 | 0.36 | 2.18 | 1.57 |

Avec une flottabilité double (2Ωd/U = 0.48, β ΔT ≈ 0.13), **aucune solution établie au débit voulu n'a été trouvée** : le fluide chaud
près de la paroi est poussé contre l'écoulement, et l'écoulement établi bascule. Un trou réel, court, est à calculer avec
son entrée et son débit imposé.

Le sens est le bon (la paroi vers laquelle Coriolis pousse le fluide est mieux refroidie). La flottabilité n'agit pas sur la
production de turbulence, sauf option (§ 2, `buoyancy_production`).

### 3.15 Trou avec son entrée, laminaire, sans rotation

Re = 200, Pr = 0.7, trou de 10 d, chambre de 4 d ; maillage 3D contre le même trou en axisymétrique (2 304, 9 216 et 36 864
mailles, extrapolé) :

| mailles 3D | perte de pression | température de sortie | chaleur échangée |
|---:|---:|---:|---:|
| 21 504 | +0.47 % | −0.05 % | −0.69 % |
| 72 576 | +0.13 % | −0.02 % | −0.31 % |
| 172 032 | +0.04 % | −0.01 % | −0.17 % |

### 3.16 Trou avec son entrée, laminaire, en rotation

Re = 100, Pr = 0.7, trou de 20 d, paroi à température imposée. À 15 d de l'entrée, l'écoulement est établi et se compare au code
spectral du § 3.5. Écarts sur le frottement, le nombre de Nusselt et la vitesse secondaire :

| 2Ωd/U | 24 064 mailles | 81 216 mailles |
|---:|---|---|
| 0 | +0.36 %, +0.09 % | +0.16 %, +0.07 % |
| 0.5 | −0.32 %, −1.10 %, −1.74 % | −0.12 %, −0.43 %, −0.85 % |
| 1.0 | −0.58 %, −1.36 %, −1.66 % | −0.21 %, −0.49 %, −0.72 % |

Près de l'entrée, en rotation, il n'y a pas de référence.

### 3.17 L'exemple `trou_radial_tournant_3d`, turbulent : PAS VALIDÉ directement

Air, Re = 7 700, SST, trou de 10 d. **Aucune mesure sur cette géométrie** (trou rond, arête vive) ; la plus proche : § 3.18. Ce qui a
été vérifié ici, c'est le calcul lui-même.

**Les chaleurs, températures et Nu de ce paragraphe datent de C66, avec un Prandtl turbulent de 0.85 partout.** Avec le défaut actuel (Kays-Crawford, C67,
[`chaleur_turbulente.md`](chaleur_turbulente.md)), la chaleur baisse de 5.6 à 5.7 % sur les cinq maillages refaits. Sans rotation, en axisymétrique
(1 001 / 4 056 / 16 224 mailles) : 9.85 / 9.85 / 9.77, sortie à 406.27 / 406.27 / 406.22 K ; en 3D (18 192) : 9.79, 406.30 K ; pertes de charge inchangées.
**L'exemple tel quel, en rotation (C72, 29 décembre, 23 136 mailles) : chaleur 9.94, sortie à 409.81 K, Nu moyen 28.5 (côté −x : 36.4 ; côté +x : 16.0), perte de charge 229.7 m²/s², 322 itérations.**
Avec le maillage d'avant C72 (18 192 mailles, lignes « l'exemple » des tableaux qui suivent) : 9.92, 409.80 K, 28.4 (36.3 ; 16.0), 231.2. Avec, en plus, les anciens réglages (`linearUpwind`, `relax_p = 0.7`, retirés par C70) : 10.02, 409.87 K, 28.7 (37.0 ; 16.0), 235.0. Les écarts
entre maillages ne changent pas, les conclusions non plus. Aucune mesure ne dit lequel des deux réglages est le plus juste ici ; `Pr_t = 0.85` redonne les tableaux.

**Sans rotation ni flottabilité**, 3D contre axisymétrique :

| maillage | perte de charge (m²/s²) | température de sortie (K) | chaleur échangée (10⁻³ K·m³/s) |
|---|---:|---:|---:|
| axisymétrique, 1 001 | 135.83 | 406.64 | 10.43 |
| axisymétrique, 4 056 | 133.35 | 406.65 | 10.45 |
| axisymétrique, 16 224 | 131.35 | 406.60 | 10.37 |
| axisymétrique, 64 896 | 130.35 | 406.57 | 10.32 |
| 3D, 18 192 (l'exemple) | 138.19 | 406.68 | 10.37 |
| 3D, 57 216 | 135.21 | 406.68 | 10.43 |

**La chaleur est juste à 2 % près dès le maillage léger** (limite des maillages fins : ≈ 10.3 ; avant la correction C66, l'exemple donnait 9.53,
soit 7 % de moins, et le maillage le plus fin 10.18, encore en hausse). **La perte de charge, elle, est moins bonne qu'avant sur maillage
léger** : 6 % au-dessus de la limite (≈ 130), 4 % sur le maillage 1.5 fois plus fin (avant C66 : 130.1 et 129.4). L'écart
s'efface en raffinant, avec l'ancienne version comme avec la nouvelle : les deux tendent vers les mêmes valeurs.
Avec les réglages d'aujourd'hui, ce maillage de 18 192 mailles donne 135.8 sans rotation (4.5 %).

**D'où vient l'écart (C72)** : de mailles qui grandissent trop vite d'une à la suivante, dans la chambre, près de l'arête. Mesuré en axisymétrique, une
direction à la fois, les autres fines, rapport entre deux mailles voisines : chambre selon le rayon, 1.70 (l'ancien exemple) : perte de charge +1.6 % ; chambre
selon l'axe, 1.70 : +2.3 % ; trou selon le rayon, 1.76 : **−4.4 %, et chaleur −5 %** ; trou selon l'axe : effet faible. Les deux erreurs sont de signes contraires.
En laminaire : 0.5 à 2.2 %. Le programme avertit au-delà de 1.4 (`MAX_HOLE_RATIO`) et donne le nombre de mailles qui ramène à 1.3.

L'exemple a donc 16 couronnes et 20 couches dans la chambre au lieu de 10 et 16 (rapports 1.33 et 1.28 au lieu de 1.70 et 1.39). En 3D, réglages par défaut :

| maillage (`n_side`, `n_radial`, `nz`, `n_chamber`, `nz_chamber`) | mailles | perte de charge sans rotation | en rotation | chaleur sans rotation | en rotation |
|---|---:|---:|---:|---:|---:|
| avant C72 (6, 10, 36, 10, 16) | 18 192 | 135.8 | 231.2 | 9.69 | 9.92 |
| **l'exemple (6, 10, 36, 16, 20)** | 23 136 | 134.0 | 229.7 | 9.69 | 9.94 |
| avant C72, 1.5 fois plus fin | 57 216 | 133.8 | 231.4 | 9.78 | 10.16 |
| l'exemple, 1.5 fois plus fin | 71 424 | 133.2 | 231.2 | 9.78 | 10.15 |

**Sans rotation, l'exemple gagne** : 134.0 au lieu de 135.8, pour une limite d'environ 130 ; presque autant que l'ancien maillage raffiné 1.5 fois (133.8). **En rotation, il ne gagne rien** : 229.7, soit −0.6 % par rapport aux maillages fins (231.2 et 231.4), alors
que l'ancien tombait dessus. Cet accord venait d'erreurs qui se compensaient : affiner la chambre seule l'abaisse de 1.5, affiner tout le ramène à 231.2. Chaleur :
2.1 % sous le maillage fin au lieu de 2.4 %. Le nouveau maillage est retenu pour son erreur la plus grande des deux cas (3 % au lieu de 4.5 %), pour 27 % de mailles en plus.

**L'exemple tel quel, en rotation** (2Ωd/U = 0.31), en raffinant toutes les mailles :

| mailles | perte de charge (m²/s²) | sortie (K) | chaleur (10⁻³ K·m³/s) | Nu moyen | côté −x | côté +x |
|---:|---:|---:|---:|---:|---:|---:|
| 18 192 (l'exemple) | 236.6 | 410.25 | 10.61 | 30.4 | 39.0 | 17.3 |
| 57 216 | 233.9 | 410.30 | 10.75 | 30.8 | 39.7 | 17.5 |
| 145 536 (`relax_U = 0.8`) | 234.1 | 410.33 | 10.84 | 31.0 | 39.9 | 17.6 |
| réglages d'aujourd'hui (C70) : 18 192 / 57 216 / 145 536 | 232.7 / 232.9 / 233.2 | 410.17 / 410.29 / 410.33 | 10.50 / 10.74 / 10.84 | – | – | – |
| avant C66 : 18 192 / 57 216 / 145 536 | 228.5 / 227.5 / 228.8 | 409.78 / 409.91 / 409.99 | 9.89 / 10.14 / 10.31 | 28.3 / 29.0 / 29.5 | 37.1 / 37.8 / 38.3 | 15.3 / 16.1 / 16.6 |

Les trois premières lignes : `convection_U = "linearUpwind"` et `relax_p = 0.7`, réglages de l'exemple jusqu'au 28 décembre. La quatrième : schéma par défaut
(`kappa`), `relax_p = 1`. Sur le maillage léger, perte de charge plus proche du maillage fin (−0.2 % au lieu de +1.1 %), chaleur un peu moins (−3.2 % au lieu de −2.1 %).
À 145 536 mailles, calcul arrêté à 700 itérations avec un résidu de 5e-6 (`tol` de l'exemple : 1e-5).

Avec les anciens réglages, de l'exemple au maillage 2 fois plus fin, la chaleur monte de 2.1 % (avant C66 : 4.2 %) et la perte de charge baisse de 1.1 %. **La chaleur monte encore**
(+0.8 % entre les deux derniers) : sa limite n'est pas connue à mieux que quelques %.

(Nu avec T_paroi − T_entrée = 30 K ; côtés : quarts de tour. Coriolis pousse l'écoulement vers −x.) La rotation, flottabilité comprise, augmente la
perte de charge de 71 % et rend le refroidissement 2.3 fois plus fort d'un côté que de l'autre.

**Avec et sans correction de rotation** (règle du § 3.18), maillage de l'exemple : perte de charge 236.6 / 236.6, chaleur 10.61 / 10.70,
température de sortie 410.25 / 410.30 K. L'écart se voit surtout sur la paroi chaude (+x), en bout de trou (9 à 10 d ; Nu avec la température locale
de l'air) : Nu = 11.3 / 13.4 ; côté −x : 43.3 / 40.7. Ici, le choix du modèle compte pour 1 % sur la chaleur totale, et 19 % pour le point le plus chaud.

Bilan de chaleur : paroi + compression centrifuge = chaleur emportée, à 0.03 % près. Une paroi de chambre frottante au lieu de
glissante change la chaleur de 0.03 % (l'exemple prend la paroi glissante).

Reproduire : `PYTHONPATH=. python tools/validation/trou_tournant.py repos etabli turbulent exemple=1.5` (§ 3.15 à 3.17).

### 3.18 Contre des mesures : conduit carré chauffé tournant (NASA CR-4396)

[Hajek, Wagner, Johnson, Higgins et Steuber (1991)](https://ntrs.nasa.gov/citations/19910021175), parois lisses, première branche : l'air s'éloigne
de l'axe, comme dans le trou. Conduit carré, quatre parois à la même température, Re = 25 000, axe à 49 d (milieu de la branche),
air à 10 bar. Mesures relevées sur les figures 19 et 29 du rapport (lecture ± 3 % ; incertitude annoncée par les auteurs : ± 2 %
à l'entrée du modèle, ± 10 % à sa sortie). Calcul : SST, demi-conduit de 18 d, 52 800 mailles, entrée en jet comme mesuré à la buse (vitesse au cœur 1.6 V) ; le
coude qui suit la branche n'est pas calculé.

![Mesures et calculs](conduit_carre_nasa.png)

Nu / Nu d'un conduit établi immobile (0.0176 Re^0.8). Chaque case : mesure ; calcul avec correction de rotation (défaut) / sans.

| Ωd/V | Δρ/ρ | paroi | à 4.7 d de l'entrée | à 8.5 d | à 12.4 d |
|---:|---:|---|---:|---:|---:|
| 0.18 | 0.13 | bien refroidie | 1.83 ; 2.03 / 1.88 | 1.83 ; 2.12 / 1.92 | 1.92 ; 2.23 / 1.99 |
| 0.18 | 0.13 | opposée | 0.90 ; 0.93 / 0.97 | 0.55 ; 0.29 / 0.72 | 0.61 ; 0.32 / 0.72 |
| 0.24 | 0.07 | bien refroidie | 1.76 ; 2.04 / 1.86 | 1.74 ; 2.15 / 1.91 | 1.84 ; 2.28 / 1.97 |
| 0.24 | 0.07 | opposée | 0.72 ; 0.88 / 0.99 | 0.40 ; 0.16 / 0.61 | 0.52 ; 0.23 / 0.70 |
| 0.24 | 0.13 | bien refroidie | 1.92 ; 2.25 / 1.96 | 2.10 ; 2.51 / 2.11 | 2.38 ; 2.67 / 2.26 |
| 0.24 | 0.13 | opposée | 0.74 ; 0.32 / 0.87 | 0.43 ; 0.36 / 0.84 | 0.77 ; 0.44 / 0.99 |
| 0.35 | 0.13 | bien refroidie | 2.84 ; 2.97 / 2.27 | 3.17 ; 3.39 / 2.61 | 3.15 ; 3.52 / 2.82 |
| 0.35 | 0.13 | opposée | 0.64 ; 0.37 / 1.10 | 0.66 ; 0.52 / 1.19 | 1.30 ; 0.63 / 1.39 |
| 0.475 | 0.13 | bien refroidie | 3.60 ; 3.51 / 2.78 | 3.68 ; 4.16 / 3.34 | 3.40 ; 4.17 / 3.33 |
| 0.475 | 0.13 | opposée | 0.77 ; 0.46 / 1.25 | 0.84 ; 0.52 / 1.51 | 1.22 ; 0.66 / 1.84 |

(Le rapport écrit Ωd/V ; ailleurs dans cette page, 2Ωd/U : deux fois plus grand.)

**Ce tableau, la figure et les pourcentages qui suivent datent de C66 (Prandtl turbulent de 0.85 partout).** Quatre calculs ont été refaits avec le défaut
actuel (Kays-Crawford, C67) ; Nu / Nu établi immobile à 4.7 / 8.5 / 12.4 d, avec C66 entre parenthèses :

| Ωd/V ; Δρ/ρ | paroi | mesure | avec correction | sans correction |
|---|---|---:|---:|---:|
| 0 ; 0.13 | moyenne | 1.33 / 1.06 / 1.06 | 1.21 / 1.14 / 1.09 (1.28 / 1.22 / 1.16) | – |
| 0.24 ; 0.13 | bien refroidie | 1.92 / 2.10 / 2.38 | 2.10 / 2.33 / 2.48 (2.25 / 2.51 / 2.67) | 1.83 / 1.96 / 2.09 (1.96 / 2.11 / 2.26) |
| 0.24 ; 0.13 | opposée | 0.74 / 0.43 / 0.77 | 0.33 / 0.34 / 0.42 (0.32 / 0.36 / 0.44) | 0.82 / 0.80 / 0.95 (0.87 / 0.84 / 0.99) |
| 0.24 ; 0.07 | bien refroidie | 1.76 / 1.74 / 1.84 | 1.90 / 2.00 / 2.12 (2.04 / 2.15 / 2.28) | – |
| 0.24 ; 0.07 | opposée | 0.72 / 0.40 / 0.52 | 0.83 / 0.15 / 0.23 (0.88 / 0.16 / 0.23) | – |

La paroi bien refroidie passe de +12 à +20 % à **+4 à +11 %** (0.13), et de +16 à +24 % à **+8 à +15 %** (0.07) ; la paroi opposée reste fausse (−21 à −62 %, sauf
+16 % à 4.7 d pour 0.07), et à 0.13 la mesure reste entre les deux calculs. Immobile : mieux à 8.5 et
12.4 d, moins bien à 4.7 d. Le calcul immobile est arrêté à 500 itérations sans atteindre 1e-5
(résidu de pression 9e-5 ; Nu stables à 0.01 près sur les 50 dernières) ; celui sans correction a convergé. Les autres lignes n'ont pas été refaites.

**L'erreur sur la paroi chaude ne vient pas d'un calcul arrêté trop tôt** (29 décembre, code C71, sans sous-relaxation de pression) : à 0.24 ; 0.13, 1 500 itérations
au lieu de 500 (résidus de U, p, T sous 1e-5, critère d'arrêt complet pas atteint) redonnent les mêmes Nu à 0.02 près ; 0.24 ; 0.07 converge complètement en 1 132 itérations.
**Ni, pour l'essentiel, de la turbulence produite par la flottabilité**, absente du modèle par défaut : avec `buoyancy_production = true` (0.24 ; 0.13 ;
1 500 itérations, résidu de pression 4.5e-5, Nu stables à 0.01 près depuis la 800ᵉ), la paroi opposée donne 0.51 / 0.35 / 0.44 : mieux à 4.7 d (−32 % au lieu de −56 %),
presque rien plus loin (−18 et −43 % au lieu de −21 et −46 %) ; l'autre paroi ne bouge que de 1 %. Reste à chercher : le modèle de turbulence lui-même (les
contraintes y sont liées à la déformation par une seule viscosité), et le coude en aval, que le calcul ignore. Cause non démontrée.

- **Paroi vers laquelle Coriolis pousse l'air : trop refroidie, de 4 à 24 %**, avec la correction (14 points sur 15 ; −2 % au dernier) ; sans, −23 à +10 %.
  Avant C66, le calcul paraissait meilleur (−7 à +18 %) : l'erreur de maillage à la paroi cachait une partie de l'excès du modèle SST.
- **Paroi opposée, la plus chaude : mauvais.** Avec la correction, refroidissement trop faible, de 17 à 60 % en général ; sans, trop
  fort, jusqu'à 96 %. Le modèle éteint trop, ou pas assez, la turbulence près de cette paroi. C66 n'y change rien.
- **Sur cette paroi opposée, la mesure est presque toujours entre les deux calculs** : 13 fois sur 15, les deux exceptions à 4.7 d. **En
  pratique : faire les deux calculs** (`[physics.model_options] rotation_correction = false` pour le second) et lire l'intervalle. Le calcul par
  défaut donne la paroi chaude trop chaude : du côté prudent pour une température maximale, sauf très près de l'entrée (+3 et +23 % à 4.7 d).
  Sur l'autre paroi, la mesure est sous les deux calculs 8 fois sur 15.
- **Immobile** (moyenne des quatre parois) : mesuré 1.33, 1.06 et 1.06 ; calculé 1.28, 1.22 et 1.16. Parois latérales à Ωd/V = 0.24 : mesuré
  1.60, 1.42 et 1.42 ; calculé 1.75, 1.44 et 1.44.
- **SA** (0.24 ; 0.13 ; avant C66, qui change peu SA à ce y⁺) : +26 à +34 % d'un côté, −40 à −76 % de l'autre : ne pas s'en servir ici.
- **Coriolis seul** (avant C66 ; Δρ/ρ = 0 à 0.24, extrapolé par les auteurs, pas mesuré : 1.61, 1.53, 1.64 et 0.58, 0.37, 0.38) : calculé 1.80, 1.72, 1.65
  et 1.00, 0.48, 0.30 avec correction ; 1.67, 1.62, 1.53 et 1.01, 0.63, 0.45 sans.

**Sensibilité** (0.24 ; 0.13). Mailles 1.5 fois plus fines (172 800) : au plus 3 % sur la paroi bien refroidie, 11 % sur l'autre (sans correction : 1 et
4 %), sauf le premier point de la paroi opposée, qui oscille. Avant C66 : entrée uniforme au lieu du jet, −27, −17 et −9 % sur la paroi bien refroidie : **les 5 premiers diamètres dépendent beaucoup de l'entrée**, donc, pour un
vrai trou, de ce qu'il y a en amont. Conduit de 26 d au lieu de 18 : au plus 1 % et 9 %.

**Convergence.** Avec la correction, l'air chaud redescend le long de la paroi opposée, contre le débit (à la sortie du domaine, il rentre 3 à 7 % du
débit à 0.24, 22 % à 0.35, presque la moitié à 0.475) :
- à 0.475, **l'écoulement calculé n'est pas stationnaire** : le tableau donne la moyenne d'un calcul en temps (50 d/V, moyenne sur les
  30 derniers ; écart-type 16 à 23 % : ces six valeurs sont moins sûres que les autres) ; les itérations stationnaires, elles, tournent sans fin et la dernière ne vaut rien ;
- à 0.24 (calculs du premier tableau), le résidu de pression est encore à 1e-4 (Δρ/ρ = 0.07) et 1e-3 (0.13) à 500 itérations ; à 0.13, le premier point de la paroi opposée varie de 0.30 à 0.37 ; un calcul en temps (Δρ/ρ = 0.13) redonne les mêmes Nu, à 2 % près sur la paroi bien
  refroidie et 9 % sur l'autre (avant C66) ;
- immobile, et à 0.35 sans correction, le résidu de pression est encore à 1e-4 et 8e-4 à 500 itérations, Nu constants à 1 % près ;
- les autres calculs convergent à 1e-5 en 256 à 452 itérations.

Reproduire : `PYTHONPATH=.:tools/validation python tools/validation/conduit_carre_nasa.py tout` (≈ 1 h 30 sur un cœur) et
`canal_tournant.py chaleur` (§ 3.6, 1 min) ; rouleaux : `canal_tournant.py rouleaux` (≈ 12 min).

## 4. Pas validé, ou limites

1. **Échange de chaleur turbulent en rotation** (§ 3.18) : comparé à des mesures sur un conduit carré. 4 à 24 % trop fort sur la paroi vers laquelle Coriolis
   pousse l'air, **faux de 17 à 62 % sur la paroi opposée** (trop peu refroidie). En canal plan calculé à une dimension, 21 à 60 % trop faible ; avec les
   rouleaux longitudinaux, 4 à 10 % à 2Ωh/U = 0.15, 14 à 26 % à 0.45, 16 à 55 % à 0.65 (§ 3.6). **Ne pas
   dimensionner une pièce sur un seul calcul** : faire les deux (avec et sans correction de rotation) et garder l'intervalle.
   Domaine essayé : Re = 25 000, Ωd/V ≤ 0.475, Δρ/ρ ≤ 0.13, écoulement qui s'éloigne de l'axe. **Pas essayé** : autres Re, écoulement vers l'axe,
   trou incliné, Δρ/ρ plus grand. La thermique suppose β|T − T_ref| petit et la masse volumique indépendante de la pression
   centrifuge ; dans une aube réelle, l'un et l'autre peuvent dépasser 10 % (un message le dit).
2. **Références non lues à la source** : coefficients d'Ito et Nanbu et constantes de la correction de rotation (extraits de
   moteur de recherche ou mémoire). La forme de D⁴ utilisée dans Spalart-Allmaras, (½(S² + W²))², n'a pas pu être vérifiée. La DNS de
   Brethouwer et le rapport de la NASA ont été lus (27 décembre).
3. **Trou rond court, turbulent, entrée à arête vive** : aucune mesure trouvée (§ 3.17). Erreur de maillage de l'exemple : perte de charge
   +3 % sans rotation (C72) ; en rotation, la chaleur monte de 2 % quand on raffine de 1.5. Raffiner d'un facteur 1.5 avant de se servir d'un chiffre.
   En rotation, même en laminaire, la zone d'entrée n'a pas de référence (§ 3.16).
4. **Rotation très forte** : en turbulent, rien n'a été essayé au-delà de 2Ωh/U = 0.9 (§ 3.6). SIMPLEC (3D) converge dans un conduit carré
   laminaire (Re = 100, 16 × 16 mailles, 29 décembre) à Ω D / U = 20 (309 itérations) et 35 (575) ; il ralentit quand Ω augmente (cavité 2D à Ω L / U = 100 : pas
   convergée en 1 500 itérations ; le solveur couplé y met 17 à 21). Une aube est vers 0.1 à 0.5. Avec un fluide
   presque immobile, SIMPLEC amortit lentement les vitesses parasites (cavité, Ω L² / ν = 3 000 : pas fini en 400 itérations).
5. **Canal turbulent périodique en SIMPLEC** : 3 400 (SST) et 4 800 itérations (SA) à 2Ωh/U = 0.45 sur 48 mailles ;
   le solveur couplé en met 800 à 900 sur 64 mailles.
6. **Correction de rotation** : pas en axisymétrique ; terme ∂S/∂t négligé en instationnaire ; inactive dans les
   mailles de paroi avec lois de paroi (non validé avec elles).
7. **Triangles extrudés** : 1.1 à 2.0 fois moins précis que dans le repère fixe (§ 3.4) ; préférer des hexaèdres.
8. **Vitesse de rotation constante** ; pas d'interface entre une zone fixe et une zone tournante.
9. **Convergence du trou tournant : sans aucun réglage à la main jusqu'à 145 536 mailles (C70).** Une oscillation lente se forme dans la bulle de décollement de
   l'entrée (période ≈ 30 à 35 itérations) : à 145 536 mailles, le résidu de pression s'arrêtait à 5e-3 avec `relax_U` = 0.9 et `relax_p` = 0.7.
   Le programme la reconnaît maintenant (en 50 itérations, le plus petit résidu baisse de moins de 20 % et la vitesse revient près de son point de
   départ) et baisse seul `relax_U` et `relax_turb`. Tous les réglages par défaut (`upwind` pour k et ω compris), 145 536 mailles : résidu
   bloqué à 5e-3, une baisse à l'itération 201 (0.9 → 0.82 et 0.5 → 0.33), **convergé en 797 itérations** (`tol` = 1e-5). Avec l'ordre 2 pour k et ω :
   une baisse au même endroit, 5e-6 à 700 itérations, où j'ai arrêté le calcul (efforts encore en variation de plus de 1e-4). 57 216 mailles :
   444 itérations, sans baisse ; l'exemple : 321, sans baisse (322 depuis C72). **C'est plus lent qu'un bon réglage à la main** : `relax_U = 0.8` dès le départ
   descendait à 5e-6 en 425 itérations. Mécanisme pas complètement expliqué : repris de l'oscillation, le calcul en sort aussi avec
   `relax_p = 1` seul (2e-4 en 70 itérations), mais parti de zéro avec `relax_p = 1`, il stagne quand même à 3.5e-3 entre 150 et 230
   itérations.

## 5. Temps et mémoire

L'exemple `trou_radial_tournant_3d` tel quel, puis, avec la répartition d'avant C72, des mailles f fois plus fines dans les trois directions. f = 1, 1.5 et 2 : calculs menés au bout le
29 décembre 2026 (code C71, tous les réglages par défaut), l'un après l'autre, rien d'autre ne tournant, sur une machine virtuelle (4 cœurs Xeon à
2.1 GHz, 15 Go) ; f = 3 : 20 itérations, le 26. D'un jour à l'autre, la même machine varie jusqu'à 1.7 fois.

| f | mailles | s par itération | itérations | durée totale | mémoire (pic) | fichiers écrits |
|---:|---:|---:|---:|---:|---:|---:|
| 1 (l'exemple, C72) | 23 136 | 0.87 (un autre calcul à côté) | 322 | **4 min 46** | 0.32 Go | 8 Mo |
| l'exemple avant C72 | 18 192 | 0.79 (0.59 le 28 décembre) | 321 | 4 min 19 (3 min 13 le 28) | 0.31 Go | 6 Mo |
| 1.5 | 57 216 | 2.6 (2.2 le 28) | 444 | **19 min 29** | 0.60 Go | 17 Mo |
| 2 | 145 536 | 6.3 (4.1 à 6.3 avant) | 822 | **1 h 27** | 1.29 Go | 42 Mo |
| 3 | 491 184 | 22.7 | non essayé | – | 2.9 Go | 139 Mo |

(L'écart entre le 28 et le 29 vient de la machine, pas du code : ce que C67 à C71 ajoutent prend 1 % du temps au profileur, et la comparaison côte à côte, 60
itérations, donne 47 et 54 s avant, 55 et 56 s après, un écart plus petit que celui entre deux mesures de la même version. Les nombres de mailles ne suivent pas exactement f³ : le mailleur arrondit.)

- **La mémoire n'est pas la limite, le temps l'est** : 3 Go suffisent pour 500 000 mailles, mais une itération y prend 23 s.
- **Sur votre PC** : pas mesuré. Lancer l'exemple tel quel et diviser sa durée par 4 min 46 (286 s) donne le rapport de vitesse ; l'appliquer aux
  autres lignes.
- **Un calcul n'occupe qu'un cœur.** Un processeur à plus de cœurs ne l'accélère pas ; il permet de lancer plusieurs cas à la fois
  (trois calculs f = 2 ensemble sur ces 4 cœurs : 5 à 6 s par itération chacun, pas plus lent que seul).
- **Numba** (`pip install numba`, puis `[solver] numba = true`) : −22 % sur l'exemple, même nombre
  d'itérations (mesuré le 26 décembre). Absent des exécutables.
- Carte graphique : non essayée sur ce cas.

Reproduire : `PYTHONPATH=. python tools/validation/cout_trou_tournant.py --facteurs 1,1.5,2,3 --complet 1,1.5`, puis avec `--numba`.
