# microrans — simulation RANS / URANS 1D et 2D (et 3D en périmètre réduit), avec mailleur et interface graphique

[![tests](https://github.com/Kayoouu/Microrans/actions/workflows/tests.yml/badge.svg)](https://github.com/Kayoouu/Microrans/actions/workflows/tests.yml)
[![executables](https://github.com/Kayoouu/Microrans/actions/workflows/build.yml/badge.svg)](https://github.com/Kayoouu/Microrans/actions/workflows/build.yml)

Outil de simulation d'écoulements **incompressibles** (laminaires ou turbulents) et
**compressibles** (Euler, Navier-Stokes laminaire), en Python :

- **2D plan ou axisymétrique** (tuyaux, jets, corps de révolution) : volumes finis sur
  maillages structurés, non structurés ou hybrides ; stationnaire (SIMPLE/SIMPLEC ou solveur
  **couplé** pression-vitesse) et instationnaire (PIMPLE implicite ou Runge-Kutta explicite) ; thermique (convection forcée et
  naturelle, Boussinesq) ; scalaires transportés (concentration, polluant, âge du fluide) ;
  fluides non newtoniens (loi puissance, Carreau, Cross, Bingham, Herschel-Bulkley, Casson) ;
  zones poreuses (filtres, échangeurs : Darcy-Forchheimer, anisotropes) ; rotation propre
  (swirl) en axisymétrique et disques actuateurs (hélices, éoliennes, ventilateurs) ;
  **repère tournant** 2D et 3D, laminaire et turbulent, avec flottabilité centrifuge (chaleur turbulente
  en rotation : 4 à 24 % trop forte sur une paroi, fausse sur l'autre, `docs/repere_tournant.md` § 3.18) ;
  polaires et balayages de paramètres ; reprise de calcul ; mailleur intégré et
  import/export Gmsh / SU2 / VTK / OpenFOAM ;
- **compressible, 2D plan** : solveur en densité (flux de Roe ou HLLC, ordre 2 limité,
  stationnaire implicite ou Runge-Kutta) pour les chocs, le transsonique et le
  supersonique ; **sans turbulence** (Euler ou laminaire) ;
- **3D, périmètre réduit** : pavé, trou rond avec sa chambre d'entrée, extrusion selon z de n'importe quel maillage
  2D (hexaèdres et prismes) et maillages importés de Gmsh (tétraèdres, pyramides, prismes,
  hexaèdres), incompressible laminaire et turbulent
  (mêmes modèles qu'en 2D), stationnaire (SIMPLE/SIMPLEC) et instationnaire (PIMPLE,
  Runge-Kutta), sortie VTK (ParaView) ; figures dans un plan x, y ou z = constante
  (interface, ou `[output] slice_axis` / `slice_value` en ligne de commande, défaut : plan
  z médian) ; pas de mailleur 3D général : voir
  § 3 « Cas 3D » et les limites § 8 ;
- **1D** : canal plan turbulent intégré jusqu'à la paroi (RANS et URANS pulsé), très rapide,
  idéal pour comparer les modèles ;
- **modèles de turbulence** : Spalart-Allmaras, k-ε (Launder-Sharma), k-ω (Wilcox 2006),
  k-ω SST (Menter 2003) — le même code sert en 1D et en 2D ; transition laminaire-turbulent
  (SST + γ de Menter 2015) ;
- **interface graphique** et **ligne de commande** partageant le même
  format de cas (TOML) ; calcul sur **CPU**, ou carte graphique NVIDIA / AMD / Intel
  (expérimental, à mesurer sur sa machine : `microrans devices`, `microrans bench`).

Les méthodes sont reprises des grands codes (OpenFOAM, Fluent, SU2) et **chaque choix numérique
est justifié par une mesure** reproductible dans ce dépôt (sections « Méthodes » et
« Validation »). Ce qui ne marche pas ou n'est pas démontré est écrit explicitement
(section « Limites »).

> **Ce que ce n'est pas :** un remplaçant d'OpenFOAM, SU2 ou Fluent. Python vectorisé
> (NumPy/SciPy) : confortable jusqu'à ~10⁵ cellules en 2D ; 3D limité aux pavés,
> extrusions et imports Gmsh, incompressible, quelques centaines de milliers de cellules ; pas de LES ;
> compressible sans turbulence (Euler ou laminaire, 2D plan).

**Guides** (aussi dans le menu Aide de l'interface) :
- premier calcul pas à pas : [`docs/tutoriel.md`](docs/tutoriel.md) ;
- maillage 3D avec Gmsh, pas à pas :
  [`docs/maillage_3d_gmsh.md`](docs/maillage_3d_gmsh.md) ;
- divergence, non-convergence, résultats douteux : [`docs/depannage.md`](docs/depannage.md) ;
- termes de CFD : [`docs/glossaire.md`](docs/glossaire.md) ;
- toutes les clés du fichier de cas : [`docs/reference_cas.md`](docs/reference_cas.md).

---

## 1. Démarrer sans rien installer (exécutable)

1. Télécharger l'archive de votre système :
   - onglet **Releases** du dépôt (versions étiquetées `v*`), ou
   - onglet **Actions → executables → dernier run → Artifacts** : `microrans-Windows`,
     `microrans-Linux` (compte GitHub requis). Pas d'exécutable macOS : sur Mac, installer
     la version Python (section 2), qui fonctionne à l'identique.
2. Décompresser, puis lancer **`microrans-gui`** (`microrans-gui.exe` sous Windows).
   Le même dossier contient **`microrans`**, la ligne de commande (double-cliqué sans
   argument, il ouvre aussi l'interface). En cas de problème, le journal
   `microrans_resultats/microrans-gui.log` (dossier personnel) indique la cause.

Honnêtement : les exécutables ne sont **pas signés**. Windows affiche un avertissement
SmartScreen (« Informations complémentaires → Exécuter quand même »). Le dossier pèse ~350 Mo
(Qt, SciPy, Matplotlib embarqués). Chaque archive est construite et testée automatiquement
(calcul en ligne de commande + auto-test de l'interface) sur les machines GitHub.

### Parcours dans l'interface

À gauche, l'**assistant** : l'arbre des étapes du cas, avec l'état de chacune (complet, à compléter, à vérifier, erreur,
périmé) et la « Prochaine étape ». `Accueil` (exemples) → `Géométrie`, `Maillage` → `Physique` → `Conditions limites`
→ `Étude` (régime, schémas) → `Calcul` (résidus / efforts en direct, boutons Arrêter et **Continuer
le calcul précédent**) → `Résultats` : `Diagnostic`, puis `Champs et efforts` (champs, vecteurs, Cp / Cf / y⁺ / flux de chaleur pariétaux, profils le long d'une ligne). L'onglet **Fichier de cas (TOML)**
montre le cas complet, modifiable : tout ce que les formulaires ne proposent pas (maillage
multi-blocs, zones de raffinement, expressions de vitesse) s'y écrit.

L'assistant fait trois choses, avec des règles écrites et sourcées (pas d'intelligence artificielle, aucune connexion) :
- **ce qui manque** : frontière sans condition, valeur absente ou refusée, y⁺ attendu trop grand, avant de lancer ;
- **`Maillage › Proposition`** : première maille, couches, nombre de mailles et domaine calculés à partir de Re et du modèle,
  chacun avec sa raison et sa source ; rien ne change avant « Appliquer ». Couvre : corps isolé (O, C, hybride),
  canal ou tuyau en rectangle, trou et sa chambre (3D). Pas : compressible, multi-blocs, pavé, maillage importé, convection
  naturelle, corps de révolution ;
- **`Résultats › Diagnostic`** : ce que le calcul terminé ne dit pas de lui-même (convergé mais instationnaire en réalité,
  y⁺, domaine trop petit, maillage jamais vérifié, chaleur en rotation à encadrer), avec un bouton pour corriger. Il ne
  remplace pas une comparaison à une mesure.

L'ancienne liste numérotée des pages reste disponible : menu Affichage, décocher « Assistant (arbre du cas) ».

![Interface : assistant et maillage proposé](docs/interface_assistant.png)
![Interface : maillage](docs/interface_maillage.png)
![Interface : résultats (convection naturelle)](docs/interface_resultats.png)

## 2. Installation Python

```bash
pip install -e ".[gui,test]"      # interface graphique + tests
pip install -e .                  # calcul seul (ligne de commande, API Python)
pip install -e ".[gpu]"           # + CuPy (carte NVIDIA + CUDA 12)
```

Python ≥ 3.10 ; NumPy, SciPy, Matplotlib, pyamg (+ PySide6 pour l'interface).

## 3. Ligne de commande

```bash
microrans gui                                   # interface graphique
microrans examples                              # liste des cas fournis
microrans examples cavite_re100                 # copie modifiable dans le dossier courant
microrans run2d cavite_re100                    # calcul 2D (nom d'exemple ou fichier .toml)
microrans run2d plaque_plane_sa --set physics.model=sst --set solver.max_iter=3000
microrans run2d convection_naturelle_ra1e5
microrans run2d cylindre_re100_urans --set solver.time_scheme=rk3 --set solver.adjust_dt=true  # 16 à 30 min
microrans run2d cylindre_re100_urans --continue --set solver.t_end=200   # poursuivre un calcul
microrans run2d mon_cas_fin.toml --restart results/mon_cas/checkpoint.npz # partir d'un autre calcul
microrans polar naca0012_polaire --alpha -4 14 2      # polaire Cl(α), Cd(α), Cm(α)
microrans polar naca0012_polaire --alpha -4 14 2 -j 4 # idem, 4 points à la fois (4 cœurs)
microrans run2d sphere_re100_axisym                   # axisymétrique : sphère (2 s)
microrans run2d tuyau_thermique                       # tuyau chauffé, Nusselt local
microrans sweep cylindre_re20 --param physics.reynolds --values 10 20 40  # balayage
microrans mesh mesh_naca_multi -f msh su2 vtk foam   # mailler seulement, exporter
microrans mesh --preset cylinder-hybrid
microrans rans -m all                           # canal 1D, 4 modèles
microrans urans -m sst --scheme sdirk3          # canal 1D pulsé
microrans verify                                # vérification contre solutions exactes
microrans schemes -o docs                       # étude précision / coût des schémas en temps
```

Sorties d'un calcul 2D : `summary.json` (convergence, Cd, Cl, y⁺, Strouhal, Nusselt ; écoulement interne : débit, pressions
et température de mélange à chaque entrée et sortie, perte de charge),
`history.csv`, `wall_<patch>.csv` (Cp, Cf, y⁺, T, flux ; p, aire, normale et vecteur
frottement des faces : F = Σ (p n + τ) × aire redonne exactement les efforts du résumé, n
sortant du fluide, `tau_w` = composante tangentielle de τ), `fields.vtk` (ParaView ; VTK
« legacy » binaire, valeurs exactes en double précision ; `[output] vtk_format = "ascii"`
pour l'ancien format texte à 10 chiffres), figures, `checkpoint.npz` (sauvegarde pour
reprise).

**Sauvegarde et reprise** : `checkpoint.npz` est écrit à la fin, à l'arrêt demandé (bouton
« Arrêter » de l'interface, qui interrompt aussi un maillage non structuré ou hybride en
moins de 2 s ; en ligne de commande, un premier Ctrl-C termine l'itération en
cours et écrit tous les fichiers, un second arrête sans rien écrire) et toutes les 5 minutes
(`[output] checkpoint_minutes`). Sur le **même maillage**, la reprise est exacte (champs,
flux aux faces, niveaux de temps de BDF2/AB2, Δt adaptatif, historique ; en compressible
stationnaire, aussi le pilotage du CFL implicite, le limiteur gelé et la circulation du
tourbillon de champ lointain) : un calcul interrompu puis repris donne un résultat
identique au bit près (tests ; campagne 7 de `docs/audit_utilisateur.md` sur les exemples).
C'est vrai aussi du solveur **couplé** depuis le 23 décembre 2026 : la matrice factorisée,
réutilisée d'une itération à l'autre, est dans le fichier (32 768 mailles : 7.6 Mo et 0.4 s, au
lieu de 2.0 Mo et 0.1 s).
Si les réglages du solveur compressible ou l'écoulement amont changent à la reprise, le
pilotage du CFL repart de zéro (comme un nouveau calcul). Sur un
**autre maillage**, les champs sont interpolés (comme `mapFields` d'OpenFOAM) : cavité 128²
démarrée depuis une solution 32², 508 itérations au lieu de 1 135 (19 s au lieu de 45 s).
Changer de modèle de turbulence est possible (les variables absentes partent des valeurs
amont).

### Cas 3D

Un cas est en 3D quand son maillage l'est : `[mesh] type = "box"` (pavé d'hexaèdres), `"hole"`
(trou rond avec sa chambre d'entrée : [`docs/repere_tournant.md`](docs/repere_tournant.md) § 1) ou une section `[mesh.extrude]` ajoutée à n'importe quel maillage 2D (rectangle, blocs, O,
triangles, hybride, fichier, préréglage). Les vecteurs ont alors 3 composantes et les
formules peuvent utiliser `z` :

```toml
[mesh]                       # cylindre extrudé : maillage en O 2D puis 16 couches selon z
type = "ogrid"
n_around = 128
n_radial = 64
farfield_radius = 40.0
first_height = 0.01
[mesh.extrude]
z0 = 0.0
z1 = 4.0
nz = 16
periodic = [["back", "front"]]        # faces z (back : z0, front : z1) périodiques
[[bodies]]
type = "circle"
center = [0.0, 0.0]
radius = 0.5
name = "cylinder"
[physics]
reynolds = 20
[boundary.cylinder]
type = "wall"
[boundary.farfield]
type = "farfield"
U = [1.0, 0.0, 0.0]                   # 3 composantes en 3D
```

Faces z en symétrie (écoulement plan ; une seule couche donne alors le résultat 2D) :
retirer `periodic` et donner leur condition aux limites, comme à toute frontière
(`patch_types` ne suffit pas : sans ces lignes, « Conditions aux limites manquantes pour :
back, front ») :

```toml
[boundary.back]
type = "symmetry"
[boundary.front]
type = "symmetry"
```

```bash
microrans run2d conduite_carree_3d     # conduite carrée laminaire, solution exacte (8 s)
microrans run2d canal_turbulent_3d     # canal Re_τ = 395 extrudé, SA (12 s)
microrans run2d cavite_cubique_re100_3d   # cavité cubique (démonstration, 25 s)
microrans run2d trou_radial_tournant_3d   # trou radial tournant, chauffé, k-ω SST (5 min)
microrans mesh mon_cas_3d.toml         # maillage seul : .vtk (ParaView)
```

Sorties : `fields.vtk` (hexaèdres, prismes ; vitesse à 3 composantes) à ouvrir dans
ParaView, figures dans le plan z médian (ou `[output] slice_axis = "x"` / `"y"`,
`slice_value` = cote ; conduite carrée : section x = cte), sondes et profils `[x, y, z]`,
`wall_<patch>.csv`
avec z (τ_w = norme du frottement). Efforts : totaux, rapportés à ½U²·A_ref avec
`[physics] reference_area` (défaut L_ref × étendue en z : mêmes C_d, C_l, C_m que le 2D
pour un corps extrudé), C_s = effort latéral (selon z), C_m autour de l'axe parallèle à z
passant par `moment_center`. **Non disponibles en 3D** (refusés avant le calcul) :
axisymétrique, swirl, zones poreuses, disques actuateurs, solveur couplé, animations,
compressible, profil de débit parabolique.

Fichier Gmsh 3D : `[mesh] type = "file"`, `path = "piece.msh"` ; la dimension est lue dans
le fichier ; une frontière par groupe physique de surface ; `scale = 0.001` si la géométrie est
en mm. Exemple : `microrans run2d tube_gmsh_3d` (1 599 tétraèdres, 12 s).

Dans l'interface graphique : type de maillage « Pavé 3D », « Importer un fichier » pour un
`.msh` 3D, ou case « Extruder le maillage
2D en 3D » (cadre « 3D : extrusion selon z ») sous n'importe quel maillage 2D ; les vitesses
prennent alors une composante z (colonne `Uz` des conditions limites). Page Résultats :
champs (`Uz` compris) dans un plan x, y ou z = constante au choix (« Plan de coupe » : axe
et cote ; vide : plan médian) ; la figure montre les composantes de la vitesse dans le plan
et la vorticité normale au plan (ω_x, ω_y ou ω_z) ; plan x = cte vu selon (y, z), y = cte
selon (x, z). Profils entre deux points `x, y, z` ; la vue du maillage montre les frontières
en perspective, le plan et la coupe. Coupe x / y : polygone d'intersection de chaque cellule
(hexaèdres, prismes, et aussi tétraèdres, pyramides), 0.4 s pour 10⁶ cellules ; somme des
aires égale à l'aire exacte de la section (tests). Isosurfaces, plans obliques : ParaView
(`fields.vtk`).

### Format de cas (TOML, extrait)

Liste complète des clés, avec leur signification et leurs valeurs par défaut : [`docs/reference_cas.md`](docs/reference_cas.md) (générée à partir des clés que le logiciel vérifie).

```toml
[mesh]                     # rectangle | blocks | ogrid | cgrid | unstructured | hybrid | file
type = "hybrid"
h_max = 1.0
h_surface = 0.04
surface_angle = 6          # mailles plus petites où le corps est courbé (0 : pas constant)
layers = { n = 12, first_height = 2e-3, ratio = 1.2 }
[[bodies]]
type = "naca"              # circle | rectangle | ellipse | naca | polygon | spline | file (path = "p.dat")
code = "2412"
incidence = 4.0
name = "profil"
[physics]
reynolds = 1e6             # ν = U_ref L / Re ; U_ref = reference_velocity, sinon vitesse
                           # d'entrée (ou de paroi mobile), sinon 1 (glossaire)
model = "sst"              # laminar | sa | ke | kw | sst | sst_gamma (transition)
angle_of_attack = 4.0      # incidence de l'écoulement amont (°) ; Cd, Cl en axes écoulement
axisymmetric = false       # true : x = axe, y = rayon ; frontière d'axe : type = "axis"
swirl = false              # axisymétrique : rotation propre u_θ (U_theta / omega aux frontières)
[physics.viscosity]        # optionnel : fluide non newtonien (laminaire)
model = "carreau"          # power_law | carreau | cross | herschel_bulkley | bingham | casson
nu0 = 5.33e-5
nu_inf = 3.29e-6
lambda = 3.313
n = 0.3568
[rotation]                 # optionnel : repère tournant (docs/repere_tournant.md)
omega = 10.0               # rad/s ; 3D : [Ωx, Ωy, Ωz], ou rpm + axis ; center : point de l'axe
[energy]                   # optionnel : thermique
Pr = 0.71                  # Pr_t (Prandtl turbulent) : "kays-crawford" (défaut ; k-ε : 0.85) | "kays" | un nombre
beta = 3.4e-3
[scalars.c]                # optionnel : scalaire transporté (autant que voulu)
diffusivity = 1e-3         # ou schmidt = Sc ; Sc_t = 0.7 ; source = 1 : âge du fluide
initial = 0.0              # scheme = "linearUpwindLimited" (défaut, borné) | linearUpwind | kappa
[[porous]]                 # optionnel : zone poreuse (autant que voulu)
region = "rectangle"       # rectangle (x0 x1 y0 y1) | circle (center, radius) | expression
x0 = 3.0
x1 = 4.0
y0 = 0.0
y1 = 1.0
darcy = 1000.0             # 1/m² (ou permeability = 1e-3 m²) ; [d1, d2] + angle : anisotrope
forchheimer = 10.0         # 1/m
[[actuator_disk]]          # optionnel : hélice / éolienne (poussée, couple)
x0 = -0.075
x1 = 0.075
radius = 1.0
thrust_coefficient = 0.5   # ou thrust = T (> 0 : pousse vers +x) ; torque = Q (avec swirl)
mode = "turbine"           # turbine | propeller
[boundary.inlet]
type = "inlet"             # wall | inlet | outlet | symmetry | farfield | axis | pressure_inlet
U = [1.0, 0.0]             # ou flow_rate = Q (débit ; profile = "uniform" | "parabolic")
scalars = { c = 1.0 }      # valeur imposée (défaut 0 en entrée, flux nul ailleurs)
# scalar_flux = { c = 0.1 } : flux entrant imposé (paroi)
# pressure_inlet : p0 = pression totale (p = p0 − ½|U|² en entrée)
[initial]
restart = "results/grossier/checkpoint.npz"   # optionnel : repartir d'un calcul
[solver]
mode = "transient"         # steady | transient
algorithm = "auto"         # stationnaire : auto (§ 5.5) | coupled | SIMPLEC | SIMPLE
time_scheme = "auto"       # auto | euler | backward | crankNicolson | rk1..rk4 | ab2
dt = 0.01
t_end = 10.0
backend = "cpu"            # cpu | cuda | rocm | intel
convection_U = "kappa"     # § 5.4 ; kappa | linearUpwind | linearUpwindLimited | upwind
rhie_chow = "auto"         # § 5.4 : dissipation du couplage pression-vitesse (1 : complète)
wall_order = 2             # § 5.4 : ordre du frottement aux parois résolues (1 ou 2)
fmg_levels = 0             # démarrage multigrille (stationnaire) : niveaux grossiers
[sweep]                    # optionnel : microrans sweep <cas>
parameter = "physics.angle_of_attack"
range = "-4:14:2"          # ou values = [0, 5, 10]
jobs = 1                   # points calculés en parallèle (0 = tous les cœurs)
[output]
moment_center = [0.25, 0.0]   # Cm autour du quart de corde (positif = cabrer)
nusselt = "bulk"           # conduites : Nu local sur la température de mélange
probes = [[1.0, 0.0], [2.0, 0.5]]   # sondes : Ux, Uy, p à chaque itération (history.csv, probes.png)
average_from = 50.0        # instationnaire : moyennes et écarts-types (Ux_mean, p_rms…)
vtk_format = "binary"      # fields.vtk binaire (défaut) ou "ascii" (texte)
animate = "vorticity"      # instationnaire : animation_vorticity.gif (~100 images)
[[output.lines]]           # profil le long d'une ligne : line_sillage.csv / .png
name = "sillage"
start = [1.0, -2.0]
end = [1.0, 2.0]
```

Figures (G2, 2026-10-18) : `convergence.png` ne trace que les résidus, les sondes ont leur
figure `probes.png`. Dans les profils (`line_*.png`, « Profil » de l'interface) et les
sondes, une composante de vitesse inférieure à 1e-9 |U|max (ou une pression dont la
variation est inférieure à 1e-9 fois la pression dynamique maximale) est du bruit
d'arrondi : tracée constante, avec la mention « nul : bruit d'arrondi » ; entre 1e-9 et
1e-2, elle est tracée telle quelle avec sa taille relative (« petit : … ») ; les CSV restent
bruts. Point posé sur une face, une arête ou un sommet : moyenne des cellules qui le
contiennent ; vitesse normale nulle sur un plan de symétrie ou l'axe (C28, 22 décembre 2026).
Domaine plus de 50 fois plus long que large (tube de Sod) : figures de champs 2D
omises (illisibles), avec un avertissement ; profils par `[[output.lines]]`.

Axisymétrique : `[mesh] cut_axis = true` garde la moitié y > 0 d'un maillage autour d'un
corps (nombre pair de points autour) et nomme la coupe `axis`. Efforts et flux de chaleur
sont donnés sur 360° ; Cd est rapporté au maître-couple π L²/4 (`reference_area` sinon).

API Python : `from microrans.fv2d import Solver2D, Settings`, `from microrans.mesh2d import ...`
(voir `tests/` pour des exemples complets).

---

## 4. Ce que fait l'outil, et d'où viennent les méthodes

| Domaine | Méthode | Inspiration |
|---|---|---|
| Géométrie | objets CSG (union, différence, intersection), NACA 4 chiffres, splines, import `.dat` (Selig/Lednicer), `.csv`, `.svg`, `.dxf` | Gmsh, SolidWorks→DXF |
| Maillage | multi-blocs avec progression et arêtes courbes ; O-grid ; disque en quadrilatères ; maillage en C (profils) ; points resserrés selon la courbure du corps et vers le bord de fuite ; triangles (DistMesh) ; hybride couches limites + triangles ; qualité `checkMesh` | blockMesh, Gmsh, « inflation » Fluent |
| Formats | Gmsh `.msh` (2.2, 4.1 et 4.2, texte ou binaire, 2D et 3D, ordre 1), SU2, VTK, OpenFOAM `polyMesh` | — |
| Discrétisation | volumes finis colocalisés, polygones quelconques, gradient de Green-Gauss, valeurs ramenées au centre des faces quand le maillage est asymétrique (triangles, hybride, tétraèdres, profils : `[solver] gradient`), correction non orthogonale limitée, convection `kappa` (défaut, κ = 1/3), `linearUpwind`, `linearUpwindLimited`, `upwind`, frottement d'ordre 2 aux parois | OpenFOAM |
| Couplage p-U | SIMPLE / SIMPLEC ou **couplé** (u, v, p dans un seul système) en stationnaire, flux de Rhie-Chow sur la diagonale non relaxée et sans pseudo-temps (Majumdar 1988 ; solution indépendante de `relax_U` / `pseudo_cfl`), PIMPLE à projection incrémentale rotationnelle (instationnaire ; Guermond & Shen 2004), Rhie-Chow forme HbyA, `ddtCorr` cohérent (Tuković et al. 2018) | OpenFOAM ; « Coupled » de Fluent, pUCoupledFoam (foam-extend) |
| Temps | Euler, BDF2 à pas variable, Crank-Nicolson (θ automatique), RK1–RK4 et AB2 à projection, pas adaptatif sur le Courant, choix automatique, message si le calcul oscille d'un pas à l'autre | OpenFOAM, SU2, codes DNS |
| Solveurs linéaires | multigrille algébrique par agrégation (hiérarchie réutilisée), CG flexible, BiCGStab, LU creuse | GAMG d'OpenFOAM, PETSc |
| Turbulence | SA, k-ε LS, k-ω 2006, SST 2003 (formes NASA TMR), sources linéarisées par Newton ; ω est résolu sous la forme g = 1/√ω, linéaire près d'une paroi (C66, 1D : C71) ; k du k-ε diffuse sous une forme exacte pour √k linéaire, partout (C69) ; en repère tournant, SA et SST reçoivent la correction de rotation de Spalart et Shur | NASA TMR ; Kalitzin, Gould et Benton (1996, de mémoire) ; Smirnov et Menter (2009) |
| Transition | γ à une équation (Menter et al. 2015) couplé au SST : corrélation locale Re_θc(Tu_L, λ_θL), P_k × γ, D_k × max(γ, 0.1), P_k^lim ; γ à gradient nul en paroi ; détails `docs/transition.md` | Menter, Smirnov, Liu & Avancha (2015) ; implémentation SU2 « SLM » (équations vérifiées contre elle, article non consulté) |
| Parois | résolues (y⁺ ≈ 1) ou **lois de paroi** : loi de Spalding (viscosité pariétale), ω imposé dans les cellules pariétales, k à gradient nul, cisaillement de la loi de paroi pour la production | nutUSpaldingWallFunction, omegaWallFunction, kqRWallFunction d'OpenFOAM |
| Thermique | température, Boussinesq, flux / température imposés, Nusselt ; force aux faces + `fixedFluxPressure` ; Prandtl turbulent variable (Kays-Crawford) ou constant : `docs/chaleur_turbulente.md` | buoyantBoussinesq d'OpenFOAM |
| Scalaires passifs | transport convection-diffusion (D + ν_t/Sc_t), sources, limiteur de Barth-Jespersen (`linearUpwindLimited`), bilans par frontière, âge du fluide | `scalarTransport` / `cellLimited` d'OpenFOAM, UDS de Fluent |
| Non newtonien | ν(γ̇) : loi puissance, Carreau(-Yasuda), Cross, Herschel-Bulkley / Bingham (bi-viscosité), Casson ; ν pariétal au cisaillement de paroi ; itération de Picard, sous-relaxation locale réduite là où ν oscille | `generalisedNewtonian` d'OpenFOAM, « Non-Newtonian » de Fluent |
| Milieux poreux | Darcy-Forchheimer (vitesse superficielle), tenseurs anisotropes tournés, terme diagonal implicite, résistance incluse dans le gradient de pression imposé aux parois (`fixedFluxPressure`) | `explicitPorositySource` d'OpenFOAM, « Porous zone » de Fluent |
| Rotation propre | u_θ transportée (axisymétrique) : termes −ν_eff u_θ/r², −(∂ν_eff/∂r) u_θ/r, −u_r u_θ/r, force centrifuge u_θ²/r, parois tournantes (Ω r), couple pariétal avec τ_rθ = ν r ∂(u_θ/r)/∂r | `wedge` + 3e composante d'OpenFOAM, « Axisymmetric swirl » de Fluent |
| Repère tournant | vitesses relatives, pression réduite p − ½\|Ω×r\|² (centrifuge exacte à masse volumique constante), Coriolis tiré des débits (exactement équilibré par la pression en 2D), implicite en SIMPLEC, composantes résolues ensemble | `SRFSimpleFoam` d'OpenFOAM, « Moving reference frame » de Fluent |
| Disques actuateurs | poussée et couple répartis dans une zone mince (uniforme ou Hough-Ordway), C_T ou poussée imposés, vitesse au disque et puissance | `actuationDiskSource` d'OpenFOAM, « fan / virtual blade » de Fluent |
| Conditions limites | paroi (mobile), entrée (vitesse ou débit, profil uniforme ou parabolique), pression totale, sortie (pression uniforme `p` ou moyenne `p_mean`), symétrie, champ lointain (corrigé de la vitesse induite par un corps isolé : `fv2d/farfield.py`, C59), périodicité, axe | SU2 / OpenFOAM (`flowRateInletVelocity`, `totalPressure`) |
| Axisymétrique | secteur d'un radian (volumes et surfaces pondérés par r), gradient avec faces latérales, contrainte circonférentielle −2ν_eff u_r/r², déformation (u_r/r)², moyenne des diagonales dans H/A | `wedge` d'OpenFOAM, « Axisymmetric » de Fluent |
| Arrêt | résidus normalisés (OpenFOAM) ou stabilisation des efforts (moniteurs Fluent) | — |
| Études | reprise exacte / interpolation sur un autre maillage ; démarrage multigrille ; polaire (incidence de l'écoulement, continuation) ; balayage de n'importe quel paramètre | `mapFields`, FMG de Fluent, polaires Fluent / SU2 |
| Post-traitement | sondes (suivi à chaque itération), profils le long d'une ligne (cellule + gradient), moyennes et écarts-types temporels (reprise exacte), animations GIF à échelle de couleurs fixe | `probes`, `sample`, `fieldAverage` d'OpenFOAM |
| Compressible | solveur en densité : Roe (correction d'entropie de Harten) ou HLLC, MUSCL + limiteur de Venkatakrishnan, implicite (jacobienne d'ordre 1, GMRES + Gauss-Seidel symétrique) ou Runge-Kutta SSP, champ lointain à invariants de Riemann + tourbillon ponctuel ; détails `docs/compressible.md` | SU2 ; Blazek, « Computational Fluid Dynamics » (2015) ; Toro (2009) |
| Matériel | CPU (NumPy/SciPy) ou GPU (CuPy) par un module de tableaux interchangeable | — |

---

## 5. Méthodes numériques et choix (justifiés par des mesures)

### 5.1 Intégration en temps : quel schéma, et pourquoi pas RK4 partout ?

Tous les schémas sont implémentés et leur **ordre de convergence est vérifié** (tests
automatiques, écoulement de Womersley où la pression est uniforme) :

| Schéma | Type | Ordre théorique | Ordre mesuré 1D | Ordre mesuré 2D | Stabilité |
|---|---|---|---|---|---|
| `euler` | implicite | 1 | 1.00 | 1.00 | L-stable |
| `bdf2` / `backward` | implicite multipas | 2 | 2.00 | 1.99 | L-stable (A-stable) |
| `cn` / `crankNicolson` | implicite | 2 | 2.00 | 2.01 | A-stable, **pas** L-stable |
| `sdirk2` (1D) | implicite 2 étages | 2 | 2.00 | — | L-stable |
| `sdirk3` (1D) | implicite 3 étages | 3 | 2.9 | — | L-stable |
| `rk2` (Heun) | explicite | 2 | 2.02 | 2.03 | Courant ≲ 0.85, diffusion Dn ≲ 1 |
| `rk3` (SSP) | explicite | 3 | 3.01 | 3.07 | Courant ≲ 1.2, Dn ≲ 1.25 |
| `rk4` | explicite | 4 | 4.1 | 4.10 | Courant ≲ 1.4, Dn ≲ 1.39 |
| `ab2` | explicite multipas | 2 | 2.0 | 2.01 | Courant ≲ 0.5, Dn ≲ 0.5 |

Avec un modèle de turbulence (canal pulsé 1D, k-ω et SST, Re_τ = 395, 96 mailles, contre SDIRK3 à 2 048 pas, 28 décembre 2026) :
euler 1.0, bdf2 2.0, cn 2.0, sdirk2 2.0, sdirk3 2.9 à 3.0 en moyenne ; k-ω, 48 mailles : rk2 2.0, rk3 3.1, ab2 2.0. Comme avant C71.

(limites de Courant. Théorie 1D, rk2 / rk3 / rk4 / ab2 : 0.87 / 1.62 / 1.74 / 0.58 avec `kappa`,
1.00 / 1.17 / 1.38 / 0.49 avec `linearUpwind`. Mesure, tourbillon advecté 24² : stable jusqu'à
1.29 / 1.87 / 2.01 / 0.67 et 1.25 / 1.36 / 1.61 / 0.56. Le tableau tient dans les deux cas.)

**Coût à précision donnée** (`microrans schemes`, figure ci-dessous) :

![Précision / coût des schémas](docs/schemas_temps.png)

- **URANS résolu à la paroi (1D, SA, Re_τ = 395)** : un schéma explicite doit respecter
  Δt ≲ Δy²/ν_eff à la paroi (y⁺ ≈ 0.3) et même le puits raide de ω : il faut ~20 000 pas par
  période (RK3 : 13.9 s) contre 8 à 16 pas en implicite (0.1–0.3 s). À coût égal, SDIRK2 /
  SDIRK3 / Crank-Nicolson sont **10 à 100× plus précis** que BDF2 (erreur à 16 pas : BDF2
  1.3e-2, CN 3.8e-4, SDIRK2 6.3e-5, SDIRK3 1.9e-5). → **défaut 1D : `sdirk2`** (L-stable, 64
  pas/période, erreur ~4e-6).
- **Convection dominante, laminaire (2D, tourbillon advecté)** : RK2/RK3/AB2 explicites sont
  **3 à 8× moins chers** que PIMPLE pour une précision égale (pas de système implicite pour U,
  Laplacien de pression constant factorisé une seule fois).
- **Cylindre Re = 100, maillage 96×64 résolu à la paroi** :

  | Schéma | Δt | Calcul par unité de temps | St | C_d moyen | amplitude C_l |
  |---|---|---|---|---|---|
  | BDF2 | 0.05 (Courant ≈ 1.9) | 1.1 à 2.2 s | 0.1603 | 1.342 | 0.389 |
  | Crank-Nicolson | 0.05 | 1.3 à 2.6 s | 0.1604 | 1.322 | 0.345 |
  | BDF2 | 0.01 | 7.1 à 9.9 s | 0.1613 | 1.313 | 0.322 |
  | Crank-Nicolson | 0.01 | 7.4 s | 0.1614 | 1.310 | 0.314 |
  | RK3 (Δt limité par la diffusion pariétale) | ≈ 0.0036 | 12 à 13 s | 0.1615 | 1.306 | 0.305 |

  (mesuré le 23 décembre 2026 avec C61 ; R = 30 diamètres ; t = 200, RK3 : t = 150 ; statistiques
  sur la seconde moitié. Durées : deux séries du même jour, avant C59, un cœur par calcul, 2 à 4 calculs
  en même temps.) Les trois schémas tendent vers le même résultat, à 0.5 % près sur C_d. St et C_d sont
  0.8 et 1.2 % plus bas qu'avant C59 : la frontière lointaine ne resserre plus l'écoulement.
  La version précédente de ce README attribuait l'amplitude de C_l trop forte au maillage :
  c'était surtout l'**erreur en temps de BDF2** à Courant 2. Crank-Nicolson au même Δt s'en
  approche pour le même coût.
- **Pourquoi pas RK4 partout ?** RK4 n'apporte rien par rapport à RK3 en 2D ici : dès que Δt
  respecte la stabilité, l'erreur spatiale domine (tourbillon advecté 32 × 32, Courant 1 : 3.2e-3 pour RK3, 3.1e-3 pour RK4,
  et 3.1e-3 pour tous les deux à Courant 0.25 ; à maillage fixé, l'erreur en temps de RK3 sur U est de l'ordre de 1e-6 sur la
  cavité forcée ci-dessous). RK4 coûte un étage de plus pour la même précision finale.

**Choix automatique (`time_scheme = "auto"`, défaut 2D)** : RK3 explicite si le Δt demandé est
stable et que la diffusion pariétale ne limite pas le pas ; sinon Crank-Nicolson en laminaire ;
BDF2 (L-stable) avec un modèle de turbulence, une zone poreuse, ou quand Crank-Nicolson demanderait
un θ de plus de 0.62 pour rester stable (triangles, hybride, Courant de plus de 12). `adjust_dt = true` adapte Δt au Courant
`max_co` (et à la limite de diffusion des schémas explicites), comme `adjustTimeStep`
d'OpenFOAM. Un avertissement est émis si un Δt fixe dépasse la stabilité d'un schéma explicite.

**Résultat indépendant de Δt.** La correction `ddtCorr` « à la OpenFOAM » (coefficient adaptatif)
rendait la solution PIMPLE dépendante du pas de temps ; la forme de Tuković, Perić & Jasak (2018)
(`ddt_phi_coeff = 1`) ne suffisait pas : dès que a_P varie d'une maille à l'autre, et aux sorties, il
restait une dépendance. Le womersley du tableau ci-dessus (pression uniforme) ne pouvait pas la
montrer. Depuis le 23 décembre 2026 (C54), l'écart c entre le débit d'une face et la vitesse
interpolée suit sa propre équation, r₀ ∂c/∂t + c = D(p), avec r₀ = V/a_P sans le terme en temps.
Tous les schémas (implicites et à projection) la résolvent. Mesuré
(`tools/audit/c23_ordre_en_temps.py`, cavité forcée 16 × 16, Δt de 0.05 à 0.00625 ; RK3 :
0.0125 à 0.0016) :

| | avant | maintenant |
|---|---|---|
| état stationnaire poursuivi en BDF2, cavité forcée (Δt = 0.05 / 0.0125) | dérive de 1.5 / 2.6 % | 1e-9 |
| idem en RK3 (Δt = 0.02) | 5 % | 2e-9 |
| idem en BDF2, coude avec sortie (Δt = 0.05 / 0.0125) | 0.9 / 1.7 % | 5e-11 |
| ordre de BDF2 sur U et p, 2 itérations externes : laminaire | 0.8 à 1.1 | 1.9 à 2.3 |
| ordre de BDF2, toutes grandeurs : SA, SST, k-ω | 0.5 à 1 | 1.6 à 2.2 |
| RK3 : écart sur U entre deux Δt successifs, laminaire | 2e-3 à 7e-3 | 1e-6 à 5e-6 |

L'ancien écart diminuait avec le maillage (terme en O(h²)). **Contrepartie mesurée** : l'ancien RK3
perdait à petit Δt la dissipation de Rhie-Chow, ce qui le rendait, sur des écoulements réguliers,
plus précis que les autres schémas (cavité forcée 32 × 32 comparée à 96 × 96 : 0.9 à 1.2 % d'erreur selon
Δt, contre 2.0 % maintenant, comme en stationnaire).

Restent d'ordre 1 : la **pression en Crank-Nicolson** (c'est celle du milieu du pas : les efforts de
pression ont Δt/2 de retard sur le temps affiché ; moyennes, amplitudes et fréquence inchangées) ; la
**pression des schémas à projection** (RK, AB2 ; écarts de 1e-4 à 5e-4) ; et, avec ces schémas, la
turbulence, la température et les scalaires, qui avancent en Euler implicite.

**Grands pas de temps (C61).** Entre C55 et C60, les schémas implicites étaient instables sur
maille fine de paroi, le plus souvent sans message (`docs/calculs_a_refaire.md`). La pression est
maintenant corrigée par une projection incrémentale rotationnelle : p′ avec le coefficient 1/a₀
(a₀ : terme en temps), puis p ← p + p′ − ν∇·u*. Le pas de temps complet est stable pour tout ν Δt/h² testé
(analyse de von Neumann ; cavités à ν Δt/h² = 265 et 660). Il se vérifie en poursuivant un calcul en temps
jusqu'au régime établi, qui doit être celui du calcul stationnaire (`tools/dev/banc_instationnaire.py`) :

| C_d, Δt = 0.5 | avant C55 | C55 à C60 | maintenant | stationnaire |
|---|---|---|---|---|
| cylindre Re = 20, O 96 × 64 (Courant ≈ 19) | 2.336 | 11.8 | 2.015 | 2.011 |
| sphère Re = 100 | 1.750 | divergence | 1.0882 | 1.0882 |
| cylindre Re = 20, triangles / hybride | — | divergence | 2.250 / 2.236 | 2.250 / 2.236 |

**Crank-Nicolson n'amortit rien** à θ = 0.5 : les termes explicites (convection d'ordre 2, diffusion non
orthogonale) y font grandir les petites échelles dès un Courant de 1.25 avec une itération externe, 2 à 3
avec deux. Mesuré sans protection : C_d = −3 800 (O, Courant 19), 20 000 (hybride), C_d ± 0.5 et St = 2 (O,
192 × 128, Courant 1.85). `cn_theta = "auto"` (défaut) garde θ = 0.5 jusqu'à un Courant de 1, puis prend le plus
petit θ stable d'après l'analyse de von Neumann, arrondi au-dessus (`tools/audit/c25_stabilite_theta.py` ; 0.565
à Courant 2, 0.604 à 5, plus sur triangles ; `linearUpwind` : 1 − 0.5/C). BDF2 et Euler sont stables à tout Courant
testé. Malgré θ > 0.5, Crank-Nicolson reste le plus précis au même Δt (cylindre Re = 100, 96 × 64 ; à petit pas,
C_d 1.310 et C_l 0.31) :

| Δt (Courant) | C_d, Crank-Nicolson / BDF2 | amplitude C_l, Crank-Nicolson / BDF2 |
|---|---|---|
| 0.05 (1.8) | 1.322 / 1.342 | 0.345 / 0.389 |
| 0.1 (3.7) | 1.335 / 1.376 | 0.383 / 0.473 |
| 0.2 (7.4) | 1.361 / 1.430 | 0.463 / 0.612 |

Si la vitesse change de sens à chaque pas, un message le dit pendant le calcul, et `summary.json` le garde.

### 5.2 Solveurs linéaires (80 % du temps de calcul avant optimisation)

- **Pression** : multigrille algébrique par agrégation de paires (comme le GAMG d'OpenFOAM) :
  hiérarchie construite une fois sur le graphe du maillage, opérateurs grossiers recalculés par
  simples sommes indexées, lisseur Gauss-Seidel symétrique (noyau C de pyamg) ou Chebyshev
  (vectorisé, GPU), correction grossière mise à l'échelle + gradient conjugué flexible.
  LU creuse pour les petits maillages et les tolérances serrées.
- **Vitesse, turbulence, température** : BiCGStab + Jacobi à tolérance relative 0.1 en
  stationnaire (comme `relTol` d'OpenFOAM).

Pression, Laplacien sur O-grid (tolérance 1e-6) :

| Cellules | LU creuse (MMD) | pyamg | AMG maison |
|---:|---:|---:|---:|
| 20 000 | 58 ms | 99 ms | 70 ms |
| 80 000 | 383 ms | 311 ms | 216 ms |
| 320 000 | 3.7 s | 1.9 s | 1.2 s |

### 5.3 CPU ou carte graphique

Le même code s'exécute sur plusieurs matériels en changeant le module de tableaux (`xp`) :

| `backend` | Matériel | Bibliothèque (version Python seulement) | Vérification honnête |
|---|---|---|---|
| `cpu` (défaut) | processeur | NumPy / SciPy | toute la validation de ce README |
| `cuda` (alias `gpu`) | cartes NVIDIA | `pip install cupy-cuda12x` | « faux GPU » (`tests/fake_device.py`) : stationnaire, 4 schémas en temps, 4 modèles de turbulence, scalaires, non newtonien, zones poreuses ; **jamais sur une vraie carte** |
| `rocm` | cartes AMD (Linux) | CuPy compilé pour ROCm | même code que `cuda` ; jamais exécuté |
| `intel` | cartes et puces Intel (Arc, Iris Xe, UHD) | `pip install dpnp` (~2.5 Go avec oneMKL) | exécuté sur processeur via le runtime OpenCL d'Intel : laminaire identique au CPU à 1e-15 (même algorithme) ; turbulent (SA, SST) convergé : U_b identique à 8 chiffres, écart ≤ 1.2e-7 ; **jamais sur une vraie carte Intel** |

Les exécutables téléchargeables sont **CPU seulement** (dpnp ou CuPy pèsent des Go).
Condition indispensable : **double précision (FP64)** matérielle ; le backend la vérifie et
refuse sinon. Gain attendu seulement pour de gros maillages (≳ 10⁵ cellules) : chaque
itération enchaîne des milliers de petites opérations dont le coût de lancement domine en
dessous. Mesure sur processeur via OpenCL (dpnp, runtime Intel) : 100 à 150 fois **plus
lent** que NumPy (1 024 à 16 384 cellules) — ce n'est pas le matériel visé, mais cela montre
que le surcoût par opération est le vrai facteur limitant. Une puce intégrée partage la
mémoire (et son débit) avec le processeur : gain probablement modeste.

**Mesurer sur sa machine** (le gain ne se devine pas) : `microrans devices` liste les
matériels visibles et leur double précision ; `microrans bench --backend intel` (ou `cuda`,
`rocm`) compare CPU et carte sur des cavités de 4 096 à 65 536 cellules (même algorithme des
deux côtés, écart affiché). Sélection d'un matériel Intel précis : `backend =
"intel:opencl:gpu"`, `"intel:level_zero:gpu"`, `"intel:cpu"`.

### 5.4 Autres choix

- **Stationnaire** : couplé ou SIMPLEC, choisi automatiquement (§ 5.5 ; SIMPLEC :
  relaxation U auto 0.9 / 0.7 selon la non-orthogonalité),
  tolérance de pression relâchée (0.01) ; arrêt sur les résidus normalisés (`tol`),
  accepté seulement si chaque composante de l'effort de chaque paroi est restée à
  `forces_check` = 1e-4 près (relatif) de sa valeur sur les 100 dernières itérations, ou sur
  le dernier cinquième d'un calcul long (garde-fou du 17 octobre 2026 : à `tol = 1e-5` seul,
  NACA 0012 SA, efforts encore à 0.6 à 1.3 % de leur valeur finale ; jugé par composante
  depuis le 22 décembre : la norme cachait la traînée d'un profil derrière sa portance, 35
  fois plus grande ; sur 11 calculs enregistrés, chaque composante à 7e-5 au plus de sa
  valeur finale, contre 2e-3 avant ; +10 % d'itérations sur les exemples ; l'historique des
  efforts suit le calcul dans une reprise, compressible : `docs/compressible.md`, § 3.6), ou sur la
  stabilisation des efforts (`monitor_tol` : chaque composante a varié de moins de
  `monitor_tol` entre les deux bouts de la fenêtre de 100 itérations). Mesuré le 19 octobre
  2026 sur 24 calculs enregistrés (exemples, points de polaire) : erreur restante jusqu'à
  2.8 fois `monitor_tol` (1e-5 : 2.8e-5 à 14° ; 1e-3 : 2.3e-3 sur le tuyau SST, qui
  converge lentement) ; aucun arrêt faussé par un passage par un extremum (contrairement au
  premier garde-fou de C25). `monitor_tol` peut ne jamais se déclencher quand une composante
  d'effort est nulle (C_l d'un corps symétrique : cylindre Re 20, de 1e-5 à 1e-3) : l'arrêt
  se fait alors sur `tol`.
- **Maillages très fins et étirés** : la sous-relaxation implicite équivaut à un pas de
  pseudo-temps local ∝ Δy²/ν dans les mailles minces, d'où O(N²) itérations. Réglé pour la
  **turbulence** le 22 décembre 2026 (`relax_turb_cfl = 20`) : l'ajout à la diagonale est
  borné par V·(taux convectif / 20 + |rot U| / 2.5, + 5 β*ω en k-ω) ; la diffusion, linéaire
  et implicite, n'est plus freinée. Avec le solveur couplé (§ 5.5, qui n'a pas ce frein sur
  la vitesse), le nombre d'itérations ne dépend presque plus du maillage — canal Re_τ = 395,
  `tol = 1e-6`, 96 / 192 / 384 mailles : SA 53 / 34 / 48 itérations (avant : 187 / 546 /
  plus de 1 500), SST 137 / 176 / 209 (avant : 209 / 439 / 1 331), mêmes débits à 4e-4 près.
  Avec SIMPLEC, la vitesse reste freinée (1 371 itérations à 96 mailles) : prendre le couplé.
  En SA, la borne compte aussi la source explicite c_b2|∇ν̃|² (0.2 S/ν̃, 23 décembre 2026, C38) :
  sans elle, le couplé divergeait sur un maillage en C à champ lointain éloigné (28e itération à
  100 cordes, 11e à 300) ou, avec le gradient corrigé (C37), à 14° ; avec elle, 81, 88 et 187 itérations, et +4 au plus ailleurs.
  Pas de borne en k-ε : elle n'y gagne rien et, trop faible, elle laisse le canal
  **relaminariser**. L'option `pseudo_cfl` (pas local fondé sur le seul Courant convectif,
  comme SU2) reste disponible ; elle converge plus lentement que SIMPLEC sur les cas externes.
- **k, ε et ω restent positifs** (23 décembre 2026, C40 et C56) : la correction non orthogonale de
  leur diffusion va au second membre de la maille qui reçoit et, divisée par la variable, à la
  diagonale de celle qui cède ; elle est bornée par Γg·(|φ_N − φ_P| + min(φ_P, φ_N)), ce qui
  n'agit que près des parois et s'efface quand on raffine.
- **k, ε et ω résolus avec la même précision relative dans chaque maille** (C58) : ω vaut 1e7 fois
  plus à la paroi qu'au bord de la couche limite. Avec une tolérance sur la norme globale, le
  solveur linéaire s'arrêtait dès que les mailles de paroi étaient justes ; ailleurs, ω était faux
  de 97 % au plus et de 14 % en moyenne (k-ω, NACA 0012, 64 mailles, 5e itération), et ν_t = k/ω
  montait à 1e6 ν. L'équation de chaque maille est maintenant divisée par la taille de sa variable :
  3 % au plus, 0.3 % en moyenne. Mêmes solutions en k-ω et SST. Prix : SST demande 331 itérations au
  lieu de 270 sur ce profil à 128 mailles (296 contre 292 à 96).
- **k-ε près des parois** (C69, 28 décembre 2026) : la diffusion visqueuse de k et le terme D = 2ν|∇√k|² sont résolus ensemble,
  2√k ∇·(ν∇√k), exact là où k ∝ y² ; à part, leurs erreurs ne se compensaient pas et k restait faux de 24 à 43 % dans la première
  maille, quel que soit le maillage. Terme E (dérivée seconde de la vitesse) : pente entre centres voisins, au lieu du gradient du
  gradient, dans les quadrangles, les hexaèdres et entre les bases des prismes. Tuyau, 48 mailles : débit à −1.5 % de la solution
  exacte du modèle au lieu de −2.4 %, 688 itérations au lieu de 592. Ancien calcul : `[physics.model_options] compact_terms = false`.
- **k-ε stationnaire part de quelques itérations de SST** (C58 ; 100 avec le couplé, 400 avec SIMPLEC, comptées
  à part), puis ε = 0.09 k ω. Launder-Sharma a plusieurs solutions stationnaires et un champ de
  départ uniforme mène à l'une ou l'autre, ou à aucune. NACA 0012 de l'exemple, 128 mailles :
  converge avec le couplé (371 itérations), avec SIMPLEC (563) et en maillage en C (387 avec les réglages de l'exemple ; 1 163 si
  l'on exige des résidus de 1e-6 : k dérive longtemps dans le sillage, avant C69 aussi, efforts stables dès 300). Le résultat dépend quand même du départ (§ 8, point 5). Sans effet en instationnaire ni en
  reprise.
- **Thermique / Boussinesq** : la force est évaluée **aux faces** dans le flux de Rhie-Chow et
  la condition de pression pariétale vaut ∂p/∂n = f·n (`fixedFluxPressure`) : une cavité
  stablement stratifiée reste au repos (|U| < 1e-6 ; 15 avec un gradient de pression nul, d'où
  la correction). Sous-relaxation de la température : `relax_T = 1` converge 3 à 5 fois plus
  vite en convection naturelle (de Vahl Davis, SIMPLEC : Ra = 10³ 452 → 153 itérations,
  10⁵ 264 → 85, 10⁶ 650 → 124, Nusselt identique) mais **diverge** sur une stratification
  stable (Ra = 10⁵) : le défaut reste 0.9 avec flottabilité, l'exemple de convection naturelle
  utilise 1. Sans flottabilité (`beta = 0`), le défaut est 1 depuis le 23 décembre 2026.
- **Précision à maillage donné** (C55, 23 décembre 2026). Trois réglages par défaut ont changé ;
  l'ordre reste 2, l'erreur diminue :
  - `convection_U` et `convection_T = "kappa"` : (1 − κ)·`linearUpwind` + κ·moyenne des deux
    cellules ; `convection_kappa = "auto"` : κ = 1/3 entre deux quadrangles ou deux hexaèdres,
    0 (`linearUpwind`) ailleurs, où κ = 1/3 est moins bon : Poiseuille à Re = 1000, 7 810
    tétraèdres, erreur sur U 5.3e-2 et pas de convergence en 800 itérations, contre 9.9e-3 en 264 ;
    cavité à Re = 1000, 1 024 et 4 164 triangles, erreur sur le minimum de u 3.6 et 0.7 %, contre
    1.9 et 0.2 % ;
  - `rhie_chow = "auto"` : la dissipation ajoutée pour coupler pression et vitesse est réduite
    au quart dans les quadrangles et les hexaèdres, entière ailleurs (sur triangles, la réduire
    n'apportait rien) ;
  - `wall_order = 2` : frottement et flux pariétaux d'ordre 2 aux parois résolues, dans les
    équations comme dans les efforts affichés (sans effet avec les lois de paroi).

  Anciens réglages : `convection_U = "linearUpwind"`, `convection_T = "linearUpwind"`,
  `rhie_chow = 1`, `wall_order = 1` (mêmes résultats qu'avant au bit près, sauf non newtonien).

  | Cas (référence ou valeur convergée en maillage) | Avant | Maintenant |
  |---|---|---|
  | Poiseuille, 8 mailles : débit (exact) | +3.1 % | exact à 1e-7 |
  | Conduite carrée 3D, 16² : débit (exact) | +1.5 % | −0.17 % |
  | Écoulement ABC 3D, 16³ : erreur sur U (exact) | 7.1e-3 | 3.1e-3 |
  | Tourbillon advecté 32², RK3 : erreur sur U (exact) | 1.13e-2 | 3.2e-3 |
  | Sphère Re = 100, 1 024 mailles : C_d (1.0883) | +0.28 % | −0.06 % |
  | NACA 0012 SA, 64 / 128 mailles sur le profil : C_d (0.0119) | +28 / +3 % | +7 / +0.8 % |
  | Cavité Re = 1 000, 32² / 64² / 96² : u minimal (Botella et Peyret 1998) | −7.0 / −1.9 / −0.90 % | −5.7 / −1.6 / −0.75 % |
  | Convection naturelle Ra = 10⁵, 48² : Nusselt (4.5216) | +0.32 % | −0.19 % |

  κ = 1/3 est un compromis : la cavité à Re = 1 000 serait 5 fois plus précise avec κ = 0
  (−1.1 / −0.23 / −0.12 %), le profil et le cylindre préfèrent κ plus grand. Fluides non
  newtoniens : la viscosité est évaluée aux faces, plus interpolée des cellules. Mêmes nombres
  d'itérations qu'avant à 20 % près sur les cas mesurés, grâce à un filtre des oscillations de
  pression dans SIMPLEC (sans lui, cavité cubique 16³ : 262 itérations au lieu de 88).
- **Turbulence** : termes sources linéarisés par Newton (partie explicite ≥ 0, puits implicite),
  indispensable aux grands pas de temps.

### 5.5 Solveur couplé pression-vitesse (`[solver] algorithm = "coupled"`)

À chaque itération, u, v et p sont résolus **ensemble** dans un seul système creux
(3 inconnues par cellule, rangées cellule par cellule) au lieu d'alterner prédiction de la
vitesse et correction de pression. Mêmes équations discrètes que SIMPLE ; la ligne de
continuité est le bilan des flux de Rhie-Chow calculés avec la diagonale **physique**
(non relaxée, sans pseudo-temps, Majumdar 1988) : la solution convergée ne dépend ni de
`relax_U` ni de `pseudo_cfl` (vérifié à 1e-6 près, `tests/test_coupled.py`). Turbulence,
température et scalaires restent résolus séparément après chaque itération (comme le
« Coupled » de Fluent). Résolution : LU creuse (SuperLU, ordre minimum-degré, pivots sur
la diagonale) **réutilisée** comme préconditionneur de GMRES aux itérations suivantes tant
qu'elle reste efficace (1 à 27 factorisations par calcul) ; ILU au-delà de 200 000
cellules (non mesuré). CPU seulement. `relax_U` automatique : 1 (0.9 avec flottabilité).
Le système est rendu sans dimension par la vitesse de référence (C41, 23 décembre 2026) :
les itérations ne dépendent plus de l'unité de vitesse.

Mesures sur tous les exemples stationnaires (un cœur ; SIMPLEC avec ses réglages par
défaut, couplé avec `relax_U = 1` ; temps de calcul hors maillage) :

| Cas | Cellules | SIMPLEC | Couplé | Gain |
|---|---:|---:|---:|---:|
| Cavité Re = 100 | 4 096 | 351 it., 3.9 s | 14 it., 0.4 s | ×10 |
| Cylindre Re = 20 | 6 144 | 182 it., 3.5 s | 19 it., 0.8 s | ×4.3 |
| Sphère Re = 100 (axisymétrique) | 4 096 | 101 it., 1.4 s | 15 it., 0.4 s | ×3.2 |
| Tuyau, convection forcée | 2 880 | 174 it., 2.7 s | 28 it., 0.6 s | ×4.7 |
| Disque actuateur (éolienne) | 7 200 | 156 it., 3.8 s | 18 it., 0.8 s | ×5.0 |
| Filtre poreux | 3 840 | 140 it., 2.1 s | 20 it., 0.5 s | ×4.1 |
| Mélange de deux courants (scalaires) | 5 120 | 202 it., 7.0 s | 83 it., 2.8 s | ×2.5 |
| Sang, Carreau (non newtonien) | 2 400 | 119 it., 1.0 s | 29 it., 0.4 s | ×2.3 |
| Tuyau turbulent SST | 128 | 2 663 it., 9.7 s | 516 it., 1.9 s | ×5.2 |
| NACA 0012, SA (17 octobre 2026, sans limiteur non orthogonal, garde-fou `forces_check`) | 8 192 | 636 it., 29.8 s | 109 it., 9.6 s | ×3.1 |
| Plaque plane SST, lois de paroi | 2 688 | 231 it., 3.6 s | 101 it., 2.4 s | ×1.5 |
| Plaque plane SA | 7 168 | 291 it., 9.3 s | 109 it., 6.5 s | ×1.4 |
| Plaque plane, transition SST-γ (T3A) | 13 760 | 448 it., 54.1 s | 503 it., 74.1 s | **×0.73** |
| Convection naturelle Ra = 10⁵ (`relax_T = 1`, `relax_U` auto) | 2 304 | 85 it., 0.9 s | 54 it., 0.95 s | **×0.94** |

Taille du maillage (laminaire) : le nombre d'itérations couplées ne dépend presque pas du
maillage, celui de SIMPLEC augmente.

| Cas | Cellules | SIMPLEC | Couplé | Gain | Mémoire (couplé, processus) |
|---|---:|---:|---:|---:|---:|
| Cavité Re = 100 | 16 384 | 1 135 it., 54.6 s | 13 it., 2.0 s | ×27 | 0.3 Go |
| Cylindre Re = 20 | 17 920 | 441 it., 24.6 s | 20 it., 2.7 s | ×9 | 0.3 Go |
| Cylindre Re = 20 | 40 960 | 844 it., 102 s | 21 it., 6.9 s | ×15 | 0.5 Go |
| Cavité Re = 100 | 60 025 | — | 14 it., 13.4 s | — | 0.65 Go |
| Cavité Re = 100 | 90 000 | — | 13 it., 16.7 s | — | 0.94 Go |
| Cavité Re = 100 | 160 000 | — | 13 it., 38.7 s | — | 1.65 Go |

Résultats identiques à l'erreur de discrétisation près : efforts, Nusselt et flux à
0.05 % ou mieux, sauf le NACA (C_d +0.9 %, C_l −0.24 %). Cet écart venait de SIMPLEC, dont
la dissipation de Rhie-Chow dépendait de `relax_U` : NACA SIMPLEC C_d = 0.012548 à
`relax_U = 0.7` (défaut de ce maillage), 0.012475 à 0.5 ; couplé 0.012660 à `relax_U = 1`
comme à 0.8. Corrigé le 14 octobre 2026 (C24) : SIMPLEC donne maintenant 0.012660 (même
dissipation, diagonale physique). Itérations et temps du tableau mesurés avant cette
correction ; itérations SIMPLEC depuis, sur les 19 exemples stationnaires : −1 % à +3.7 %,
bien moins que la variation des durées d'un jour à l'autre (jusqu'à 1.7 fois) : les
rapports du tableau restent valables. Ligne du NACA remesurée le 17 octobre 2026 (limiteur
non orthogonal retiré, garde-fou `forces_check` ; avant : 834 it., 37.4 s contre 170 it.,
11.7 s) ; SIMPLEC et couplé y donnent le même C_d (0.012658) et C_l à 1e-5 près. Le
garde-fou ajoute aussi des itérations au couplé quand il converge vite (cylindre 19 → 27,
NACA 80 → 109).

Depuis la relaxation locale de la turbulence (22 décembre 2026, § 5.4), itérations du couplé
avec les réglages des exemples : NACA 109 → 65, plaque plane SA 181 → 79, transition T3A
590 → 395 (SIMPLEC : 531 → 397), lois de paroi 153 → 145 ; SIMPLEC : NACA 636 → 626, plaque SA
363 → 405 ; efforts identiques à 5e-6 près. Durées du tableau non remesurées depuis.

**Ce qu'il faut en retenir :**
- **Laminaire** : 2 à 27 fois plus rapide, et le gain **augmente avec le maillage**.
- **Turbulent** : 1.4 à 5 fois plus rapide ; ce sont les équations de turbulence,
  toujours résolues séparément, qui fixent le nombre d'itérations. **Plus lent** sur la
  transition (T3A) : l'équation de γ domine et une itération couplée coûte ~20 % de plus.
- **Convection naturelle** : pas de gain (température résolue à part). Avec
  `relax_U = 1` et `relax_T = 1` le couplé ne converge pas (cycle) ; d'où `relax_U = 0.9`
  automatique avec flottabilité. de Vahl Davis, `relax_T = 1` : Ra = 10³ 151 it. / 2.0 s
  (SIMPLEC 153 / 1.6 s), 10⁶ (96²) 120 it. / 10.3 s (SIMPLEC 124 / 5.1 s).
- **Mémoire** : factorisation LU, ~1 Go pour 100 000 cellules ; comparable à SIMPLEC
  jusqu'à ~40 000 cellules, au-delà plus gourmand.
- **Défaut** (`algorithm = "auto"`, depuis le 22 décembre 2026 ; avant : SIMPLEC) : couplé
  en 2D ; SIMPLEC en 3D, sur carte graphique, avec flottabilité ou transition, au-delà de
  100 000 mailles, ou si `relax_p` est imposé. Le journal et `summary.json` disent lequel a
  servi et pourquoi. **Si le couplé diverge, le calcul repart de l'état initial avec
  SIMPLEC** (demandé explicitement, il signale la divergence sans la contourner).

Comparaison qui fonde ce choix (22 décembre 2026, 17 cas, réglages des exemples, calculs
faits l'un après l'autre sur une machine partagée : rapports de durée indicatifs) :

| Cas | Cellules | SIMPLEC (it.) | Couplé (it.) | Durée SIMPLEC / couplé |
|---|---:|---:|---:|---:|
| Cavité Re = 100 | 4 096 | 416 | 15 | 16 |
| Cylindre Re = 20 en O / triangles / hybride | 6 144 / 20 507 / 21 393 | 246 / 1 362 / 1 566 | 27 / 35 / 31 | 4.8 / 10 / 14 |
| Profil et volet Re = 100 (`mesh_naca_multi`) | 17 880 | 2 142 | 39 | 22 |
| Sphère, tuyau chauffé, éolienne, filtre poreux | 2 880 à 7 200 | 139 à 225 | 18 à 28 | 3.2 à 6.2 |
| Mélange (scalaires), sang (Carreau) | 5 120, 2 400 | 201, 125 | 84, 33 | 2.4, 2.7 |
| NACA 0012 SA (maillage d'avant C36 ; depuis : 677 et 75), plaque SA | 8 192, 7 168 | 664, 446 | 65, 79 | 4.8, 3.2 |
| Tuyau turbulent SST | 128 | 3 062 | 184 | 14 |
| Plaque SST, lois de paroi | 2 688 | 231 | 171 | **0.7** |
| Convection naturelle Ra = 10⁵ (SIMPLEC choisi) | 2 304 | 99 | 79 | **0.9** |
| Cylindre hybride SST, Re = 10⁵ | 21 393 | non convergé | **diverge à la 3e** → SIMPLEC | — |

Efforts des deux algorithmes, une fois convergés : écart de 3e-5 au plus. Avec les lois de
paroi le couplé reste choisi : 3 s de plus sur la plaque, mais 147 et 367 itérations sur un
canal périodique (Re_τ = 2 000, SA et SST) où SIMPLEC n'a pas convergé en 3 000. Le démarrage
multigrille (`fmg_levels = 2`) reste utile : NACA 0012 SA 73 → 47 itérations (16.7 → 8.4 s),
plaque SA 79 → 50 (10.7 → 8.5 s), cylindre Re = 20 sans gain.

**Canal ou tuyau périodique poussé par une force de volume, avec Spalart-Allmaras** : le couplé
seul tourne en rond dès Re_τ = 1 000 parois résolues (résidu 6e-3 après 1 500 itérations), et
SIMPLEC n'y a pas convergé en 800. `"auto"` ajoute alors un pas de pseudo-temps d'une
demi-hauteur divisée par u_τ (`pseudo_dt`, affiché dans le journal), sauf si `relax_U`,
`pseudo_dt` ou `pseudo_cfl` est imposé : 165 à 337 itérations de Re_τ = 180 à 5 000 ; pas
convergé en 600 à Re_τ = 20 000. Les autres modèles convergent sans (150 à 760 itérations).

### 5.6 Écoulements compressibles (`[physics] compressible = true`)

Solveur séparé, en densité (variables conservatives ρ, ρu, ρv, ρE ; grandeurs SI) : mêmes
maillages, mêmes fichiers de cas et mêmes sorties que l'incompressible. Exemples :
`compressible_tube_sod` (instationnaire), `compressible_rampe_mach2`,
`compressible_plaque_laminaire`, `compressible_naca0012_transsonique`. Méthodes, validation
complète et limites : **`docs/compressible.md`**.

Trois réglages ont été corrigés après mesure (NACA 0012, M = 0.8, 12 288 cellules) :

- **Limiteur gelé trop tôt = solution fausse** : `limiter_freeze = 200` gelait le limiteur
  avant que le choc soit en place ; les résidus tombaient à 1e-10, mais vers C_l = 0.3238
  au lieu de 0.3353 (−3.4 % ; mesures faites avant C36).
  L'exemple ne gèle plus le limiteur.
- **Pilotage du CFL implicite** : le plafond de CFL était divisé par 2 dès que les résidus
  stagnaient, ce qui arrive normalement au démarrage (choc qui se déplace) ; CFL bloqué à
  6.25, pas de convergence en 3 000 itérations. Il n'est plus réduit que si la solution
  oscille (cycle limite) : C_l stable dès l'itération 250, résidus < 1e-6 à 510.
- **Seuil du limiteur** (`venkat_k = 0.05`, défaut du solveur, comme SU2) : l'exemple
  utilise 0.3, qui converge en 375 itérations au lieu de 492 ; en contrepartie, une maille en
  dépassement juste avant le choc. Effet sur C_l : 0.15 % au plus.

**L'« écart de 4.5 % » au C_l publié venait du maillage en O** (C36, corrigé le 23 décembre
2026) : C_l passait de 0.3333 à 0.3527 et C_d de 0.02178 à 0.02273 (384 × 128, champ lointain C59 compris) ;
**0.3522 et 0.02266 depuis C62**, contre 0.3529 et 0.02275 pour la référence de l'atelier High-Order CFD (lue dans un extrait de
recherche). Les explications données ici auparavant (profil de la référence à bord de fuite
ouvert, seuil du limiteur) étaient **fausses** : `docs/compressible.md` § 3.5.
`[[bodies]] trailing_edge = "closed" | "open" | "sharp"` choisit la définition du bord de
fuite du NACA (effet sur C_l en transsonique : 1.3 %).

**Faibles Mach, sillages et corps épais (C62, 26 décembre 2026).** Jusque-là, les efforts étaient faux
à faible Mach sans aucun message (profil à Re = 1 000 et M = 0.05 : C_l +26 % ; +2 % maintenant), un champ
lointain à 20 diamètres freinait le sillage (C_d d'un cylindre +3.6 %, 0.8 % maintenant) et un corps épais à M ≥ 2
s'arrêtait dès les premières itérations (`docs/compressible.md` § 3.7 à 3.9). Pour M < 0.3, le solveur
incompressible reste plus précis et 5 à 35 fois plus rapide en itérations.

---

## 6. Vérification et validation (résultats obtenus avec ce code)

**Schémas plus précis C55 (23 décembre 2026, § 5.4).** Les valeurs incompressibles de cette
section ont été remesurées avec les nouveaux défauts (`convection_U = "kappa"`,
`rhie_chow = "auto"`, `wall_order = 2`) par `tools/validation/tableaux_readme.py` et les scripts
cités ; quand l'ancienne valeur est utile à la comparaison, elle suit entre parenthèses.

### 2D, écoulements

| Cas | Grandeur | microrans | Référence |
|-----|----------|-----------|-----------|
| Poiseuille périodique | ordre en espace | 2.0 | 2 (exact) |
| Womersley | ordre en temps, 7 schémas | voir § 5.1 | exact |
| Tourbillon de Taylor-Green advecté 32², Courant 1 | erreur max U, RK3 / Crank-Nicolson / BDF2 | 3.2e-3 / 4.5e-3 / 1.36e-2 (avant C55, RK3 / BDF2 : 1.13e-2 / 1.60e-2) | solution exacte |
| Cavité entraînée Re = 100, 64² | profils u, v | écart max 0.004 / 0.009 (l'écart au minimum de u croît en raffinant, voir « Incertitude de maillage ») | Ghia et al. (1982) |
| Cylindre Re = 20, O-grid, champ lointain à R = 40 diamètres | C_d | 2.011 (96×64) ; 2.009 (192×128) ; ≈ 2.00 pour R → ∞ (voir « Incertitude de maillage ») | 2.000 (Fornberg 1980), 2.003 (Takami & Keller 1969) : valeurs citées par un article récent (arXiv 2205.15886), originaux non relus ; 2.045 (Dennis & Chang 1970) |
| Cylindre Re = 100 | St, C_d, C_l | tableau § 5.1 | St 0.164–0.167 ; C_d 1.32–1.35 ; C_l ≈ 0.32–0.34 |
| Solutions manufacturées, 7 physiques × 4 familles de maillages | ordre en espace | tableau à la fin de cette section | 2 (exact) |
| Canal turbulent Re_τ = 395, SA | U_b | 17.6419 | 17.6398 (solveur 1D) |
| Plaque plane Re_L = 5e6, SA / SST, y⁺ ≈ 0.5 (7 168 cellules) | C_f(x = 0.97) | 0.00273 / 0.00270 (SST avant C66 : 0.00260) | 0.00273 (Schultz-Grunow), 0.00287 (White) |
| idem, **lois de paroi**, y⁺ ≈ 90 (2 688 cellules), SA / SST / k-ω | C_f(x = 0.97) | 0.00278 / 0.00269 / 0.00287 | idem |
| Canal Re_τ = 2000, **lois de paroi**, 1re cellule à y⁺ ≈ 50 (24 cellules), SA / SST / k-ω | U_b / U_b résolu (2D, 192 mailles, y⁺ = 0.1) | −2.3 % / +3.9 % / 0.0 % | même modèle résolu ; y⁺ ≈ 25 : −1.0 / +6.1 / +0.8 % |
| Canal chauffé Re_τ = 2000, SST, **lois de paroi**, y⁺ = 30 à 80 : Pr = 0.71 ; 7 ; 100 | Nusselt / Gnielinski | +1 à +8 % ; −2 à +3 % ; −6 à −3 % | corrélation ; même modèle résolu : +13 % ; +9 % ; −11 % (avant C67, Pr_t = 0.85 partout : +20 ; +15 ; −6 %). En canal plan, les DNS sont elles-mêmes 7 à 13 % au-dessus de cette corrélation (Pr = 1) |
| Tuyau chauffé, SST / k-ω / SA, Re_b = 44 000, Pr = 0.025 ; 1 ; 4 (96 mailles, y⁺ = 0.1) | Nusselt / DNS | +14 ; +1.6 ; +5.6 % / +11 ; −1.0 ; +1.8 % / +15 ; +0.5 ; −5.8 % ; avec `Pr_t = "kays"`, Pr = 0.025 : +5 / +2 / +6 % | DNS (Pirozzoli et Modesti, arXiv 2403.17689) ; avant C67, Pr = 1 : +8.3 / +5.4 / +6.4 % ; autres cas : `docs/chaleur_turbulente.md` |
| NACA 0012, α = 4°, Re = 1e6, SA, champ lointain à R = 30 cordes (8 192 cellules) | C_l ; C_d | 0.4293 ; 0.01145 (à 64 et 256 mailles sur le profil : 0.4298 et 0.4305 ; 0.01145 et 0.01145) | 2πα = 0.439 (démonstration, voir limites) ; effet du domaine : § 8, point 6b |
| idem, maillage en C (49 152 cellules) contre O-grid (32 768), 256 mailles sur le profil | C_d (dont pression) ; C_l | C : 0.01144 (0.00269) ; 0.4309 — O : 0.01145 (0.00270) ; 0.4305 (résidus à 1e-9) | les deux familles s'accordent à 0.1 % (§ 8, point 6) ; pas de référence embarquée |
| NACA 0012, polaire −4° à 14°, Re = 1e6, SA (8 192 cellules ; à 14° : C_l 1.353, C_d 0.0255 ; à 192 mailles sur le profil : 1.366 et 0.0250 en O, 1.370 et 0.0247 en C) | pente dC_l/dα (moindres carrés, −4° à 4°) ; C_m quart de corde (cabré positif) ; symétrie | 0.1074 /° ; \|C_m\| < 0.012 jusqu'à 10°, 0.020 à 14° ; C_l(−α) = −C_l(α) à 5 chiffres ; C_l(0) = 5e-9 | 2π = 0.1097 /° (profil mince) ; 0 (profil symétrique) ; exacte |
| Cylindre Re = 20, écoulement incliné de 30° | C_d (axes écoulement) | écart 0.01 % avec 0° | invariance exacte |
| Canal, débit imposé (plan / axisymétrique 360°) | débit en sortie | exact à 1e-9 | conservation |
| Canal entraîné par une pression totale Δp (L = 5h, Re ≈ 0.7 ; et cas du test, Re ≈ 7) | p + ½U² en entrée ; débit | = p0 à 1e-12 ; −0.84 % et −1.32 %, les mêmes en doublant le maillage | Poiseuille Δp h³/(12 ν L), sans la pression dynamique ni la perte d'entrée |

### 2D, compressible (détails et figures : `docs/compressible.md`)

| Cas | Grandeur | microrans | Référence |
|-----|----------|-----------|-----------|
| Tube à choc de Sod, 400 mailles | positions choc / contact / milieu de détente | 0.8507 / 0.6861 / 0.3751 | 0.8504 / 0.6855 / 0.3747 (solution exacte) |
| Rampe M = 2, θ = 10°, 21 600 cellules | angle de choc β ; p2/p1 | 39.30° ; 1.707 | 39.31° ; 1.7066 (choc oblique) |
| Plaque plane laminaire M = 0.2, Re = 1e5 | C_f moyen sur 0.1 < x < 0.95 ; C_d | écart 0.4 % ; 0.004211 | Blasius ; 0.00420 |
| Couette avec dissipation visqueuse | u ; T ; τ_w, q_w | 1e-8 ; 0.2 % de ΔT ; 3e-8 | solution exacte |
| NACA 0012 Euler, M = 0.5, α = 1.25° | C_l ; C_d parasite (96×32 → 192×64) | 0.1753 → 0.1778 ; 0.0007 → 0.0001 | C_d = 0 (Euler subsonique) |
| NACA 0012, Re = 1 000, 4°, 96 mailles | C_l à M = 0.05, 0.1, 0.3 | 0.2242 ; 0.2238 ; 0.2217 (avant C62 : 0.2775 ; 0.2642 ; 0.2425) | 0.2196 (solveur incompressible, même maillage) |
| Cylindre Euler, M = 2, 3, 6 | pression d'arrêt / p∞ | 5.617 ; 12.133 ; 45.996 | 5.640 ; 12.061 ; 46.815 (Rayleigh, exact) |
| NACA 0012 Euler, M = 0.8, α = 1.25° (bord de fuite fermé) | C_l ; C_d (384×128) | 0.3522 ; 0.02266 (avant C36 : 0.3333 ; 0.02178) | 0.3529 ; 0.02275 (atelier High-Order CFD, valeurs lues dans un extrait, voir `docs/compressible.md` § 3.5) |

### 2D axisymétrique

| Cas | Grandeur | microrans | Référence |
|-----|----------|-----------|-----------|
| Hagen-Poiseuille (tuyau) | ordre en espace ; débit | 2.00 ; écart 1/(3N²) (avant C55 : 1/N²) | exact |
| Source radiale u_r = C/r (ν grand : termes circonférentiels dominants) | ordre u_r ; p loin des bords | 1.9 ; ≥ 2 | exact |
| Démarrage brusque en tuyau (instationnaire) | ordre en espace ; CN / BDF2 / RK3 | 2.0 ; mêmes résultats | exact (série de Bessel) |
| Sphère Re = 20 (4 096 cellules, 1 s) | C_d | 2.715 | 2.735 (corrélation de Clift et al. 1978) |
| Sphère Re = 100 (1 024 / 4 096 / 16 384 / 36 864 cellules) | C_d | 1.0877 / 1.0882 / 1.0883 / 1.0883 (avant C55 : 1.0913 / 1.0889 / 1.0884 / 1.0884) | 1.085 (Fornberg 1988) |
| Tuyau chauffé à flux uniforme, laminaire | Nu établi (N_r = 12 / 24 / 48) | 4.375 / 4.367 / 4.365 (avant C55 : 4.386 / 4.370 / 4.366) | 48/11 = 4.364 |
| Tuyau lisse turbulent, Re_τ = 550 (Re_D ≈ 19 000), y1⁺ = 0.5 | λ, SA / SST / k-ω / k-ε | +2.5 / +5.4 / +3.4 / −5.0 % ; mailles 4 fois plus fines : +2.3 / +5.2 / +3.2 / **−7.3 %** (avant C66 : SST +1.8 et k-ω −0.1 %, accord dû à une erreur de maillage ; solution exacte du modèle k-ε : −7.5 %, § 8, point 5) | loi de Prandtl (±2-3 % sur les mesures) |
| idem Re_τ = 2 000 (Re_D ≈ 83 000) | λ, SA / SST / k-ω / k-ε | +2.5 / +2.7 / −0.2 / −3.6 % ; mailles 4 fois plus fines : +2.4 / +2.6 / −0.3 / −5.5 % (solution exacte du modèle k-ε : −5.7 %) | idem |

### 2D, scalaires transportés et fluides non newtoniens

| Cas | Grandeur | microrans | Référence |
|-----|----------|-----------|-----------|
| Convection-diffusion 1D avec source (Pe = 50) | ordre en espace ; bilan flux = source | 2.2 ; 1e-15 | solution exacte |
| Scalaire avec D = ν/Pr et mêmes conditions que T | écart c − T | < 1e-8 | identité |
| Créneau advecté en cavité (D = 0), limiteur / sans | masse ; dépassement de [0, 1] | conservée à 1e-9 ; 2e-4 / 0.1 | — |
| Canal, loi puissance n = 0.5 / 1.5 (16 / 32 / 64 cellules) | erreur max | 6.6e-3 / 1.8e-3 / 4.7e-4 ; 7.7e-4 / 1.9e-4 / 8.3e-5 (avant C55, 64 cellules : 7e-4 ; 8e-4) | exact (n = 1.5 : profil non régulier sur l'axe) |
| Canal, Carreau (64 cellules) | erreur max | 8e-4 | profil intégré numériquement |
| Canal, Bingham τ_y = 0.3 (bouchon) | erreur max (64 / 128 / 256 cellules) | 0.019 / 0.010 / 0.017 % (limitée par la régularisation ; avant C55 : 0.2 % à 256) | exact (bouchon + Poiseuille) |
| Tuyau axisymétrique, loi puissance n = 0.5 | ordre | 2.0 | exact |
| Sang (Carreau) en artère de 4 mm (exemple) | u_axe / U_b | 1.895 (écart profil 0.5 % U_b) | 1.898 (profil établi intégré) |
| Mélange de deux courants, âge du fluide (exemple) | âge moyen en sortie | 9.99 | volume / débit = 10 |
| Canal entièrement poreux (Brinkman, d = 25) | erreur max (16 / 32 / 64 cellules) | 5.9e-3 / 2.3e-3 / 7.7e-4 (avant C55, 64 cellules : 2.8e-3) | exact |
| Bouchon poreux anisotrope (d = 100/400, f = 2/8) tourné de 30° | ∂p/∂x, ∂p/∂y au cœur ; vitesse | exacts à 1e-5 ; u = U, v < 1e-6 | −K·U (exact) |
| Filtre dans une conduite (exemple, Re = 100) | puissance dissipée | 15.31 ; 15.56 sur un maillage deux fois plus fin | 15 (estimation 1D, profil plat ; le profil réel dissipe plus) |
| Taylor-Couette (R2/R1 = 2) | erreur u_θ (32 cellules) ; couple intérieur / extérieur | 9.5e-5 (avant C55 : 3.1e-4) ; écarts 7.9e-5 / 1.9e-4 (ordre 2) | exact |
| Taylor-Couette, plan (x, y), cylindre intérieur tournant : newtonien ; loi puissance n = 0.5 et 1.5 | couple du cylindre (1 024 / 4 096 cellules) | +2.7 / +1.5 % ; +2.4 / +1.4 % ; +2.8 / +1.5 % | exact (avant C45 : −36 %) |
| idem, rotation propre (`swirl`), loi puissance n = 0.5 et 1.5 | couple (32 cellules) | −0.3 % ; +0.004 % | exact |
| Repère tournant : couche d'Ekman (24 / 48 / 96 mailles sur 6 δ) ; Taylor-Couette (128 × 32) | vitesse ; vitesse et pression | 0.32 / 0.10 / 0.029 % ; 0.11 et 0.46 % (repère fixe : 0.11 et 0.46 %) ; autres : `docs/repere_tournant.md` | exact |
| Conduite ronde tournante, laminaire (K_l = 1e3 et 1e5, 1 280 mailles) | débit à gradient de pression donné | −0.03 % ; +0.25 % | code spectral indépendant |
| Canal tournant turbulent, SST corrigé, Re_b = 20 000, 2Ωh/U = 0.15 et 0.45 (128 mailles) | u_τ / u_τ sans rotation : paroi stable ; paroi instable | 0.769 et 0.574 ; 1.029 et 0.921 | DNS (Brethouwer, arXiv 1710.10931) : 0.825 et 0.594 ; 1.107 et 0.964 |
| Conduit carré chauffé tournant, SST, Re = 25 000, Ωd/V = 0.24, Δρ/ρ = 0.13, à 4.7 / 8.5 / 12.4 d de l'entrée | Nu / Nu établi immobile, avec / sans correction de rotation | paroi bien refroidie 2.10, 2.33, 2.48 / 1.83, 1.96, 2.09 ; paroi opposée 0.33, 0.34, 0.42 / 0.82, 0.80, 0.95 (avec correction : résidu de pression à 7e-4, Nu stables ; avant C67 : 2.25, 2.51, 2.67 / 1.96, 2.11, 2.26 ; 0.32, 0.36, 0.44 / 0.87, 0.84, 0.99) | mesures NASA CR-4396 : 1.92, 2.10, 2.38 ; 0.74, 0.43, 0.77 |
| Conduite ronde tournante, turbulente, SST, Re = 20 000, 2Ωd/U = 0.1 / 0.25 / 0.5 | λ / λ sans rotation | 1.143 / 1.263 / 1.374 | loi d'Ito et Nanbu (de mémoire) : 1.117 / 1.235 / 1.346 |
| Conduite radiale tournante chauffée, laminaire, paroi chaude / froide (1 280 mailles) | débit ; température de mélange | +0.16 / +0.26 % ; 0.00 / −0.16 % | code spectral indépendant |
| Convection centrifuge dans un anneau (384 × 64) | Ra critique | +0.47 % | stabilité linéaire (spectral) : 1 777 |
| Canal radial adiabatique tournant | échauffement par compression | 5e-5 sur 3 | exact |
| Tuyau tournant (rotation solide) | u_θ ; p(R) − p(0) | Ω r (2e-5, itératif) ; Ω²R²/2 à 1 % | exact |
| Éolienne en disque actuateur, C_T = 0.5 | vitesse au disque et puissance : 120×60 / 240×120 (Re = 100) ; 240×120 (Re = 500) | +0.08 % / +0.94 % (avant C55 : −0.76 / +0.81 %) ; +0.30 % (avant C55 : +0.09 %) | théorie de Froude (a = 0.146, C_P = 0.427) |
| Disque avec couple Q | flux de moment cinétique en sortie | Q à 2 % | conservation |

### 2D, transition laminaire-turbulent (SST + γ, plaques ERCOFTAC)

13 760 cellules (y⁺ ≤ 0.7 pour x > 1 cm), `convection_turb = "linearUpwindLimited"`, entrée
0.04 m en amont du bord d'attaque. Exemple `plaque_plane_transition_t3a` (~40 s).

| Cas | Grandeur | microrans | Référence |
|-----|----------|-----------|-----------|
| T3A, U = 5.4 m/s, Tu = 3.35 % au bord d'attaque (décroissance ajustée sur les mesures) | Re_x du minimum de C_f / mi-transition / C_f max | 1.37e5 / 1.89e5 / 2.8e5 | ≈ 1.42e5 / 2.28e5 / 2.9-3.2e5 (Savill 1993) |
| idem | C_f max ; C_f(x = 1.495 m) | 0.00468 ; 0.00417 | 0.00486 ; 0.00408 |
| idem | C_f / Blasius avant transition | 1.14 à 1.25 | mesures 1.00 à 1.19 |
| idem, maillage fin (27 720 cellules) | minimum / mi-transition / C_f max | 1.42e5 / 1.94e5 / 0.00467 | écart de maillage : 3 % |
| T3A-, U = 19.8 m/s, Tu = 0.85 % | minimum de C_f ; 90 % de la transition | 1.28e6 ; 1.38e6 ; **maillage fin : 1.42e6 ; 1.51e6** | ≈ 1.45e6 ; > 2.0e6 (lecture graphique ±5 %) |
| T3B, U = 9.4 m/s, Tu = 6.1 % | minimum / maximum de C_f ; C_f min | 7.0e4 / 1.4e5 ; 0.0048 | ≈ 6e4 / 1.25e5 ; ≈ 0.0034 (lecture graphique) |
| Canal 1D Re_τ = 395 (entièrement turbulent) | U_b⁺ | 17.06 (SST seul 17.25) | 17.20 (Dean) |

Avant C66 : T3A, minimum à 1.43e5 et maximum de 0.00449 (fin : 1.49e5 et 0.00452) ; T3A-, 1.36e6 (fin : 1.42e6). Les deux schémas
tendent vers les mêmes valeurs ; le nouveau demande un bord d'attaque plus fin, l'ancien une première maille plus fine.

### 2D, thermique (convection naturelle, de Vahl Davis 1983, Pr = 0.71)

| Ra | Maillage | Nu moyen | écart | u_max | écart | v_max | écart |
|---:|---|---:|---:|---:|---:|---:|---:|
| 10³ | 48² resserré | 1.1171 | −0.08 % | 3.639 | −0.28 % | 3.683 | −0.37 % |
| 10⁴ | 48² resserré | 2.2416 | −0.06 % | 16.138 | −0.25 % | 19.583 | −0.17 % |
| 10⁵ | 48² resserré | 4.5127 | −0.14 % | 34.644 | −0.25 % | 68.185 | −0.59 % |
| 10⁶ | 96² resserré | 8.8155 | +0.18 % | 64.703 | +0.11 % | 219.65 | +0.13 % |

Maillages resserrés aux parois comme l'exemple `convection_naturelle_ra1e5` (mailles 3 fois
plus fines à la paroi qu'au centre), résidus à 1e-9 ; u_max (v_max) : aux centres des
mailles, moyenne des deux files encadrant le plan médian. Reproductible :
`python tools/validation/vahl_davis.py <dossier>` (23 décembre 2026 ; avant C55, Nu : 1.1176 /
2.2453 / 4.5361 / 8.8546, soit −0.04 / +0.10 / +0.38 / +0.62 %).

Plus : conduction pure (profil linéaire exact à 1e-8), flux imposé (T paroi = qL/α exact),
équilibre hydrostatique d'une stratification stable.

### 3D, incompressible (tests : `tests/test_solver3d.py`, `test_fvm3d.py`, `test_case3d.py`)

| Cas | Grandeur | microrans | Référence |
|-----|----------|-----------|-----------|
| Laplacien, hexaèdres resserrés (MMS) | ordre en espace | 1.86 / 1.97 | 2 |
| Conduite carrée laminaire 8², 16², 32² | erreur L2 sur u | 1.05e-2 / 3.2e-3 / 8.8e-4 (avant C55 : 2.0e-2 / 5.0e-3 / 1.26e-3) | série exacte (White, éq. 3-48) |
| idem | débit | −0.14 / −0.17 / −0.06 % (avant C55 : +5.9 / +1.5 / +0.38 %) | idem |
| Écoulement ABC, cube périodique, PIMPLE BDF2, Δt = 0.05, t = 1 | erreur U (p) | 2.8e-2 (1.7e-2) / 3.1e-3 (5.8e-3) / 1.9e-4 (1.8e-3) sur 8³ / 16³ / 32³ (avant C55 : 6.2e-2 / 7.1e-3 / 5.8e-4) | solution exacte u₀ e^{−νt} |
| idem, BDF2 / RK3 / Crank-Nicolson, 16³ | erreur U | 3.10e-3 / 3.14e-3 / 3.12e-3 | idem |
| Cavité, cylindre extrudés sur une couche entre plans de symétrie | champs ; C_d | identiques au 2D (1e-12 ; 1e-10) | même cas en 2D |
| Canal Re_τ = 395 extrudé, périodique en x et z, SA / SST / k-ω / k-ε / SST-γ | U_b | écart au 2D ≤ 3e-7 ; SA 17.6419, τ_w = 1.000 | 2D ; 1D 17.6398 |
| Conduite carrée turbulente, SST, Re_τ = 180 (2 048 cellules) | λ ; écoulement secondaire | 0.0447 ; nul (1e-13) | Blasius 0.0414 (ordre de grandeur) ; non nul en réalité (limite des modèles, § 8) |
| Poiseuille plan Re = 100, 1 189 / 7 810 / 34 017 tétraèdres | erreur L2 sur U ; dp/dx (deux plus fins) | 1.4e-2 / 4.0e-3 / 1.4e-3 ; −0.2 / −0.2 % (Green-Gauss simple, 34 017 : 1.3e-2 ; +17 %) | exact |
| Tube, 1 599 / 2 806 / 6 965 tétraèdres | dp/dx | −2.2 / +0.7 / −1.0 % (section du maillage 1.8 % trop petite au plus grossier : erreurs en partie compensées) | Hagen-Poiseuille |
| Sphère Re = 100, 12 380 / 20 825 / 39 448 tétraèdres | C_d | 1.093 / 1.085 / 1.086 (axisymétrique : 1.088 ; Green-Gauss simple, 20 825 : 1.169) | 1.085 (Fornberg 1988) |
| Sortie VTK (hexaèdres, prismes) | volumes recalculés par la bibliothèque VTK 9.7 | égaux à 2e-14 (binaire ; 2e-8 en texte) | volumes du solveur |

### Solutions manufacturées (2D, `tools/audit/c21_solutions_manufacturees.py`)

Une solution choisie (vitesse, pression, u_θ, scalaire, toutes variables dans les deux
directions), la source qui la rend exacte calculée par dérivation formelle, et la vitesse imposée
aux frontières. Contrairement à Poiseuille ou à Taylor-Couette, aucun terme n'est nul : un terme
faux ou oublié empêche l'erreur de diminuer. Ordre mesuré entre 32² et 64² mailles (vitesse /
pression / u_θ), solveur couplé, le 23 décembre 2026 :

| Physique | Rectangles | Courbé | Déplacé au hasard | Triangles |
|---|---|---|---|---|
| plan | 2.0 / 2.0 | 2.0 / 1.9 | 2.0 / 2.0 | 1.9 / 1.3 |
| plan, loi puissance n = 0.5 | 1.8 / 1.9 | 2.0 / 1.9 | 1.9 / 1.9 | 1.9 / 1.4 |
| plan, zone poreuse (Darcy-Forchheimer) | 2.4 / 1.6 | 2.4 / 1.6 | 2.3 / 1.6 | 2.4 / 1.5 |
| axisymétrique | 2.0 / 2.0 | 2.0 / 1.9 | 2.0 / 1.9 | 1.9 / 1.3 |
| axisymétrique, loi puissance n = 0.5 | 1.9 / 1.9 | 2.0 / 1.9 | 1.9 / 1.9 | 1.9 / 1.4 |
| axisymétrique avec rotation propre | 2.4 / 1.6 / 1.8 | 2.3 / 1.6 / 1.8 | 2.5 / 1.8 / 1.8 | 2.1 / 1.7 / 1.8 |
| idem, loi puissance n = 1.5 | 2.4 / 1.6 / 1.8 | 2.3 / 1.6 / 1.9 | 2.4 / 1.8 / 1.8 | 2.0 / 1.6 / 1.7 |

« Courbé » : quadrilatères réguliers sur un maillage déformé en douceur, lignes obliques aux
frontières (ordre 1 avant C50, voir `docs/audit_utilisateur.md`) ; « déplacé au hasard » : sommets
bougés de ±20 % de la maille ; triangles : les mêmes, coupés en deux. Scalaire passif : ordre 1.9 à 2.3 dans tous les cas. La
pression reste entre l'ordre 1.3 et 1.6 sur triangles et avec une force volumique (poreux,
rotation). Non couverts par cette campagne : instationnaire et compressible (3D et turbulence :
ci-dessous).

**Modèles de turbulence et 3D** (`tools/audit/c24_manufacturees_turbulence_3d.py`, 23 décembre
2026). Les sources sont calculées à partir des équations publiées (SA sans f_t2, k-ω 2006, SST 2003,
Launder-Sharma), recodées à part du solveur : un terme faux du solveur laisserait une erreur
constante. Ordre entre 32² et 64² mailles, `convection_turb = "linearUpwind"` (vitesse / variables
du modèle dans l'ordre du nom) :

| Modèle | Rectangles | Courbé | Déplacé au hasard | Triangles |
|---|---|---|---|---|
| SA (ν̃) | 2.0 / 1.9 | 2.0 / 1.9 | 2.0 / 1.9 | 2.0 / 0.9 |
| k-ω (k, ω) | 1.9 / 2.0 / 2.3 | 2.0 / 1.9 / 2.2 | 2.0 / 1.9 / 2.3 | 2.1 / 1.0 / 1.0 |
| SST (k, ω) | 1.9 / 1.9 / 2.3 | 2.0 / 1.9 / 2.2 | 1.9 / 1.9 / 2.3 | 2.1 / 0.9 / 1.0 |
| k-ε (k, ε ; C69) | 1.9 / 1.9 / 2.1 | 2.0 / 1.8 / 2.0 | 2.0 / 1.7 / 2.1 | 2.2 / 0.7 / 1.2 |
| k-ε, avec une paroi (C69) | 2.4 / 2.1 / 1.8 | 2.4 / 2.2 / 1.9 | 2.4 / 2.2 / 1.9 | 2.5 / 2.0 / 2.6 |

- SA avec une paroi (rectangles) : vitesse 2.4, ν̃ 2.1.
- Sur **triangles**, les variables turbulentes ne sont que d'ordre 1 : le taux de déformation, donc la
  production, y est calculé par un gradient d'ordre 1. À 64², l'erreur relative sur k est de 1.5 à
  2.0e-4 (9e-5 sur rectangles).
- **Gradient de vitesse seul** (`tools/audit/c26_gradient_triangles.py`, champ exact, 16² à 128²) : ordre 2 à l'intérieur
  et 1 dans les mailles de bord sur rectangles et maillage courbé ; ordre 1 partout sur triangles et mailles déplacées au
  hasard. Effet sur un demi-canal établi (Re_τ = 395, y₁⁺ de 1 à 0.45, trois maillages) : calculer la production avec un
  gradient d'ordre 2 partout baisse le débit de 0.2 à 4.7 %, et l'éloigne de la limite des maillages fins dans 24 cas sur 27
  (les trois autres : SA sur triangles, +1.5, +0.9, +0.4 % → −0.9, −0.5, −0.2 %). Non corrigé pour cette raison.
- **Triangles aplatis près d'une paroi, k-ω, SST et SST + γ** : même canal, triangles allongés de 20 fois à la paroi, écart du
  débit à la limite des maillages fins (128, 288, 720 triangles) : k-ω −5.7, −4.8, −3.7 % ; SST −0.5, −1.5, −1.6 % ;
  rectangles sous y⁺ = 30 et triangles au-dessus : k-ω −4.8 à −3.5 %, SST −3.2 à −2.5 %. **Entre C66 et C71 : −26 % en k-ω et
  −23 % en SST, sans amélioration en raffinant** (hybride : −7 à −8 % et −6 à −7 %). SA : +1.5, +0.9, +0.4 %. Préférer des
  rectangles à la paroi. Prismes 3D (128 triangles, 3 couches), écart au même canal en hexaèdres : −5.5 % en k-ω, −1 % en SST (avant C71 :
  −23 et −18 %). **SST + γ y reste faux : débit +42 % en 2D comme en 3D, « NON convergé »**, avant comme après C71. Tétraèdres : pas mesuré.
- Avant C56 : k-ω et SST ne convergeaient pas sur le maillage courbé à 32² et 64² (ordre 0.2 à 0.3
  entre les deux) ; ν̃ y était d'ordre 0.9.
- **3D laminaire** avec scalaire, 12³ → 24³ (vitesse / pression / scalaire) : hexaèdres
  2.4 / 1.4 / 1.9, hexaèdres déplacés au hasard 2.3 / 1.2 / 1.8, prismes 2.3 / 1.5 / 1.9.

### Incertitude de maillage (GCI, Celik et al. 2008)

Procédure de Celik et al., *J. Fluids Eng.* 130 (2008) 078001 (`microrans/gci.py`, vérifiée
sur l'exemple chiffré de l'article) : trois maillages raffinés d'un facteur 2, ordre
apparent p, valeur extrapolée (Richardson) et GCI du maillage fin (incertitude relative
due au maillage, facteur de sécurité 1.25). Résidus à 1e-10 (1e-9 en 3D, où le résidu
plafonne : la vitesse débitante y est à 2e-7 près de celle de 40 000 itérations).
Étude reproductible : `python tools/validation/gci_maillage.py <dossier>` (12 calculs ;
le plus long, la cavité 128², 99 s sur la machine virtuelle 4 cœurs, le 2026-10-09).
Remesuré le 23 décembre 2026 avec les schémas de C55 et, pour le cylindre, le champ lointain corrigé
(C59). Avant C55, grossier / moyen / fin : cavité −0.21152 / −0.21352 / −0.21387 ; conduite 3.5670 /
3.5276 / 3.5177.

| Cas | Grandeur | Maillages (cellules) | Grossier / moyen / fin | Ordre p | Extrapolé | GCI fin | Référence |
|-----|----------|----------------------|------------------------|--------:|----------:|--------:|-----------|
| Cylindre Re = 20, O-grid, R = 40 | C_d | 1 536 / 6 144 / 24 576 | 2.0233 / 2.0113 / 2.0086 | 2.14 | 2.0078 | 0.05 % | 2.000 (Fornberg 1980, domaine infini) : voir ci-dessous |
| Cavité Re = 100 | u minimal sur x = 0.5 | 32² / 64² / 128² | −0.21193 / −0.21343 / −0.21385 | 1.85 | −0.21402 | 0.09 % | −0.21090 (Ghia et al. 1982, y = 0.4531) : hors de la bande |
| Conduite carrée laminaire 3D (raffinée en y, z) | vitesse débitante | 512 / 2 048 / 8 192 | 3.5084 / 3.5122 / 3.5138 | 1.28 | 3.5149 | 0.04 % | 3.51443 (série exacte) : dans la bande |

- **Conduite** (seul cas à solution exacte) : écart à la valeur exacte de −0.17 / −0.06 / −0.02 %,
  5 à 9 fois plus petit qu'avant C55. L'ordre apparent (1.28) n'est plus 2 : l'erreur restante
  est la différence de deux termes de signes contraires, et l'extrapolation y gagne moins
  (1.2e-4 de la valeur exacte ; 7e-6 avant).
- **Cylindre** : C_d dépend aussi du rayon R du champ lointain (96 mailles autour, même maillage près
  de la paroi). R = 20 / 40 / 80 : 2.0288 / 2.0113 / 2.0054 ; sans la correction du champ lointain
  (`vortex = "none"`, avant C59) : 2.0776 / 2.0349 / 2.0170. Les deux séries extrapolées en 1/R donnent
  la même limite, 2.002 et 2.004 ; en retirant l'erreur de maillage (0.0035), C_d ≈ 1.999 pour un
  domaine infini, contre 2.000 (Fornberg 1980). À R = 40, l'erreur de domaine est de 0.4 % (1.5 %
  sans la correction). L'accord à 0.6 % avec Dennis & Chang (2.045) affiché ici avant C59 venait de
  cette erreur de domaine.
- **Cavité** : la solution converge (ordre 1.85, incertitude 2e-4 en valeur absolue) vers
  −0.21402, à 1.5 % de la valeur de Ghia. L'écart au point tabulé y = 0.4531 croît en
  raffinant : −0.21159 (32²), −0.21342 (64²), −0.21381 (128²) contre −0.21090. Ghia et al.
  n'ont qu'un maillage 129 × 129 dont l'incertitude n'est pas évaluée ici : ce tableau ne
  permet pas de dire laquelle des deux valeurs est la plus proche de la solution exacte.

### 1D (canal plan, 192 mailles, y1⁺ = 0.2)

| Modèle | U_b⁺ Re_τ = 395 | écart Dean | U_b⁺ Re_τ = 5200 | écart Dean |
|--------|-----------:|-----------:|------------:|-----------:|
| SA     | 17.63 | +2.5 % | 23.80 | −4.3 % |
| k-ε LS | 18.71 | +8.8 % | 24.59 | −1.1 % |
| k-ω 06 | 17.40 | +1.1 % | 24.19 | −2.7 % |
| SST    | 17.25 | +0.3 % | 23.75 | −4.5 % |

Remesuré le 28 décembre 2026 (C71 : ω à la paroi, comme en 2D depuis C66 ; avant : k-ω 17.52 et 24.34, SST 17.38 et
23.89). Écart à un maillage 4 fois plus fin (768 mailles, y₁⁺ = 0.05), aux deux Re_τ : 0.1 % en k-ω et SST (avant 0.3 à 0.6 %),
0.1 à 0.2 % en SA, 0.5 à 0.9 % en k-ε (remesuré le 29, avec C69). Même débit que le solveur 2D, à 0.1 % près jusqu'à y₁⁺ = 0.8 (SA : 0.2 %).

Dean (1978) est une corrélation empirique à quelques % près : ces écarts ne valident ni
n'invalident un modèle. URANS pulsé (ω⁺ = 0.01, A = 10) : ⟨τ_w⟩ = 1.0000(4) pour tous les
modèles (bilan exact) ; amplitude du frottement oscillant de 0.18 (k-ε) à 0.30 (SA) contre
0.253 pour la couche de Stokes laminaire, sans donnée DNS embarquée pour trancher.

![Comparaison RANS 1D](docs/rans_comparaison_re395.png)
![Cavité](docs/cavite_U.png)
![Cylindre Re = 100, vorticité](docs/cylindre_re100_vorticite.png)
![Polaire NACA 0012, SA, Re = 1e6](docs/polaire_naca0012_sa.png)
![Sphère Re = 100, axisymétrique (moitié calculée + image miroir)](docs/sphere_re100_axisym_U.png)

---

## 7. Performances mesurées (un cœur CPU, même machine)

| Cas | Cellules | Avant (v0.1) | Maintenant | Gain | Résultat |
|---|---:|---:|---:|---:|---|
| Cavité Re = 100 | 4 096 | 12 s | 3.5 s | 3.4× | identique |
| Cylindre Re = 20 | 4 480 | 7.5 s | 2.1 s | 3.6× | identique |
| Plaque plane SA | 7 168 | 31 s | 8.1 s | 3.8× | C_f identique (0.002733) |
| NACA 0012 SA | 8 192 | 283 s | 29 s | 9.8× | C_d, C_l identiques à 5 chiffres |
| Cylindre Re = 100, 4 000 pas BDF2 | 6 144 | 413 s | 126 s | 3.3× | St 0.1604 → 0.1602 |

Gains : solveurs linéaires (§ 5.2), assemblage CSR à structure figée, arrêt sur efforts
stabilisés (NACA : le résidu de pression plafonnait à ~1.5e-5 alors que les efforts étaient
stables depuis longtemps). Depuis le 16 octobre 2026, sans limiteur de la correction non
orthogonale, les résidus descendent ; avec le garde-fou `forces_check` (17 octobre),
l'exemple s'arrête à 636 itérations au lieu de 862 (29.8 s le 17 octobre).

**Démarrage multigrille** (`[solver] fmg_levels`, désactivé par défaut) : temps total, niveaux
grossiers compris ; résultats identiques (efforts à 5 chiffres).

| Cas | Cellules | Sans | 1 niveau | 2 niveaux |
|---|---:|---:|---:|---:|
| Cavité Re = 100 | 16 384 | 46.4 s (1 135 it.) | 23.1 s | 18.7 s (2.5×) |
| Cylindre Re = 20 | 6 144 | 3.1 s | 2.2 s (1.4×) | 2.2 s |
| Plaque plane SA | 7 168 | 7.1 s | 7.0 s | 7.6 s (aucun gain) |
| NACA 0012 SA | 8 192 | 29.9 s | 27.2 s (1.1×) | 28.3 s |

Utile pour les écoulements laminaires ou à recirculation ; quasi inutile pour les couches
limites turbulentes, dont la convergence est dominée par les équations de turbulence.

**Compressible** (implicite) : ~8-9 µs par itération et par cellule ; NACA 0012
transsonique convergé (résidus < 1e-8) en 41 s pour 12 288 cellules (451 itérations), 9 min
pour 49 152 cellules (955 itérations, trois calculs à la fois sur 4 cœurs), avec `venkat_k = 0.3`
(26 décembre 2026, C62). Détails : `docs/compressible.md` § 4.

**Balayages et polaires en parallèle** (`--jobs N`, `[sweep] jobs`, interface « Calculs en
parallèle ») : un point par processus (4 cœurs, détails `docs/multicoeur.md`).

| Balayage | 1 processus | 4 processus | Résultats |
|---|---:|---:|---|
| Cavité, 8 viscosités, 64 × 64, sans continuation | 30.1 s | 8.7 s (×3.46) | identiques au bit près |
| Polaire NACA 0012 SA, 10 incidences, avec continuation (blocs contigus) | 227 s | 88 s (×2.58) | C_l à 0.1 %, C_d à 0.45 % |

Script Python appelant `run_sweep(jobs=N)` : protéger le code par
`if __name__ == "__main__":`.

**Un fil BLAS par calcul** (`docs/multicoeur.md` § 3) : OpenBLAS occupait par défaut les
4 cœurs sans rien gagner (cavité cubique 32³ : 20.0 s pour 73 s de CPU, contre 19.2 s pour
19 s avec un fil). Deux calculs lancés en même temps : 9.1 et 9.5 s au lieu de 137 s
(plaque compressible). Une valeur de `OPENBLAS_NUM_THREADS` donnée par l'utilisateur est
respectée.

**Un seul calcul, noyaux Numba** (`[solver] numba = true`, `pip install ".[fast]"`,
désactivé par défaut, absent des exécutables) : interpolations aux faces, sommes par
cellule, gradients et assemblage fusionnés en boucles compilées. Mesuré de bout en bout
(1 fil, même machine) :

| Cas | Cellules | NumPy | Numba | Gain |
|---|---:|---:|---:|---:|
| Cavité | 16 384 | 38.4 ms/it | 33.9 ms/it | ×1.13 |
| Cavité | 147 456 | 389 ms/it | 343 ms/it | ×1.13 |
| NACA 0012 SA | 8 192 | 37.6 ms/it | 31.8 ms/it | ×1.18 |
| Plaque plane SA | 7 168 | 25.3 ms/it | 22.9 ms/it | ×1.11 |
| Cylindre Re = 100 (instationnaire) | 6 144 | 29.6 ms/it | 30.6 ms/it | ×0.97 |

**Plusieurs fils (`threads = 2, 4`) : plus lent sur la machine de développement** (cavité
16 384 cellules : ×0.76 et ×0.21) — machine virtuelle dont la synchronisation des fils est
coûteuse ; chaque itération enchaîne des centaines de petites boucles parallèles. Sur un
vrai processeur le résultat peut être meilleur : **le mesurer** avec
`microrans bench --numba --sizes 128 256 --threads 1 2 4`. Résultats identiques à NumPy à
l'arrondi près (~1e-13), et identiques quel que soit le nombre de fils.

**3D** (cavité cubique Re = 100, hexaèdres, SIMPLEC + AMG, un processus, machine de test à
4 cœurs ; pic mémoire de tout le calcul) :

| Cellules | Maillage | Distance à la paroi (avant → après E2) | Par itération, laminaire | idem, SST | Mémoire | fields.vtk (texte → binaire) |
|---:|---:|---:|---:|---:|---:|---:|
| 32 768 (32³) | 1.2 s | 2.7 s → 0.41 s | 0.15 s (4.5 µs/cellule) | — | 0.45 Go | 5.6 → 4.0 Mo |
| 262 144 (64³) | 6.1 s | 34 s → 3.7 s | 1.5 s (5.7 µs/cellule) | 2.1 s | 0.9 Go | 48 → 32 Mo |
| 1 000 000 (100³) | 31 s | 206 s → 25.5 s | 8.5 s (8.5 µs/cellule) | — | 2.9 Go | 173 → 121 Mo |

Ces durées varient de plus de 50 % d'un jour à l'autre sur la même machine virtuelle :
10⁶ cellules remesurées plus tard, exécutable Linux et Python côte à côte, dans les mêmes
conditions : 13.8 s et 13.6 s par itération, pic 3.09 et 3.18 Go, 461 s et 456 s au total
(préparation, 10 itérations, VTK) — **l'exécutable va aussi vite que Python**, c'est la
machine qui était plus lente. Un calcul stationnaire demande quelques centaines
d'itérations : ~1 à 1.5 h pour 10⁶ cellules en laminaire.

**Distance à la paroi** (exacte : distance aux faces de paroi, pas aux centres ; sert aussi
aux sorties en laminaire), accélérée au lot E2 : 8 faces de centres les plus proches (arbre
k-d, sur tous les cœurs), puis, pour les cellules dont ce résultat n'est pas prouvé exact,
arbre de boîtes englobantes des faces et borne inférieure exacte par face (écart au plan,
écart dans le plan) : seules les faces qui peuvent être plus proches sont calculées.
Résultat identique au bit près à l'ancien calcul (distances, vecteurs, et `fields.vtk` d'un
calcul de 10⁶ cellules identique octet pour octet). Colonne du tableau mesurée côte à côte,
le même jour ; calcul complet de 10⁶ cellules (maillage, distance, 10 itérations, VTK) :
375 s → 195 s (préparation et écriture 254 s → 78 s ; ce jour-là 12 s par itération).
Parois dont les faces ont des tailles très différentes (cylindre extrudé sur un fond
maillé) : 112 s → 0.46 s pour 24 576 cellules, 214 s → 2.5 s pour 64 179 cellules. En 2D,
l'ancien calcul comparait chaque cellule à tous les segments de paroi : rectangle de
490 000 cellules et 2 800 segments 91 s → 2.7 s (exemples fournis : 0.05 à 0.4 s →
0.01 à 0.05 s). Deux défauts
de coût corrigés pendant ces mesures : la distance à la paroi était calculée deux fois
(le solveur réimposait les types de frontières et vidait le cache : +30 s à 64³, aussi en
2D où elle est bon marché), et la géométrie des faces était calculée d'un bloc (pic de
5.2 Go au maillage de 10⁶ cellules, 1.6 Go maintenant).

**Écriture de `fields.vtk`** (lot E3) : VTK « legacy » binaire par défaut (gros-boutiste,
double précision : valeurs relues au bit près ; lu par ParaView, vérifié avec le lecteur de
la bibliothèque VTK 9.7 sur triangles, quadrilatères, polygones, hexaèdres, prismes). Mêmes
champs écrits côte à côte : 10⁶ cellules (U + 4 champs) 14.0 à 15.1 s → 0.31 à 0.35 s,
173 → 121 Mo ; 64³ 1.9 s → 0.07 s. Le fichier ne rétrécit que de 30 % : les nombres restent
en double précision (le texte n'en gardait que 10 chiffres). `[output] vtk_format = "ascii"`
redonne l'ancien fichier texte, identique octet pour octet.

---

## 8. Limites connues (à lire avant d'utiliser les résultats)

Résultats obtenus avec une version antérieure : [`docs/calculs_a_refaire.md`](docs/calculs_a_refaire.md)
dit lesquels sont faux, et de combien (`summary.json` contient la révision du code).

1. **Taille des problèmes** : Python vectorisé ; ~10⁵ cellules restent raisonnables en
   stationnaire (minutes), l'instationnaire long est lent (cylindre Re = 100, 6 144 cellules,
   t = 200 : 4 à 7 min en BDF2 à Δt = 0.05 selon la charge de la machine ; avec la commande RK3 +
   `adjust_dt` du § 3 (t = 150), 16 à 30 min).
   Un calcul n'utilise qu'un cœur (mesuré : cavité, 6.6 s de processeur pour 6.7 s
   écoulées ; seuls les balayages / polaires sont parallèles, ainsi que
   la recherche des faces de paroi voisines pour la distance à la paroi ; noyaux
   Numba facultatifs : ~10 % de gain mesuré, multi-fil plus lent sur la machine de test ;
   `docs/multicoeur.md`).
2. **Cartes graphiques non testées sur matériel réel** (§ 5.3) ; exécutables CPU seulement.
3. **Convergence en stationnaire** :
   - **SIMPLE / SIMPLEC** convergent lentement sur les maillages très fins et étirés (O(N²)
     itérations) ; l'option `pseudo_cfl` règle le cas des écoulements dominés par la diffusion (canal)
     mais pas en général (§ 5.4) ; l'utiliser avec `nonorth_limit = 0.5` (avec la valeur par défaut,
     1, le profil de l'exemple bouge encore après 3 000 itérations, au lieu de s'arrêter à 2 063) ;
   - le **solveur couplé** (§ 5.5, défaut en 2D) règle le laminaire, mais pas la convection
     naturelle ni la transition (température, turbulence et γ restent résolues à part) ; CPU
     seulement, mémoire ~1 Go pour 100 000 cellules, ILU au-delà de 200 000 cellules non testée ;
   - **maillage très déformé** : la correction non orthogonale n'est pas limitée par défaut
     (`nonorth_limit = 1`). Aucune divergence sur les 5 cas de
     `tools/validation/nonorth_limiteur.py` (jusqu'à 78°) ; au-delà, elle peut être nécessaire :
     aucun cas mesuré.
4. **Physique** :
   - **Compressible sans turbulence** (Euler ou laminaire, 2D plan, CPU) ; NACA 0012
     transsonique : C_l à −0.2 % et C_d à −0.4 % d'une référence publiée (même géométrie),
     mais lue seulement dans un extrait de recherche (`docs/compressible.md` § 3.5). Pas de
     LES/DES.
   - **Transition (`sst_gamma`)** : validée
     seulement sur plaques planes sans gradient de pression ; début de transition bien placé
     sur maillage fin (T3A 0 %, T3A- −2 % ; maillage de l'exemple : −3 et −12 %) mais transition **trop raide**
     (mi-transition T3A 15 à 17 % trop tôt, C_f max −4 %), C_f laminaire 14 à 25 % au-dessus de Blasius à Tu élevé (T3B :
     creux laminaire manqué) ; **très sensible** à la turbulence amont (0.3 point de Tu au bord
     d'attaque déplace la transition de 17 %) et au schéma de convection de la turbulence
     (utiliser `linearUpwindLimited`) ; y⁺ ≈ 1 obligatoire. Voir `docs/transition.md`.
   - **Lois de paroi** : la loi de Spalding impose une loi log universelle (κ = 0.41, B = 5.2) ;
     chaque modèle résolu a la sienne, d'où 0 à 6 % d'écart sur le débit par rapport au même
     modèle résolu (canal ci-dessus) ; moins précises dans la zone tampon (y⁺ ≈ 5-30) ; pas pour
     le k-ε Launder-Sharma (bas-Reynolds). Température et scalaires (loi de Kader 1981) :
     Nusselt à −2 / +8 % de Gnielinski pour y⁺ de 30 à 80 (SST, Pr 0.71
     et 7) ; en zone tampon, jusqu'à +20 % (SST) et +43 % (SA) avec Pr_t = 0.85 (pas remesuré depuis ; à y⁺ = 10, le
     Prandtl turbulent variable retire 5 points à Pr = 0.71, rien à Pr = 100). La loi de paroi elle-même ne dépend pas de `Pr_t`.
5. **Modèles à deux équations** :
   - **k-ω / SST** : précis si y⁺ ≤ 1.5 (point 19) ; plaque plane SST à −1 % de Schultz-Grunow et −6 % de White.
     Sur un profil, ils donnent plus de traînée que SA : NACA 0012 à 4°, C_d = 0.01184 (SST) et 0.01272 (k-ω) contre 0.01145 ; pas
     de mesure pour trancher. k-ω à 96, 128 et 192 mailles : 0.0128, 0.0127 et 0.0126.
   - **k-ε (Launder-Sharma) : le code suit le modèle (C69), mais le modèle est faible.** Ses équations, résolues à part
     (`tools/validation/ke_reference.py`), donnent en tuyau λ à −7.5 % de la loi de Prandtl à Re_τ = 550 et −5.7 % à 2 000, et en
     canal un débit à +9.4 % de Dean à Re_τ = 395. Écart du débit calculé à cette solution, tuyau à 550 : −1.5, −0.45, −0.12 et
     −0.03 % avec 48, 96, 192 et 384 mailles dans le rayon (y⁺ de la première maille : 0.25, 0.12, 0.06, 0.03) ; −4 % avec 24 mailles
     et y⁺ = 1 : ce modèle demande un maillage plus fin que SST (point 19). **Un maillage grossier paraît plus juste (λ à −5.0 %
     à 48 mailles) : l'erreur de maillage cache alors une partie de celle du modèle.** Sur maillage non étiré ou peu étiré ; si
     chaque couche est plus de 1.4 fois plus épaisse que la précédente, l'erreur dépend aussi de la position des mailles.
   - **k-ε : à ne pas utiliser pour un profil. Le modèle y a autant de solutions que de départs.** Sa turbulence peut s'éteindre
     dans la couche limite, et la longueur éteinte dépend du champ de départ, pas de l'écoulement : propriété connue du modèle
     (Rumsey, Pettersson Reif et Gatski, 2006, *Arbitrary Steady-State Solutions with the K-epsilon Model*, résumé lu).
     Mesuré sur le NACA 0012 à 4°, tous calculs convergés (résidus 1e-6, efforts stables à 1e-4) :

     | Turbulence éteinte au départ | C_d, 96 mailles | C_d, 128 mailles |
     |---|---|---|
     | départ habituel (SST) | 0.01181 | 0.01185 |
     | jusqu'à x = 0.2 corde | 0.01041 | 0.01039 |
     | jusqu'à x = 0.4 corde | 0.00844 | 0.00858 |

     Le départ habituel donne toujours la même solution (96 mailles, 30 à 1 500 itérations de SST : mêmes chiffres), avec 1.6 à 2.5 %
     d'écart entre le couplé et SIMPLEC (0.01162 et 0.01156). C_d à 48, 64, 96 et 128 mailles : 0.0123, 0.0122, 0.0118 et 0.0119
     (avant C69 : 0.0140, 0.0132, 0.0126 et 0.0124).
     Deux fois plus de mailles en hauteur (128 mailles autour) : 0.0117. À 192 mailles, C_d = 0.0116 en 2 678 itérations : la zone
     turbulente de l'intrados recule d'une maille à la fois (x = 0.19 à 0.23), et la limite de 1 500 itérations arrivait avant la fin.
     Turbulence éteinte jusqu'à x = 0.6 : pas de convergence en 1 500 itérations, à 96 comme à 128 mailles.
     Seule la turbulence éteinte partout (ν_t < ν) est signalée.
   - **k-ε en Python** : un `Solver2D(model="ke")` construit à la main part d'un champ uniforme, pas de SST. Sur maillage grossier à
     la paroi la turbulence s'éteint alors en partie ou partout : tuyau, couches de taux 1.2, λ à −46 % « convergé » à y⁺ = 3 et −94 %
     à 2.5 (Re_τ = 265), contre +19 et +14 % par un fichier de cas ou l'interface. Donner `solver.start_solver`, une fonction qui
     construit le même solveur en SST (`fv2d/case.py` le fait), ou garder y⁺ ≤ 1.
6. **Maillages** :
   - **Triangles et hybride** : cylindre, Re = 20, même domaine (40 × 20 diamètres) : C_d 2.177 en triangles
     (20 506), 2.168 en hybride (21 389), remesurés le 29 décembre 2026 ; 2.172 / 2.170 / 2.170 en quadrilatères
     multi-blocs (5 984 / 13 464 / 23 936, valeurs d'avant C55) ; C_l parasite 2e-5 et 2e-4 au lieu de 0.
     Le gradient n'y est que d'ordre 1 (vitesse d'ordre 2). DistMesh lent : 12 à 50 s pour 20 000
     cellules.
   - **Profil** : l'erreur de maillage se concentre au bord de fuite (éventail de lignes qui couvre le
     sillage). NACA 0012, α = 4°, Re = 1e6, SA, R = 30, solveur couplé, résidus à 1e-9
     (64 / 128 / 256 mailles sur le profil ; `tools/validation/naca_o_c.py`) :

     | Maillage | Cellules | C_l | C_d | dont pression |
     |---|---|---|---|---|
     | O | 2 048 / 8 192 / 32 768 | 0.4298 / 0.4293 / 0.4305 | 0.01145 / 0.01145 / 0.01145 | 0.00274 / 0.00269 / 0.00270 |
     | C | 3 072 / 12 288 / 49 152 | 0.4348 / 0.4306 / 0.4309 | 0.01127 / 0.01139 / 0.01144 | 0.00251 / 0.00261 / 0.00269 |
     | O, avant C66 | idem O | 0.4287 / 0.4291 / 0.4304 | 0.01180 / 0.01149 / 0.01145 | 0.00283 / 0.00270 / 0.00270 |
     | C, avant C66 | idem C | 0.4334 / 0.4304 / 0.4309 | 0.01161 / 0.01142 / 0.01144 | 0.00260 / 0.00262 / 0.00269 |
     | O, points en cosinus (avant C60) | idem O | 0.4277 / 0.4291 / 0.4306 | 0.01227 / 0.01154 / 0.01145 | 0.00347 / 0.00276 / 0.00270 |
     | C, points en cosinus (avant C60) | idem C | 0.4361 / 0.4329 / 0.4314 | 0.01228 / 0.01141 / 0.01144 | 0.00332 / 0.00257 / 0.00268 |
     | O, C55 sans la correction du champ lointain (C59) | idem O | 0.4210 / 0.4222 / 0.4238 | 0.01272 / 0.01199 / 0.01190 | 0.00390 / 0.00320 / 0.00314 |
     | C, C55 sans la correction du champ lointain (C59) | idem C | 0.4295 / 0.4263 / 0.4248 | 0.01276 / 0.01186 / 0.01187 | 0.00378 / 0.00301 / 0.00311 |
     | O, avant C55 | idem O | 0.4084 / 0.4220 / 0.4241 | 0.01521 / 0.01224 / 0.01194 | 0.00673 / 0.00348 / 0.00318 |
     | C, avant C55 | idem C | 0.4153 / 0.4254 / 0.4249 | 0.01587 / 0.01222 / 0.01191 | 0.00717 / 0.00337 / 0.00313 |
     | Hybride, avant C55 | 24 664 | 0.4248 | 0.01183 | 0.00308 |

     Au plus fin, O et C donnent C_l 0.4305 et 0.4309, C_d 0.01145 et 0.01144. Depuis C66, ces suites ne sont plus monotones
     (sauf C_d en C) : pas d'extrapolation à maillage infini. Par rapport au plus fin, à 128 mailles sur le profil
     (exemples), C_d est à 0.0 % en O et 0.4 % en C, C_l à 0.3 et 0.1 % ; à 64, C_d à 0.0 et 1.5 %, C_l à 0.2 et 0.9 %. Les points sont resserrés selon la courbure et vers le bord
     de fuite (C60 ; `[mesh] surface_points`). En hybride (29 décembre 2026, SA, carré de 60 cordes, tailles proposées par
     l'assistant, réglages par défaut) : NACA 2412, α = 3°, Re = 2·10⁶ : C_l 0.5431 et 0.5446, C_d 0.01021 et 0.01035
     (8 046 et 19 152 cellules), contre 0.5413 et 0.01035 en O ; NACA 0012, α = 4°, Re = 10⁶ : 0.4310 et 0.01143,
     contre 0.4305 et 0.01145 en O.
   - **Comparaison à la NASA** (NACA 0012 pointu, α = 10°, Re = 6·10⁶, SA, champ lointain à 200 cordes ;
     première maille 4·10⁻⁶ c, y⁺ ≤ 1.5 ; `tools/validation/naca_nasa.py`, 28 décembre 2026) :

     | Maillage | Mailles sur le profil (cellules) | C_l | C_d | dont pression |
     |---|---|---|---|---|
     | C | 128 (13 696) | 1.0796 | 0.01048 | 0.00432 |
     | C | 192 (30 720) | 1.0781 | 0.01136 | 0.00514 |
     | C | 256 (54 528) | 1.0775 | 0.01169 | 0.00545 |
     | C | 360 (108 000) | 1.0778 | 0.01191 | 0.00565 |
     | O | 128 (10 240) | 1.0780 | 0.01172 | 0.00553 |
     | O | 192 (23 040) | 1.0782 | 0.01193 | 0.00569 |
     | O | 256 (40 960) | 1.0777 | 0.01200 | 0.00574 |
     | NASA, CFL3D / FUN3D, 897 × 257, M = 0.15 | | 1.0909 / 1.0983 | 0.01231 / 0.01242 | |

     Les valeurs de la NASA (page « NACA 0012, SA » du site TMR) viennent d'un extrait de recherche, la page
     n'a pas pu être ouverte. Elles sont à M = 0.15 ; ramené à ce Mach par Prandtl-Glauert (+1.1 %), C_l
     vaut ici 1.090 : −0.1 % (CFL3D) et −0.8 % (FUN3D). C_d : O et C tendent vers 0.0120 à 0.0121,
     2 à 3 % sous la NASA, qui annonce elle-même 4 % d'écart entre codes. **Compter aussi les couches dans
     la direction normale** : en C à 128 mailles sur le profil, C_d est 13 % trop bas parce que ses 64 couches
     grandissent de 29 % de l'une à l'autre ; à champ lointain égal (100 cordes), passer de 64 à 128 couches
     fait gagner 11 % (0.0107 → 0.0118). Le programme avertit au-delà de 25 % ; avec la correction du champ
     lointain, 15 à 30 cordes suffisent et demandent moins de couches.
   - **Maillage en C** (`type = "cgrid"`, expérimental) : profils à bord de fuite fermé ou pointu
     seulement ; **prendre `algorithm = "coupled"`** (choisi par défaut ; avertissement avec SIMPLEC,
     qui laisse C_d à 0.8 % de sa valeur finale après 2 600 itérations).
   - **Frontières périodiques** (`[mesh] periodic`) : maillages rectangle, multi-blocs et pavé
     seulement (et faces z d'une extrusion) ; pour un maillage importé (Gmsh, SU2), en O, en triangles
     ou hybride, la clé est ignorée avec un avertissement.

   **6b. Taille du domaine autour d'un corps isolé** : au premier ordre, réglé en 2D par la correction
   du champ lointain (C59, automatique ; `[boundary.<nom>] vortex = "none"` : sans). NACA 0012, α = 4°,
   Re = 1e6, SA, maillage de l'exemple, résidus à 1e-9 (`tools/validation/naca_domaine.py`,
   29 décembre 2026) :

     | Maillage | Champ lointain | R = 15 | R = 30 (exemples) | R = 100 | R = 300 cordes |
     |---|---|---|---|---|---|
     | O | corrigé : C_l ; C_d | 0.4296 ; 0.01145 | 0.4293 ; 0.01145 | 0.4291 ; 0.01146 | 0.4291 ; 0.01146 |
     | O | non corrigé | 0.4165 ; 0.01229 | 0.4227 ; 0.01189 | 0.4271 ; 0.01159 | 0.4284 ; 0.01150 |
     | C | corrigé | 0.4304 ; 0.01142 | 0.4306 ; 0.01139 | 0.4309 ; 0.01136 | 0.4311 ; 0.01133 |
     | C | non corrigé | 0.4177 ; 0.01225 | 0.4240 ; 0.01183 | 0.4289 ; 0.01149 | 0.4305 ; 0.01138 |

   L'erreur sur C_d croît comme C_l² : à 10° (R = 30, en O), 0.01843 sans correction, 0.01598 avec
   (R = 300 : 0.01601) ; à 14° (en C), 0.02749 et 0.02468 (R = 300 : 0.02439). La correction suppose un
   corps isolé (parois fermées, `farfield` et `outlet` seuls autour), en 2D plan ou extrudé entre deux
   plans de symétrie. Elle ne s'applique pas en 3D véritable (erreur en 1/R², plus petite), ni en
   axisymétrique, ni avec flottabilité, zone poreuse ou force de volume. Compressible :
   [`docs/compressible.md`](docs/compressible.md), § 2.
7. **Cylindre Re = 100** : St 0.160–0.163 contre 0.164–0.167 publié (1 à 3 % trop bas). Mesuré (C61,
   Crank-Nicolson, 200 temps) :

   | Ce qui change | St | C_d | amplitude C_l |
   |---|---|---|---|
   | maillage, Δt = 0.025, R = 30 : 48 × 32 | 0.1505 | 1.272 | 0.279 |
   | 96 × 64 | 0.1613 | 1.315 | 0.326 |
   | 192 × 128 | 0.1628 | 1.323 | 0.333 |
   | domaine, 96 × 64 : R = 15 | 0.1620 | 1.324 | 0.330 |
   | R = 60 et 120 | 0.1611 ; 0.1610 | 1.313 ; 1.313 | 0.325 ; 0.325 |
   | Δt = 0.01, 96 × 64, R = 30 | 0.1614 | 1.310 | 0.314 |

   Restent, à l'exemple (96 × 64, Δt = 0.05, R = 30) : environ 1 % de maillage sur St, 1 % de Δt sur C_d,
   10 % de Δt sur C_l ; le domaine compte pour 0.2 %. À Re = 20, C_d varie de 0.9 % quand le
   rayon du domaine double (R = 20 → 40 ; 2 % avant C59), plus que l'incertitude de maillage (§ 6).
8. **Schémas explicites 2D** sur maillage colocalisé : erreur O(Δt·h²) de Rhie-Chow (§ 5.1) ;
   flottabilité et autres forces normales aux parois : fausses avant C63 (parois traversées par le
   fluide ; cette ligne conseillait seulement un schéma implicite), exactes depuis (écart avec le
   calcul stationnaire ≤ 5e-9).
9. Validation limitée aux cas ci-dessus ; pas de comparaison point à point avec les données
   NASA TMR (non embarquées).
10. **Polaires** : pas de décrochage prédit jusqu'à 14° pour le NACA 0012 (C_l = 1.35) ; le
   décrochage réel à Re = 1e6 n'est ni validé ni fiable en RANS stationnaire (SA surestime
   généralement C_l max). Écoulement supposé entièrement turbulent (pas de transition) :
   traînée à faible incidence surestimée par rapport à un profil réel à ce Reynolds. La
   continuation ne réduit pas systématiquement le nombre d'itérations (de −41 % à +53 %
   mesurés, voir `fv2d/sweep.py`). Erreur d'arrêt (garde-fou `forces_check`, § 5.4) : polaire de
   l'exemple à `tol = 1e-5`, C_l à 6e-5 et C_d à 0.015 % d'une polaire menée à 1e-11.
11. **Sortie** (`outlet`) : pression imposée et vitesse à gradient nul, comme OpenFOAM.
   Si l'écoulement n'est pas établi à la sortie et que le Reynolds est très faible
   (Re ~ 1-10), la pression près de la sortie est faussée (test de la source radiale :
   écart de 3 à 50 % selon la viscosité, sans convergence en maillage). Placer la sortie
   loin en aval ; pas de sortie « sans contrainte » (essai abandonné : il comptait deux fois
   la contrainte visqueuse normale).
12. **Axisymétrique** : axe = x, rayon = y ; rotation propre (`swirl`) laminaire validée
   (Taylor-Couette), avec turbulence non validée (en axisymétrique, les modèles RANS ne prennent pas
   en compte la stabilisation par la rotation : pas de correction de courbure / rotation). Terme E du k-ε Launder-Sharma : dérivées
   secondes circonférentielles négligées. La quantité de mouvement axiale n'est conservée qu'à
   l'erreur de discrétisation près : sphère Re = 100, traînée déduite des frontières ouvertes
   +9.3 / +2.4 / +0.6 % (1 024 / 4 096 / 16 384 mailles), alors que l'effort affiché, lu sur la
   sphère, varie de 0.3 % seulement. Se fier à l'effort affiché.
13. **Non newtonien** : laminaire uniquement (combinaison avec un modèle RANS refusée : non
   validée). Un fluide à seuil reste lent (Bingham, cavité 32², τ_y = K = 0.01 : 273 itérations
   en couplé, 402 en SIMPLEC ; à seuil plus fort, SIMPLEC peut ne pas converger). Fluides à seuil : régularisation bi-visqueuse (`nu_max` = viscosité du
   « bouchon », qui s'écoule très lentement au lieu d'être rigide) ; erreur du canal bloquée vers 0.01 % par cette
   régularisation. Pas de viscoélasticité (Oldroyd-B…), ni de thixotropie. Thermique
   : Pr est défini avec la viscosité de référence ν (ou ν(γ̇_ref)). Écoulement entraîné par
   une force sans entrée : `relax_U = 1` conseillé (sinon mise en vitesse très lente).
14. **Scalaires** : passifs (sans effet sur l'écoulement ; pas de réaction chimique ni de
   masse volumique variable). Le limiteur réduit les dépassements de [min, max] d'un facteur
   ~500 mais ne les supprime pas exactement en PIMPLE (correction différée : ~2e-4 sur le
   créneau test) ; `upwind` est strictement borné mais diffusif.
15. **Zones poreuses** : frontière de zone abrupte → oscillation de la vitesse reconstruite
   dans les 1-2 cellules voisines (1.9 % dans le test d = 100, ν = 0.01, 0.7 % sur un maillage deux
   fois plus fin ; avant C55 : 2.7 et 1.0 % ; Rhie-Chow au
   saut de résistance, même artefact dans OpenFOAM) ; débits conservés exactement et perte
   de charge exacte. Milieu poreux sans effet thermique (pas de conduction solide, pas de
   porosité dans le terme instationnaire : vitesse superficielle).
16. **Disques actuateurs** : charge imposée (pas de couplage avec des profils de pale,
   pas d'« actuator line ») ; la poussée ne s'adapte pas à la vitesse locale ; résultats à
   ±1 % de la théorie de Froude pour C_T = 0.5 (sensibles au maillage et à la viscosité).
17. **3D (périmètre réduit)** :
   - maillages : pavés, extrusions (hexaèdres, prismes) et import Gmsh `.msh` ; pas de
     mailleur 3D général, pas d'import OpenFOAM 3D, export VTK seulement ;
   - tétraèdres : environ 2 fois plus chers par cellule que des hexaèdres, et 22 fois plus
     longs à erreur de vitesse égale (canal plan, Re = 100) ; turbulence non validée ; ni
     périodicité, ni paroi mince interne, ni éléments d'ordre 2 ;
   - incompressible seulement ; figures dans un plan x, y ou z = constante (interface, ou
     `[output] slice_axis` / `slice_value` en ligne de commande) ; plans obliques et
     isosurfaces : ParaView ;
     le « Zoom sur les corps » ne s'applique qu'aux coupes z (grisé sinon) ;
   - non disponibles : axisymétrique (sans objet), swirl, zones poreuses, disques
     actuateurs, solveur couplé, animations, compressible, profil de débit parabolique ;
   - coût (§ 7) : ~8.5 à 14 s par itération et ~3 Go pour 10⁶ cellules en laminaire, plus
     ~1.5 min de préparation et d'écriture (maillage ~35 s, distance à la paroi exacte
     ~25 s) ; `fields.vtk` de 121 Mo pour 10⁶ cellules (binaire, écrit en ~0.3 s) ;
   - un écoulement plan calculé sur **plusieurs couches** en z n'est pas identique au 2D :
     la diffusion à travers les faces z intérieures entre dans a_P, donc dans
     l'interpolation de Rhie-Chow (cylindre Re = 20 extrudé sur 2 couches : C_d 2.14953 au
     lieu de 2.14943) ; **SIMPLEC y converge plus lentement** : 609 itérations à 2 couches, 415 à 4,
     contre 180 en 2D (avant C55 : 271, 199 et 140). `relax_U = 0.8` y ramène 266, 275 et 102, mais
     ralentit d'autres cas (cavité cubique 20³ : 213 au lieu de 119) : défaut 0.9 gardé.
     Une couche entre deux plans de symétrie
     redonne exactement le 2D. L'écart au 2D est inhérent à l'interpolation de Rhie-Chow (même
     formulation 1/a_P qu'OpenFOAM ; comparaison avec OpenFOAM non faite) ;
   - écoulement invariant en z : le résidu normalisé de U_z (composante nulle, bruit
     d'arrondi ~1e-17) plafonne vers 1e-9 : tolérance utile ≥ 1e-8 ;
   - les modèles à viscosité turbulente linéaire (tous ceux fournis) ne prédisent pas les
     écoulements secondaires de 2e espèce (coins d'une conduite carrée turbulente : nuls,
     alors qu'ils existent, de l'ordre de quelques % de U_b) ; c'est une limite de ces
     modèles (il faudrait un modèle non linéaire ou aux tensions de Reynolds), pas du
     code 3D ;
   - gradient : ordre ~1 seulement sur maillages irréguliers (triangles, tétraèdres,
     mailles gauchies ; ordre 2 sur hexaèdres réguliers ou resserrés), mais vitesse d'ordre 2
     (§ 6, solutions manufacturées). Sans la correction d'asymétrie (avant le 23 décembre 2026
     en 2D), le gradient n'y convergeait pas du tout ;
   - LU directe seulement sous 2 000 cellules en 3D (au-delà : AMG ; LU 3D de 32 768
     cellules : 7 s par résolution contre 0.04 s en AMG).
18. **Repère tournant** (`[rotation]`) : laminaire validé, thermique comprise. **Chaleur
   turbulente en rotation** : comparée à des mesures de la NASA (conduit carré, Re = 25 000), trop forte sur la paroi vers laquelle Coriolis
   pousse l'air (4 à 24 % avant C67 ; 4 à 15 % depuis, sur les deux cas refaits), **fausse sur la paroi opposée, la plus chaude** (refroidissement jusqu'à 62 % trop faible avec le réglage par défaut,
   jusqu'à 96 % trop fort sans la correction de rotation ; la mesure y est presque toujours entre les deux). Ne pas dimensionner
   une pièce sur un seul calcul. En canal plan, un calcul à une dimension exclut les rouleaux longitudinaux et donne 21 à 60 % de chaleur en moins ; le calculer dans la
   section (§ 3.6). Frottement turbulent : SST (corrigé) est à 1 à 7 % de la DNS d'un canal, SA jusqu'à 35 % ; les autres
   modèles ignorent la rotation (avertissement). Trou rond court avec son entrée
   (`trou_radial_tournant_3d`) : vérifié en laminaire, aucune mesure trouvée en turbulent ; temps et mémoire : § 5 du même document ;
   `docs/repere_tournant.md` § 3.18 et 4.
19. **Première maille : y⁺ ≤ 1.5 à son centre, jamais entre 2 et 30.** Tuyau établi, Re_τ = 265, Pr = 0.7, écart à la limite des
   maillages fins (28 décembre 2026) :

   | y⁺ | SST : débit, λ, Nusselt | k-ω | SA | SST avant C66 : débit, Nusselt |
   |---:|---|---|---|---|
   | 0.17 | −0.1, +0.1, +0.1 % | −0.1, +0.2, +0.1 % | −0.1, +0.1, 0.0 % | +1.7, −1.5 % |
   | 0.35 | −0.1, +0.3, +0.1 % | −0.1, +0.3, +0.1 % | −0.1, +0.2, +0.1 % | +2.8, −2.4 % |
   | 0.7 | −0.2, +0.5, +0.2 % | −0.3, +0.5, +0.2 % | −0.2, +0.4, +0.2 % | +4.3, −3.7 % |
   | 1.4 | −0.3, +0.6, +0.4 % | −0.2, +0.4, +0.2 % | −0.3, +0.7, +0.4 % | +6.1, −5.4 % |
   | 3 | **−3.3, +6.9, +3.1 %** | −2.6, +5.4, +2.3 % | −0.7, +1.4, +0.9 % | +3.5, −3.9 % |
   | 5 | −4.1, +8.7, +3.4 % | **−8.3, +19, +7.6 %** | −5.8, +13, +5.3 % | −5.2, +3.5 % |
   | 8 | −3.4, +7.2, +2.8 % | −8.6, +20, +8.2 % | −8.3, +19, +7.8 % | −6.0, +4.9 % |

   Avec des couches de taux 1.2, λ et Nusselt, du plus petit au plus grand écart en % (C71, 28 décembre 2026 ; limite : 86 à 146
   mailles, y⁺ = 0.1, taux 1.05 ; Re_τ = 265 et 1 500, plus 5 000 de y⁺ = 2.5 à 5, sauf k-ε ; y⁺ = 30 : 1 500 et 5 000, SST + γ
   à 1 500 seulement) :

   | y⁺ | SST | k-ω | SA | SST + γ | k-ε |
   |---:|---|---|---|---|---|
   | 1 | −0.1 à +0.4, 0 à +0.2 | 0 à +0.5, 0 à +0.2 | +0.3 à +0.6, +0.2 à +0.3 | −1.4 à −0.1, −0.6 à −0.1 | +6 à +8, +2 à +3 |
   | 2 | −1.3 à 0, −0.6 à +0.1 | −0.4 à +0.4, −0.2 à +0.3 | +0.3 à +0.8, +0.4 à +0.5 | −3.5 à −0.8, −1.6 à −0.5 | +12 à +17, +5 à +7 |
   | 2.5 | +0.8 à +3.0, +0.3 à +1.5 | +0.2 à +1.5, 0 à +0.7 | 0 à +0.8, +0.3 à +0.6 | −1.8 à −0.5, −1.0 à −0.5 | +9 à +14, +3 à +6 |
   | 3 | **+2.1 à +6.4**, +0.7 à +2.9 | **+2.8 à +5.1**, +1.0 à +2.2 | +0.3 à +1.0, +0.4 à +0.8 | +1.2 à +2.1, +0.2 à +0.5 | +13 à +19, +4 à +7 |
   | 4 | +3.0 à +7.7, +0.9 à +3.2 | +8 à +14, +3 à +5 | **+5.1 à +6.2**, +2.3 à +2.7 | −1.7 à +0.4, −1.4 à −0.3 | +40 à +53, +14 à +19 |
   | 5 | +3.4 à +8.4, +0.9 à +3.3 | +11 à +19, +4 à +7 | +9 à +12, +3 à +5 | **+10 à +26**, +4 à +11 | +45 à +65, +16 à +24 |
   | 15 | −14, −5 à −3 | −13 à −12, −5 à −3 | +14 à +17, +10 à +13 | −26 à −25, −11 | −11 à +1, −6 à +2 |
   | 30 | −57 à −54, −30 à −28 | −51 à −47, −25 à −23 | −42 à −38, −18 à −16 | −58, −31 | non mesuré |

   Le programme avertit quand l'erreur estimée sur le frottement de la paroi dépasse 3 % (seuils : SA 3.5, k-ω et SST 2.5, SST + γ 3,
   k-ε 1 ; avant C71 : 5 pour tous). Colonne k-ε remesurée le 29 décembre (C69), départ depuis SST. Entre 6 et 15 l'erreur change de signe : un bon accord à y⁺ ≈ 10 est une compensation.

   Jusqu'à C65, k-ω et SST gardaient une erreur d'ordre 1 même à y⁺ < 1 : ω varie comme 1/y² près de la paroi, et le schéma ne le
   suivait pas. C'est maintenant g = 1/√ω, linéaire en y, qui est résolu, en 2D, en 3D et, depuis C71, dans le solveur 1D (canal,
   Re_τ = 395, k-ω et SST : débit à 0.1 % de la limite à y₁⁺ = 0.2, à 0.3 % à 0.8 ; avant : +0.6 et +2.1 %).
   Corriger cette erreur ne corrige pas les modèles : SST surestimait le transfert de chaleur en canal et en conduit droits (+11 % sur
   une DNS à Re_b = 20 000), ce que l'ancienne erreur cachait en partie. Une moitié environ venait du Prandtl turbulent constant : point 20.
20. **Chaleur turbulente** (`docs/chaleur_turbulente.md`, 28 décembre 2026) : le Prandtl turbulent n'est plus 0.85 partout mais
   suit Kays-Crawford (0.85 loin des parois, jusqu'à 1.7 contre elles), sauf en k-ε. Sans rotation, en tuyau et en canal,
   le Nusselt est à +3 % des DNS en moyenne avec SST (−3 à +15 %), à 0 % avec k-ω, à +1 % avec SA (Pr de 0.3 à 1.5). Restent mauvais : SA à Pr > 1.5
   (−7 % en moyenne ; prendre SST) ; métaux liquides avec le réglage par défaut (+14 % ; prendre `Pr_t = "kays"`) ; k-ε à
   Pr > 1.5 (−11 %) ; canal tournant (point 18). **Moins bon qu'avant en conduite carrée** (DNS sans écoulement secondaire,
   Pr = 1 : SST −6 à −7 % au lieu de 0 à +1 %). Encadrer : refaire avec `Pr_t = 0.85`. `Pr_t = 0.85` redonne l'ancien résultat au bit près.

## 9. Feuille de route

Validation NASA TMR (profils, plaque plane ; site inaccessible depuis l'environnement de
développement) ; exemples NACA en maillage en C et domaine plus grand (§ 8, points 6 et 6b) ;
parallélisme multi-cœur (Numba) ou CuPy validé sur carte ; transition avec gradient de
pression et décollement laminaire (T3C, profils à bas Reynolds), rugosité, crossflow ;
échange de chaleur turbulent en rotation (à valider sur des mesures), k-ε haut-Reynolds ;
viscoélasticité ; compressible turbulent (RANS) et axisymétrique ; solveur
couplé : énergie et turbulence dans le système couplé, préconditionneur multigrille par blocs
pour les grands maillages. 3D : mailleur général (tétraèdres,
couches prismatiques).

---

## 10. Structure du code

```
microrans/
  cli.py                 ligne de commande (run2d, mesh, rans, urans, gui, schemes, verify...)
  backend.py             choix du matériel (cpu, cuda, rocm, intel), liste des matériels
  sparse_generic.py      matrices creuses en opérations de tableaux (backend intel)
  bench.py               mesure CPU contre carte graphique (microrans bench)
  linalg.py              AMG par agrégation, CG flexible, BiCGStab, choix du solveur
  tomlio.py              écriture TOML (aller-retour exact)
  safe_expr.py           formules des fichiers de cas évaluées sans exécution de code
  studies.py             études précision / coût des schémas en temps
  grid.py numerics.py flow.py solver.py cases.py   solveur 1D (canal) et ses schémas en temps
  models/                modèles de turbulence (communs 1D/2D), transition γ
  mesh2d/                géométrie CSG, blocs, O-grid, maillage en C, triangles, hybride, E/S,
                         qualité, tracés
  mesh3d/                maillage 3D (hexaèdres, prismes…), pavé, extrusion, coupes planes
  fv2d/
    fvm.py               opérateurs volumes finis, assemblage CSR
    solver.py            SIMPLE(C), PIMPLE, projection RK/AB2, thermique, CL, efforts
    coupled.py           solveur couplé pression-vitesse (LU réutilisée + GMRES)
    compressible.py      solveur compressible en densité (Roe / HLLC, MUSCL, CL, efforts)
    compressible_implicit.py   pas implicite (jacobienne d'ordre 1, GMRES + SGS)
    compressible_case.py fichiers de cas compressibles, sorties, reprise
    compressible_validation.py cas de validation (Sod, rampe, plaque, Couette, NACA)
    gasdynamics.py       solutions exactes (Riemann, chocs oblique et droit)
    case.py post.py      fichiers de cas, sorties, figures
    restart.py           sauvegarde / reprise, interpolation sur un autre maillage
    fmg.py               démarrage multigrille (maillages grossiers reconstruits)
    sampling.py          sondes, profils sur ligne, moyennes temporelles
    rheology.py          lois de viscosité non newtoniennes
    kernels.py           noyaux Numba facultatifs (opérateurs fusionnés, multi-fil)
    animation.py         animations GIF des calculs instationnaires
    sweep.py             polaires et balayages de paramètres
  assistant.py           règles de l'assistant (état du cas, maillage proposé, diagnostic), sans Qt
  gui/                   interface PySide6 (app.py, widgets.py, assistant.py)
  examples/              cas fournis (microrans examples)
packaging/               PyInstaller (microrans.spec) : exécutables GUI + CLI
tests/                   pytest (442 tests : vérification, validation, 3D, GUI hors écran, faux GPU)
.github/workflows/       tests (Python 3.10 / 3.12) ; exécutables Windows / Linux
CLAUDE.md, .claude/      consignes et mémoire de travail de l'assistant de développement
```

**Ajouter un modèle de turbulence** : dériver `TurbulenceModel` (`models/base.py`), définir
`variables`, `eddy_viscosity`, `update` (+ `initial_state`, `freestream_values`,
`wall_value` ; une variable à gradient nul aux parois se déclare dans `wall_zero_gradient`,
comme le γ de la transition). Dans `update`, pour chaque équation, passer Q et dQ/dφ à `linearize_source`,
appeler `self._solve(step, nom, Γ, source, puits)` et utiliser `self.ops.grad_sq`,
`self.ops.grad_dot`, `flow.strain`, `flow.vorticity` : le même code marche en 1D, en 2D, sur
CPU et sur GPU.

**Construire les exécutables** : `pip install ".[build]"` puis
`pyinstaller packaging/microrans.spec` → `dist/microrans/`. Pour publier une version :
onglet **Releases → Draft a new release**, tag `v0.x.y` (« Create new tag on publish »),
**Publish release** ; le workflow `executables` construit, teste et attache les trois
archives et les notes de version (`packaging/RELEASE_NOTES.md`) en ~5 minutes.

## 11. Sécurité

Aucun accès réseau ni télémétrie ; les formules des fichiers de cas passent par un analyseur
à liste blanche (un cas reçu ne peut pas exécuter de code) ; reprises lues sans `pickle`.
Détails et signalement d'une faille : `SECURITY.md`.

## 12. Licence

Code sous **licence MIT** (fichier `LICENSE`) : utilisation, modification et redistribution
libres, y compris commerciales, à condition de conserver la mention de copyright ; aucune
garantie. Les exécutables contiennent aussi Python, NumPy, SciPy, Matplotlib, PyAMG et Qt
(PySide6, LGPL v3), chacun sous sa propre licence : voir `packaging/THIRD_PARTY_NOTICES.txt`.
