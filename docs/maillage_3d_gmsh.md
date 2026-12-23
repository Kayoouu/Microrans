# Calculer sur un maillage 3D de Gmsh

microrans ne sait mailler en 3D que des pavés et des extrusions. Pour une autre forme (tube,
coude, pièce de CAO), le maillage se fait dans [Gmsh](https://gmsh.info), gratuit, puis
s'importe : `[mesh] type = "file"`.

Ce guide va de la géométrie au résultat, sur un tube circulaire dont on connaît la solution
exacte. Il a été suivi avec Gmsh 5.0.0 en ligne de commande. Les noms de menus de la fenêtre
sont ceux de Gmsh 4 : ils n'ont pas été vérifiés avec la version 5.

1. [Décrire la géométrie](#1-décrire-la-géométrie-geo)
2. [Mailler et enregistrer](#2-mailler-et-enregistrer-msh)
3. [Vérifier le maillage dans microrans](#3-vérifier-le-maillage-dans-microrans)
4. [Écrire le cas et calculer](#4-écrire-le-cas-et-calculer)
5. [Regarder et vérifier le résultat](#5-regarder-et-vérifier-le-résultat)
6. [Partir d'une pièce de CAO (STEP, en mm)](#6-partir-dune-pièce-de-cao-step-en-mm)
7. [Choisir ses cellules](#7-choisir-ses-cellules)
8. [Ce qui est lu, ce qui ne l'est pas](#8-ce-qui-est-lu-ce-qui-ne-lest-pas)
9. [Précision mesurée](#9-précision-mesurée)

Les fichiers du tube sont fournis :
```
microrans examples tube_gmsh_3d        # copie tube_gmsh_3d.toml, .msh et .geo
```

## 1. Décrire la géométrie (.geo)

Un fichier `.geo` est un texte. Voici tout `tube_gmsh_3d.geo` :
```
SetFactory("OpenCASCADE");

R = 0.5;      // rayon
L = 2;        // longueur
h = 0.17;     // taille des mailles

Cylinder(1) = {0, 0, 0,  L, 0, 0,  R};     // origine, axe, rayon

Physical Surface("paroi")  = {1};
Physical Surface("sortie") = {2};
Physical Surface("entree") = {3};
Physical Volume("fluide")  = {1};

Mesh.MeshSizeMin = h;
Mesh.MeshSizeMax = h;
Mesh.ElementOrder = 1;
```

Les quatre lignes `Physical …` (« groupes physiques ») sont le lien avec microrans :
- **un groupe de surfaces par frontière**. Son nom devient celui de la frontière, à écrire
  tel quel dans `[boundary.<nom>]`. Accents et espaces acceptés ; `/ \ : * ? " < > |` non ;
- **un groupe de volume, obligatoire dès qu'il y a un groupe de surface**. Gmsh n'enregistre
  alors que les éléments des groupes : sans `Physical Volume`, le fichier ne contient aucun
  tétraèdre (microrans le dit : « le maillage de volume manque »).

Quel numéro pour quelle surface ? Dans la fenêtre de Gmsh : Tools → Options → Geometry →
« Surface labels ». Sans la fenêtre, on désigne les surfaces par leur position, ce qui évite
aussi de refaire le compte quand la géométrie change (§ 6).

## 2. Mailler et enregistrer (.msh)

```
gmsh -3 tube_gmsh_3d.geo -format msh41 -o tube_gmsh_3d.msh
```
ou dans la fenêtre : ouvrir le `.geo`, Mesh → 3D, puis File → Export (ou « Save mesh »).

Les formats 2.2, 4.1 et 4.2 (celui que Gmsh 5 écrit sans rien préciser) se lisent, en texte
ou en binaire. Le choix ne change presque rien à la durée (§ 8).

## 3. Vérifier le maillage dans microrans

```
microrans mesh tube_gmsh_3d.toml
```
```
Maillage 'tube_gmsh_3d' : 1599 cellules (1599 tétraèdres), 457 sommets
  étendue : x de 0 à 2, y de -0.4991 à 0.4987, z de -0.5 à 0.5
  patch paroi            patch     550 faces
  patch sortie           patch     75 faces
  patch entree           patch     75 faces
  non-orthogonalité max 58.0° (moy. 20.9°), asymétrie max 1.22, rapport d'aspect max 2
```

À contrôler ici :
- **l'étendue** : une géométrie dessinée en mm donne « x de 0 à 200 » au lieu de 0.2. Le
  calcul se fait en mètres : ajouter `scale = 0.001` dans `[mesh]` ;
- **les frontières** (« patch ») : toutes celles attendues, avec leur nombre de faces. Une
  frontière `defaultFaces` contient les faces oubliées dans les groupes ;
- **la non-orthogonalité** : au-delà de 70°, un avertissement s'affiche. Dans Gmsh : Mesh →
  « Optimize 3D », ou une taille de maille plus régulière. En ligne de commande, ajouter
  `-optimize_netgen` (tube ci-dessus : de 58° à 43°).

Dans l'interface : page « 2. Maillage », type « Importer un fichier », « Parcourir… ». La
ligne sous le chemin indique « Maillage 3D, 1599 cellules. » ; « Générer le maillage »
affiche la même liste. Les vitesses passent à 3 composantes (colonne « Uz »).

## 4. Écrire le cas et calculer

Rien n'est à préciser sur la dimension : elle est lue dans le fichier `.msh`.
```toml
[mesh]
type = "file"
path = "tube_gmsh_3d.msh"          # relatif au dossier du cas
# scale = 0.001                    # géométrie dessinée en mm

[physics]
nu = 0.02
reference_velocity = 1.0
reference_length = 1.0

[initial]
U = [1.0, 0.0, 0.0]                # 3 composantes

[boundary.entree]                  # nom du groupe physique
type = "inlet"
U = ["2*(1-4*(y**2+z**2))", 0.0, 0.0]

[boundary.sortie]
type = "outlet"
p = 0.0

[boundary.paroi]
type = "wall"

[solver]
mode = "steady"
max_iter = 500
tol = 1e-6

[output]
slice_axis = "z"
slice_value = 0.0
```
```
microrans run2d tube_gmsh_3d.toml
```
```
Cas 3D : 1599 cellules, modèle Laminaire (ν_t = 0), ν = 0.02, …, stationnaire
Maillage : non-orthogonalité max 58.0° (moy. 20.9°), asymétrie max 1.22
  …
  convergé en 119 itérations (3.1 s)
```

## 5. Regarder et vérifier le résultat

- `U.png`, `p.png`… : champs dans un plan x, y ou z = constante (`slice_axis`,
  `slice_value` ; dans l'interface : « Plan de coupe (3D) »). Le plan coupe les tétraèdres
  n'importe où : les morceaux visibles sont des triangles et des quadrilatères inégaux,
  c'est normal, et chacun porte la valeur de sa cellule ;
- `fields.vtk` : champ complet, à ouvrir dans ParaView (File → Open, « Apply », colorer par
  `U`, filtre « Slice » ou « Clip ») ;
- `line_axe.csv`, `line_diametre.csv` : profils demandés par `[[output.lines]]`. Un point
  exactement sur une paroi courbe est vide : la paroi du maillage est faite de facettes, à
  l'intérieur du vrai cercle ;
- `wall_paroi.csv` : pression et frottement sur la paroi.

Solution exacte (Hagen-Poiseuille) : dp/dx = −32 ν U/D² = −0.64, vitesse 2 sur l'axe.
Mesuré avec trois finesses (dp/dx : pente de `line_axe.csv` entre x = 0.5 et 1.6) :

| `h` | tétraèdres | dp/dx | écart | vitesse sur l'axe | itérations |
|---|---|---|---|---|---|
| 0.17 (fourni) | 1 599 | −0.626 | −2.2 % | 1.988 | 119 |
| 0.14 | 2 806 | −0.644 | +0.7 % | 1.975 | 149 |
| 0.10 | 6 965 | −0.633 | −1.0 % | 2.036 | 199 |

Une partie de l'écart vient de la forme : le cercle devient un polygone, 1.8 % plus petit que
le disque pour `h` = 0.17. Les petites valeurs du tableau cachent donc des erreurs qui se
compensent : l'écart local de vitesse atteint 0.17 au premier maillage et 0.07 au dernier, pour
une vitesse de 2.

Raffiner deux ou trois fois et comparer est la seule façon de savoir si un maillage suffit.
Diviser `h` par 2 multiplie le nombre de cellules par 8.

## 6. Partir d'une pièce de CAO (STEP, en mm)

Il faut le volume **du fluide** (l'intérieur du tube), pas la pièce en métal. Exporter ce
volume en STEP, puis :
```
SetFactory("OpenCASCADE");
v() = ShapeFromFile("piece.step");

e = 0.5;       // tolérance, dans l'unité du dessin (ici mm)
entree() = Surface In BoundingBox {  0-e, -1e3, -1e3,    0+e, 1e3, 1e3};
sortie() = Surface In BoundingBox {200-e, -1e3, -1e3,  200+e, 1e3, 1e3};
paroi() = Surface{:};          // toutes…
paroi() -= entree();           // … sauf l'entrée et la sortie
paroi() -= sortie();

Physical Volume("fluide")  = {v()};
Physical Surface("entree") = {entree()};
Physical Surface("sortie") = {sortie()};
Physical Surface("paroi")  = {paroi()};

Mesh.MeshSizeMax = 17;         // mm
```
`Surface In BoundingBox {xmin, ymin, zmin, xmax, ymax, zmax}` désigne les surfaces contenues
dans une boîte. Dans le cas : `scale = 0.001`. Essayé avec un cylindre de 200 mm (1 742
tétraèdres) : l'étendue affichée devient « x de 0 à 0.2 ».

**Plusieurs volumes** qui se touchent (tube + coude) : écrire `Coherence;` avant de mailler,
pour qu'ils partagent leurs surfaces. Sinon le fluide ne passe pas de l'un à l'autre, et
microrans refuse le fichier : « maillage en 2 morceaux sans face commune ».

## 7. Choisir ses cellules

Les tétraèdres maillent n'importe quelle forme, mais coûtent cher : pour la même erreur de
vitesse dans un canal plan, il en faut 4 fois plus que d'hexaèdres et le calcul dure 22 fois
plus longtemps (§ 9). Si la forme est un pavé ou une extrusion selon z, le mailleur de
microrans suffit (`type = "box"`, `[mesh.extrude]`).

Gmsh sait aussi pousser une section le long d'un axe, en couches de prismes :
```
SetFactory("OpenCASCADE");
Disk(1) = {0, 0, 0, 0.5};
Rotate {{0, 1, 0}, {0, 0, 0}, Pi/2} { Surface{1}; }
s() = Extrude {2, 0, 0} { Surface{1}; Layers{20}; Recombine; };
Physical Volume("fluide")  = {s(1)};
Physical Surface("entree") = {1};
Physical Surface("sortie") = {s(0)};
Physical Surface("paroi")  = {s(2)};
Mesh.MeshSizeMax = 0.17;
```
Ces prismes ne sont pas plus précis ici : 1 500 prismes donnent dp/dx +5.8 %, 7 208 donnent
+2.1 %. Leur intérêt est de pouvoir allonger les couches dans le sens de l'écoulement ou les
serrer près d'une paroi, ce que des tétraèdres réguliers ne permettent pas.

## 8. Ce qui est lu, ce qui ne l'est pas

| | |
|---|---|
| Formats | MSH 2.2, 4.1, 4.2 ; texte ou binaire. Pas 4.0, ni les maillages partitionnés |
| Éléments | tétraèdres, pyramides, prismes, hexaèdres, mélangés ou non ; ordre 1 seulement |
| Frontières | un groupe physique de surface par frontière |
| Type des frontières | `[mesh.patch_types]`, comme pour les autres maillages |
| Périodicité | non lue (`periodic` est sans effet sur un maillage importé) |
| Plusieurs volumes | calculés comme un seul fluide, s'ils partagent leurs surfaces |
| Paroi mince interne (groupe sur des faces à l'intérieur du fluide) | non : ignorée, avec un avertissement |
| Calcul | incompressible, SIMPLEC ou instationnaire ; pas l'algorithme couplé, ni le compressible (2D seulement) |

Durée et mémoire de lecture (tétraèdres, machine virtuelle à 4 cœurs partagée, 22 décembre
2026) :

| tétraèdres | fichier texte | lecture | construction du maillage | mémoire (pic) |
|---|---|---|---|---|
| 99 842 | 4.3 Mo | 0.2 s | 4 s | 0.3 Go |
| 1 005 461 | 46 Mo | 1.8 à 2.0 s | 37 à 42 s | 1.2 Go |

En binaire, la lecture tombe à 0.02 s pour 99 842 tétraèdres ; la construction ne change pas.
Le solveur prépare ensuite ses opérateurs : 17 s de plus et un pic de 2.4 Go pour 10⁶
tétraèdres. Dans l'interface, la fenêtre se fige pendant la lecture du fichier choisi.

Messages et corrections : [`depannage.md`](depannage.md), § 1.

## 9. Précision mesurée

Sur tétraèdres et pyramides, le gradient « de Green-Gauss » simple est faux de 41 à 62 % quel que
soit le raffinement : il prend la valeur d'une face là où la droite des deux centres la coupe, pas
en son centre. microrans ramène donc les valeurs et les débits au centre des faces. C'est
automatique (`[solver] gradient = "auto"`), en 2D aussi (triangles, hybride). Mesures du
23 décembre 2026.

**Opérateurs**, sur un cube unité, solution exp(x)·sin(2y)·(1 + z²), erreurs L2 relatives sur
trois finesses, ordre entre les deux plus fines (« avant » : Green-Gauss, `gradient = "gauss"`) :

| Maillage | cellules | gradient avant | gradient | ordre | laplacien avant | laplacien | ordre |
|---|---|---|---|---|---|---|---|
| tétraèdres de Gmsh | 679 / 4 545 / 33 291 | 41 / 45 / 45 % | 9.0 / 4.9 / 2.5 % | 1.0 | 1.5e-2 / 7.0e-3 / 3.9e-3 | 5.1e-3 / 1.5e-3 / 3.7e-4 | 2.1 |
| pyramides (6 par cube) | 750 / 6 000 / 24 576 | 62 / 62 / 62 % | 8.1 / 4.1 / 2.5 % | 1.0 | 5.9e-3 / 1.5e-3 / 6.1e-4 | identique | 2.0 |
| tétraèdres, pyramides, prismes et hexaèdres de Gmsh | 594 / 3 592 / 24 897 | 41 % | 8.0 / 4.3 / 2.3 % | 1.0 | 1.4e-2 / 6.5e-3 / 3.4e-3 | 5.4e-3 / 1.4e-3 / 3.7e-4 | 2.0 |

**Écoulement plan de Poiseuille** (pavé 2 × 1 × 0.5, profil exact à l'entrée), erreur L2 sur
la vitesse :

| Maillage | cellules | Re = 10 | Re = 100 | Re = 1000 |
|---|---|---|---|---|
| hexaèdres | 216 / 1 728 | 6.3e-3 / 1.6e-3 | 3.7e-3 / 1.1e-3 | 9.0e-4 / 6.1e-4 |
| hexaèdres | 8 000 | | 4.1e-4 | |
| tétraèdres de Gmsh | 1 189 / 7 810 / 34 017 | 1.1e-2 / 3.4e-3 / 1.3e-3 | 1.4e-2 / 4.0e-3 / 1.4e-3 | 2.9e-2 / 9.9e-3 / 3.6e-3 |
| pyramides (avant C55) | 1 296 / 10 368 | 8.6e-3 / 2.2e-3 | 1.0e-2 / 2.7e-3 | 1.7e-2 / 5.1e-3 |
| tétraèdres, avant C37 | 34 017 | | 1.3e-2 | |

L'ordre mesuré sur la vitesse est de 1.7 à 2.2 en tétraèdres et de 1.7 à 2.0 en pyramides.
Perte de charge à Re = 100, 34 017 tétraèdres : −0.2 % (+17 % avant C37). Depuis C55 (23 décembre
2026), les hexaèdres sont 1.5 à 3 fois plus précis qu'avant ; les tétraèdres gardent l'ancien schéma
de convection, meilleur pour eux.

**Conduite carrée**, Re = 100, comparée à la série exacte, erreur L2 sur la vitesse : 3.6e-2
puis 9.3e-3 avec 2 103 puis 15 093 tétraèdres (8.7e-2 puis 3.7e-2 avant) ; 1.8e-2, 7.6e-3 et
3.1e-3 avec 432, 3 456 et 16 000 hexaèdres.

**Sphère**, Re = 100 (quart de sphère, domaine de 24 × 8 × 8 diamètres) : C_d 1.093, 1.085 et
1.086 avec 12 380, 20 825 et 39 448 tétraèdres (23 décembre 2026). La référence est 1.085 (Fornberg
1988) ; le calcul axisymétrique de microrans donne 1.088. Avec `gradient = "gauss"` (avant C37) :
1.169 avec 20 825 tétraèdres. Le calcul
le plus fin s'est arrêté à 600 itérations (max_iter) sans être déclaré convergé.

**Coût** (mesuré le 22 décembre, avant la correction locale ; à remesurer) : une itération prend 16 à 17 µs par tétraèdre, contre 8 à 9 µs par hexaèdre (34 000
cellules, laminaire, même machine, essais alternés). Poiseuille à Re = 100, à erreur de vitesse
proche (23 décembre, machine chargée) : 34 017 tétraèdres, 1.4e-3 en 556 s ; 1 728 hexaèdres,
1.1e-3 en 4 s.

La perte de charge est plus fragile que la vitesse quand le maillage est grossier et le
Reynolds élevé. À Re = 1000, avec 1 189 tétraèdres, dp/dx est 4 fois trop faible (−78 %) ;
7 810 : −3.9 % ; 34 017 : +2.8 %. Avec 216 et 1 728 hexaèdres : +10 % et +4 %.

Refaire les mesures sur tétraèdres (cube, Poiseuille, sphère) :
`tools/validation/tetraedres.py`.

Ce qui n'est pas validé sur tétraèdres : la turbulence. Les modèles SA, k-ω, SST et k-ε tournent
et convergent sur un petit canal (648 et 2 700 tétraèdres, Re = 2 000 : 191 à 260 itérations), sans
comparaison à une référence.
