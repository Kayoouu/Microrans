# Premier calcul

Le premier calcul suit le même chemin dans l'interface et en ligne de commande :
1. calculer la cavité entraînée (Re = 100) ;
2. comparer le résultat à la référence publiée ;
3. changer le nombre de Reynolds ;
4. calculer la traînée d'un cylindre ;
5. vérifier que le résultat ne dépend plus du maillage.

Comptez 15 minutes. Les sorties montrées ici ont été obtenues en suivant ce texte. Les
durées dépendent de la machine.

Termes : [`glossaire.md`](glossaire.md) ; en cas de problème :
[`depannage.md`](depannage.md) ; toutes les clés du fichier de cas :
[`reference_cas.md`](reference_cas.md).

## 1. Le cas : une cavité carrée

Une boîte carrée de côté 1, remplie de fluide. Le couvercle glisse vers la droite à la
vitesse 1 et entraîne le fluide, qui tourne en un grand tourbillon.

Avec ν = 0.01 m²/s, le nombre de Reynolds vaut Re = U L / ν = 1 × 1 / 0.01 = 100 :
l'écoulement est laminaire et stationnaire. Ghia, Ghia & Shin (1982) ont publié la vitesse
le long de l'axe vertical : c'est la référence classique pour vérifier un code.

## 2. Dans l'interface

Lancer `microrans gui`, ou l'exécutable `microrans-gui` (`microrans-gui.exe` sous Windows).

À gauche, **l'assistant** : l'arbre des étapes du cas (coche verte : complet ; triangle : à vérifier ; croix : erreur), et en
haut la « Prochaine étape ». Un clic sur une étape ouvre sa page. L'ancienne liste numérotée reste disponible : menu
Affichage, décocher « Assistant (arbre du cas) ».

1. **Accueil.** Choisir, dans le groupe « Commencer ici », « Cavité entraînée, Re = 100 »
   (colonne « Durée » : 6 s). Sa description s'affiche sous la liste. Cliquer « Ouvrir
   l'exemple ».
2. **Maillage.** L'interface y passe d'elle-même. Cliquer « Générer le maillage » :
   ```
   4096 cellules (4096 quadrilatères)
   non-orthogonalité max 0.0°, moyenne 0.0°
   asymétrie max 0.00, allongement max 1
   ```
   C'est un maillage régulier de 64 × 64 carrés, donc de qualité parfaite.
3. **Physique** et **Conditions limites** : rien à changer.
   - Physique : ν = 0.01 et modèle laminaire.
   - Conditions limites : le couvercle « lid » est une paroi qui se déplace à U = (1, 0) ; les trois
     autres côtés (« walls ») sont des parois fixes.
4. **Calcul.** Cliquer « Lancer le calcul ». Les résidus s'affichent pendant le calcul
   et doivent baisser.
5. **Résultats.** À la fin s'ouvre **Résultats › Diagnostic** : « Convergé », et « Indépendance au maillage non
   vérifiée », car un seul maillage a été calculé (« Calculer les 3 finesses » le ferait). Cliquer ensuite
   **Résultats › Champs et efforts**. Le résumé commence par :
   ```
   Calcul stationnaire, laminaire — 4 096 cellules.
   Convergé en 17 itérations.
   ν = 0.01 m²/s, U = 1, L = 1 → Re = U L / ν = 100.
   ```
   Choisir un champ dans la liste (|U|, U_x, pression, vorticité…) et cliquer « Tracer
   le champ ». « Ouvrir le dossier de résultats » montre les fichiers écrits.
6. **Changer le Reynolds.**
   - Physique : ν = 0.0025 (soit Re = 400).
   - Calcul : « Lancer le calcul ».
   - Le résumé affiche `Re = U L / ν = 400` et « Convergé en 29 itérations ».
7. **Garder son cas** : menu Fichier, « Enregistrer sous… ». Le fichier `.toml` enregistré
   est le même que celui de la ligne de commande (§ 3). Dans un autre dossier, les fichiers
   qu'il cite en relatif (contour `.dat`, maillage importé) sont copiés à côté ; un fichier
   de reprise est cité par son chemin complet.

Les sections 4 et 5 se font aussi dans l'interface :
- **Profil sur une ligne** : page « Champs et efforts », « Tracer le profil ».
- **Cylindre** : Accueil, « Cylindre, Re = 20 ».
- **Raffiner le maillage** : page « Maillage », nombres de mailles, ou **Maillage › Proposition** : tailles calculées à partir du
  nombre de Reynolds, chacune avec sa raison ; rien ne change avant « Appliquer ».

## 3. En ligne de commande

```
microrans examples                    # liste des exemples, avec leur durée
microrans examples cavite_re100       # copie modifiable dans le dossier courant
```
```
Copié : cavite_re100.toml
Modifier cavite_re100.toml, puis : microrans run2d cavite_re100.toml
```

Le fichier de cas est un texte en sections :
- `[mesh]` : rectangle 64 × 64, et noms des quatre côtés ;
- `[physics]` : `nu = 0.01` ;
- `[boundary.lid]` : paroi mobile, `U = [1.0, 0.0]` ;
- `[boundary.walls]` : parois fixes ;
- `[solver]` : `max_iter = 2000`, `tol = 1e-6` ;
- `[output]` : dossier de résultats.

```
microrans run2d cavite_re100.toml
```
```
Cas 2D : 4096 cellules, modèle Laminaire (ν_t = 0), ν = 0.01, …, stationnaire
Algorithme : couplé pression-vitesse (automatique)
Maillage : non-orthogonalité max 0.0° (moy. 0.0°), asymétrie max 0.00
  it     1  Ux=1.00e+00  Uy=0.00e+00  p=0.00e+00  continuity=1.12e-17
  …
  convergé en 17 itérations (1.0 s)

Calcul stationnaire, laminaire — 4 096 cellules.
Convergé en 17 itérations (1.0 s).
ν = 0.01 m²/s, U = 1, L = 1 → Re = U L / ν = 100.

Efforts (coefficients : force / (½ U² L), par unité de profondeur) :
  frontière        Cd        Cl        Cm   y⁺ max
  walls        0.4371  -0.06653    0.5762   0.6457
  lid         -0.4387   0.06637   -0.6159    0.921
…
Résultats dans …/results/cavite_re100
```

Lire cette sortie :
- **Les colonnes Ux, Uy, p, continuity** sont les résidus : de combien chaque équation est
  encore loin d'être satisfaite. Le calcul s'arrête quand ils passent sous `tol`
  (« convergé »).
- **Les efforts** : sur une cavité fermée, Cd et Cl n'ont pas de sens aérodynamique. Ce
  sont les efforts du fluide sur chaque frontière, adimensionnés.

Fichiers écrits dans `results/cavite_re100` :

| Fichier | Contenu |
|---|---|
| `U.png`, `p.png`, `vorticity.png`, `mesh.png`, `T.png` (thermique) | figures des champs et du maillage |
| `convergence.png`, `history.csv` | résidus au fil des itérations |
| `summary.json` | toutes les valeurs du résumé |
| `wall_lid.csv`, `wall_walls.csv` | le long de chaque paroi : Cp, Cf, y⁺ |
| `fields.vtk` | champs complets, à ouvrir dans ParaView |
| `checkpoint.npz` | sauvegarde, pour poursuivre le calcul |

## 4. Comparer à la référence

Ajouter à la fin de `cavite_re100.toml` un profil le long de l'axe vertical x = 0.5 :

```toml
[[output.lines]]
name = "axe"
start = [0.5, 0.0]
end = [0.5, 1.0]
n = 101
```

Relancer `microrans run2d cavite_re100.toml`. Le fichier `line_axe.csv` (colonnes
`s, x, y, Ux, Uy, U_mag, p`) et la figure `line_axe.png` apparaissent. Comparaison avec le
tableau de Ghia et al. :

| y | u de Ghia et al. (1982) | u de microrans (64 × 64) |
|---|---|---|
| 0.8516 | +0.2315 | +0.2361 |
| 0.5000 | −0.2058 | −0.2086 |
| 0.4531 | −0.2109 | −0.2133 |
| 0.1719 | −0.1015 | −0.1018 |

Sur les 17 points du tableau, l'écart maximal est de 0.005. Le tableau complet est dans
`microrans/fv2d/benchmarks.py`.

## 5. Changer un réglage sans modifier le fichier

```
microrans run2d cavite_re100.toml --set physics.nu=0.0025 -o results/cavite_re400
```
```
Convergé en 29 itérations (1.9 s).
ν = 0.0025 m²/s, U = 1, L = 1 → Re = U L / ν = 400.
```

`--set` remplace une clé pour ce calcul seulement. Plusieurs clés se suivent ; un texte
s'écrit tel quel : `--set solver.convection_U=upwind solver.max_iter=400`.

**Faute de frappe.** Une clé mal écrite est signalée, puis **ignorée** :
```
ATTENTION : [solver] max_iterr : clé inconnue, ignorée — vouliez-vous dire « max_iter » ?
```

## 6. Un résultat physique : la traînée d'un cylindre

```
microrans examples cylindre_re20
microrans run2d cylindre_re20.toml
```
```
Convergé en 20 itérations (1.6 s).
ν = 0.05 m²/s, U = 1, L = 1 → Re = U L / ν = 20.

  frontière        Cd        Cl        Cm   y⁺ max
  cylinder      2.011         0         0  0.06331
  cylinder : Cd = 1.208 (pression) + 0.8034 (frottement).
```

Les grandeurs de référence sont U = 1 et le diamètre L = 1, donc Cd = traînée / (½ U² L).
Fornberg (1980) donne Cd = 2.000 dans un domaine infini : l'écart est de 0.6 %, dont 0.4 % viennent
de la taille du domaine (ci-dessous). D'autres calculs publiés donnent un peu plus (2.045, Dennis &
Chang 1970).

**Le maillage est-il assez fin ?** Refaire le calcul avec deux fois plus de mailles dans
chaque direction et une première maille deux fois plus fine :
```
microrans run2d cylindre_re20.toml --set mesh.n_around=192 mesh.n_radial=128 mesh.first_height=0.005 -o results/cyl_fin
```
```
Cas 2D : 24576 cellules, …
Convergé en 17 itérations (6.2 s).
  cylinder      2.009 …
```

Cd passe de 2.011 à 2.009, soit 0.1 % d'écart avec 4 fois plus de cellules. Le premier
maillage suffisait. Ce contrôle est à faire pour tout nouveau cas.

**Le domaine est-il assez grand ?** Même question pour le rayon du champ lointain
(`mesh.farfield_radius`, 40 diamètres dans l'exemple) :
```
microrans run2d cylindre_re20.toml --set mesh.farfield_radius=20 -o results/cyl_r20
microrans run2d cylindre_re20.toml --set mesh.farfield_radius=80 -o results/cyl_r80
```
Cd affiche 2.029 puis 2.005 (contre 2.011 à R = 40) : il change encore de 0.9 %, puis de 0.3 % quand
R double. Ici, la taille du domaine compte autant que le maillage. Le logiciel réduit déjà cette
erreur : à la frontière lointaine il impose l'écoulement uniforme **plus** la vitesse que le corps y
induit (ligne « Champ lointain » du journal). Sans cela (`--set boundary.farfield.vortex=none`), Cd
serait de 2.078, 2.035 et 2.017. Avec trois maillages
ou trois domaines, la fonction Python `microrans.gci.gci` estime l'ordre de convergence, la
valeur extrapolée et une bande d'incertitude (README § 6, « Incertitude de maillage »).

## 7. Un cas 3D : la conduite carrée

Écoulement établi dans une conduite de section carrée (côté 1), poussé par une force
volumique. Solution exacte (série de White) : vitesse débitante 3.5144.

**Dans l'interface** : Accueil, groupe « 3D », « Conduite carrée laminaire (solution
exacte) », « Ouvrir l'exemple » ; page « Maillage », « Générer le maillage » (vue en
perspective des frontières et coupe) ; page « Calcul », « Lancer le calcul » ; page
« Champs et efforts », « Plan de coupe (3D) » : `x =` et une cote vide (plan médian), puis
« Tracer le champ » : la section de la conduite.

**En ligne de commande** :
```
microrans examples conduite_carree_3d
microrans run2d conduite_carree_3d.toml
```

Ce qui change par rapport à la 2D, dans le fichier :
- `[mesh] type = "box"` : pavé d'hexaèdres, bornes `x0` … `z1`, mailles `nx`, `ny`, `nz`.
  La conduite est selon x, avec 2 mailles seulement en x : `periodic = [["inlet",
  "outlet"]]` rend l'écoulement établi (le même dans chaque section) ;
- six faces nommées (`names`) : `left` / `right` (x), `bottom` / `top` (y), `back` /
  `front` (z). Chaque face non périodique a sa condition `[boundary.…]` (ici 4 parois) ;
- les vecteurs ont 3 composantes : `body_force = [1.0, 0.0, 0.0]`, `U = [3.0, 0.0, 0.0]`,
  sondes `[x, y, z]` ;
- `[output] slice_axis = "x"` : figures dans la section x = cte (défaut : plan z médian, ici
  une bande de 2 mailles le long de l'axe, sans intérêt).

```
Cas 3D : 2048 cellules, modèle Laminaire (ν_t = 0), ν = 0.01, …, stationnaire
  …
  convergé en 395 itérations (10.0 s)
…
Sonde (0.25, 0, 0) : Ux = 7.37, Uy = 2.517e-17, Uz = -1.562e-17, p = 1.188e-16.
Vitesse moyenne dans le domaine : (3.512, 0, 0).
```

Vitesse débitante 3.512 contre 3.5144 : −0.06 % avec 32 × 32 mailles dans la section
(`--set mesh.ny=16 mesh.nz=16` : 3.508, −0.17 %). L'écart est divisé par 2.7 quand la maille
l'est par 2.

Résultats : `U.png`, `p.png` (section x = 0.25), `line_diagonale.png` (profil sur la
diagonale de la section), `wall_*.csv` (une par paroi), et **`fields.vtk`**, le champ 3D
complet. Dans ParaView : File → Open, choisir `fields.vtk`, « Apply » ; colorer par `U` ;
filtre « Slice » (normale x, y ou z) pour une coupe quelconque, « Clip » pour voir
l'intérieur.

**Extruder un cas 2D.** Tout maillage 2D devient 3D avec `[mesh.extrude]` (dans
l'interface : page « Maillage », case « Extruder le maillage 2D en 3D », puis « Faces z
min / z max »). Le cylindre de la section 6 sur une couche entre deux plans de symétrie :
```
microrans run2d cylindre_re20.toml --set mesh.extrude.nz=1 boundary.back.type=symmetry boundary.front.type=symmetry "boundary.farfield.U=[1,0,0]" "initial.U=[1,0,0]" -o results/cyl3d
```
```
Calcul stationnaire, laminaire, 3D — 6 144 cellules.
Convergé en 248 itérations (15.2 s).
  cylinder      2.011         0         0         0  0.06331
```
Même C_d qu'en 2D (2.011). Les faces d'extrusion s'appellent `back` (z = z0) et `front`
(z = z1) et il leur faut une condition, comme à toute frontière (sinon : « Conditions aux
limites manquantes pour : back, front ») ; les vitesses passent à 3 composantes (sinon :
« 3 composantes attendues »). Avec plusieurs couches, le résultat n'est plus exactement le
2D (README, § 8, limite 17).

**Une autre forme** (tube, coude, pièce de CAO) : la mailler dans Gmsh, puis importer le
`.msh`. Pas à pas, de la géométrie au résultat : [`maillage_3d_gmsh.md`](maillage_3d_gmsh.md).

## 8. Votre propre profil

Un profil se lit dans un fichier de points (`.dat` au format Selig ou Lednicer, comme ceux des
bases de données publiques, ou `.csv`). Copier l'exemple `naca0012_sa` et remplacer son corps :
```toml
[[bodies]]
type = "file"
path = "mon_profil.dat"    # à côté du fichier de cas
name = "airfoil"
incidence = 4.0
```
Les coordonnées sont celles du fichier : si la corde n'y vaut pas 1, `scale` les multiplie
(`scale = 0.01` pour une corde de 100) ; un message prévient si la taille du corps ne va ni avec le
domaine ni avec la longueur de référence. Le logiciel fait passer une courbe lisse par les points et
resserre les mailles au bord d'attaque et au bord de fuite. Vérifié avec le NACA 0012 : le profil lu
dans un fichier donne le même C_d que le profil créé par `type = "naca"`, à 0.1 % près avec
160 points, à 1 % près avec 60 (incidence 10°). Un fichier de moins de 40 points décrit mal le bord
d'attaque : le compléter si possible.

- Bord de fuite épais (fréquent dans ces fichiers) : garder le maillage en O de l'exemple ; le maillage
  en C demande un bord de fuite pointu.
- Contour à facettes (losange, pièce plane) donné par beaucoup de points : ses angles restent vifs s'ils
  tournent nettement plus que leurs voisins ; sinon, `smooth = false` garde des segments droits.
- Ces calculs de profils sont entièrement turbulents (pas de transition) et ne prédisent pas le
  décrochage : README, § 8, points 6 et 10.

## Ensuite

- **Autres exemples** (`microrans examples`) : turbulence (plaque plane, profil NACA 0012,
  polaire), thermique, fluides non newtoniens, compressible. Chaque fichier d'exemple
  commence par sa référence.
- **Instationnaire** : `cylindre_re100_urans` (lâcher de tourbillons, 2,5 min). À Re = 100,
  un calcul stationnaire du cylindre converge vers une solution fausse
  (voir [`depannage.md`](depannage.md), § 4).
- **Turbulence** : vérifier y⁺ (colonne `y⁺ max` du résumé) : ≈ 1 en traitement résolu,
  30 à 300 avec lois de paroi.
- **Un calcul qui diverge ou ne converge pas** : voir [`depannage.md`](depannage.md).
- **3D** : section 7 ; autres exemples `canal_turbulent_3d`, `cavite_cubique_re100_3d`,
  `tube_gmsh_3d` (maillage de Gmsh), `trou_radial_tournant_3d` (repère tournant, chaleur :
  [`repere_tournant.md`](repere_tournant.md)).
  Ce qui n'existe pas en 3D : README, § 8, limite 17.
