# Dépannage

Que faire quand un cas est refusé, quand le calcul diverge, ne converge pas, ou donne un
résultat douteux. Les messages cités sont ceux qu'affiche le logiciel. Chaque piste
indique le cas sur lequel elle a été essayée et ce qui a été mesuré. Une piste qui n'a pas
marché sur ce cas est signalée aussi.

Termes : [`glossaire.md`](glossaire.md) ; toutes les clés du fichier de cas :
[`reference_cas.md`](reference_cas.md) ; premier calcul : [`tutoriel.md`](tutoriel.md).

**Où lire les messages.**
- En ligne de commande : `Erreur : …` (calcul refusé ou arrêté) et `ATTENTION : …` (calcul
  lancé, point à vérifier).
- Dans l'interface :
  - fenêtre « Réglages à corriger » : le calcul n'est pas lancé ;
  - fenêtre « À vérifier avant de lancer » : on peut lancer quand même ;
  - fin du calcul : résumé de la page « Résultats › Champs et efforts » ; la page « Diagnostic » explique chaque avertissement.
- Les noms de réglages des messages (`[solver] max_iter`…) sont ceux du fichier de cas,
  visibles dans l'onglet « Fichier de cas (TOML) ».

## 1. Le cas est refusé avant le calcul

Le cas est vérifié avant le maillage. Toutes les erreurs sont listées ensemble. Rien n'est
calculé tant qu'il en reste une.

| Message (extrait) | Cause | Que faire |
|---|---|---|
| `max_iterr : clé inconnue, ignorée — vouliez-vous dire « max_iter » ?` | faute de frappe : la valeur est **ignorée**, la valeur par défaut s'applique | corriger le nom |
| `nombre entier attendu (écrire 10, sans « .0 »)` | `nx = 10.0` | écrire `10` |
| `[physics] : donner la viscosité nu (m²/s) ou le nombre de Reynolds reynolds` | ni ν ni Re | donner l'un des deux |
| `nu = … et reynolds = … donnés ensemble` | les deux | n'en garder qu'un |
| `Ce fichier décrit seulement un maillage (ni [physics] ni [boundary])` | exemples `mesh_*` | `microrans mesh <fichier>`, ou partir d'un exemple de calcul (`microrans examples`) |
| `[[bodies]] « a » et « b » se recouvrent ou se touchent : impossible en maillage hybride` | corps superposés, maillage `hybrid` | écarter les corps, ou maillage `unstructured` |
| `… se recouvrent ou se touchent : ils formeront un seul obstacle` (ATTENTION) | même chose en `unstructured` | voulu (obstacle composé) ou corps à écarter |
| `écart … < 2 × épaisseur des couches de paroi` | couches de paroi qui se croisent (`hybrid`) | écarter les corps, ou réduire `[mesh.layers]` |
| `le maillage en O entoure exactement un corps` | plusieurs corps en `ogrid` | maillage `unstructured` ou `hybrid` |
| `le maillage en C entoure exactement un profil` | plusieurs corps en `cgrid` | maillage `unstructured` ou `hybrid` |
| `Maillage en C : pas de bord de fuite pointu` | bord de fuite épais (NACA `trailing_edge = "open"`, fichier de points) ou corps arrondi | `trailing_edge = "closed"` ou `"sharp"` ; sinon `ogrid` ou `hybrid` |
| `lois de paroi incompatibles avec le modèle ke` (ou `sst_gamma`) | ces modèles exigent y⁺ ≈ 1 | `wall_treatment = "resolved"`, ou SA, k-ω, SST |
| `non newtonien en laminaire uniquement` | loi de viscosité + modèle de turbulence | `model = "laminar"` |
| `chaque couche est 1.28 fois plus épaisse que la précédente` (ATTENTION) | maillage en O ou en C avec turbulence : trop peu de couches entre la paroi et le champ lointain | suivre le `n_radial` conseillé, ou réduire `farfield_radius` (15 à 20 cordes suffisent autour d'un corps isolé) ; mesuré : C_d d'un profil à 10° 10 % trop faible |
| `[mesh] 1 000 000 cellules : prévoir ~1.2 Go de mémoire et ~15 s par itération` (ATTENTION) | maillage structuré de plus de 500 000 cellules | régler d'abord le cas sur un maillage plus grossier |
| `3 composantes attendues [x, y, z] (maillage 3D …)` | cas 3D (`type = "box"` ou `[mesh.extrude]`) avec un vecteur à 2 composantes | écrire `U = [ux, uy, uz]`, `body_force = [fx, fy, fz]`… |
| `Maillage 3D (…) : … disponible(s) en 2D seulement` | option sans version 3D (axisymétrique, swirl, poreux, disques, couplé, animation, compressible) | la retirer, ou calculer en 2D |
| `[rotation] : pas en axisymétrique`, `farfield : impossible dans un repère tournant` | option sans sens dans un repère tournant | axisymétrique : `[physics] swirl = true` ; sinon entrée / sortie ([`repere_tournant.md`](repere_tournant.md)) |
| `[rotation] : le modèle de turbulence ignore la rotation` (ATTENTION) | modèle RANS dans un repère tournant | résultat non validé ; laminaire seulement pour l'instant |
| `reprise d'un calcul 2D sur un maillage 3D impossible` | `restart` d'un calcul d'une autre dimension | repartir d'un calcul de même dimension |
| `syntaxe TOML incorrecte (ligne …, colonne …)` | guillemets typographiques, virgule décimale (`nu = 0,01`), clé sans valeur | corriger la ligne indiquée |
| `… n'est pas en UTF-8 : lu comme Latin-1 / Windows-1252` (ATTENTION) | fichier enregistré par un ancien éditeur | l'enregistrer en UTF-8 (le BOM du Bloc-notes est accepté) |
| `frontière « … » inexistante. Frontières du maillage : …` | nom mal écrit dans `periodic` | prendre un nom de la liste |
| `Type de frontière inconnu « … » (frontière …). Choix : wall, patch, symmetry, empty` | type mal écrit dans `patch_types` (`symetrie`…) | prendre un type de la liste (la suggestion est indiquée) |
| `[mesh] periodic : sans effet pour un maillage « file »` (ou `ogrid`, `unstructured`, `hybrid`) (ATTENTION) | frontières périodiques demandées sur un maillage qui ne les gère pas | maillage `rectangle`, `blocks` ou `box` ; en 3D extrudé, `[mesh.extrude] periodic` pour les faces z |
| `[output] slice_axis / slice_value : sans effet en 2D` (ATTENTION) | plan des figures donné pour un cas 2D | retirer ces clés (elles servent aux cas 3D) |
| `Conditions aux limites manquantes pour : …` | frontière sans `[boundary.<nom>]` (en 3D extrudé : faces `back`, `front`) | ajouter la section ; faces d'extrusion : `type = "symmetry"` ou `[mesh.extrude] periodic` |
| `fichier Gmsh binaire tronqué ou abîmé`, `section(s) Gmsh … absente(s)` | copie ou export interrompu | réexporter le `.msh` depuis Gmsh |
| `format MSH 4.0 non lu` | ancien format | Gmsh : `gmsh fichier.msh -save -format msh41 -o nouveau.msh` |
| `… : seulement des surfaces, … le maillage de volume manque` | maillage 3D non généré, ou pas de groupe physique de volume | `gmsh -3` et `Physical Volume("fluide") = {1};` ([`maillage_3d_gmsh.md`](maillage_3d_gmsh.md), § 1) |
| `… : aucun groupe physique de surface` | frontières sans nom | un `Physical Surface("nom") = {…};` par frontière |
| `Le fichier « … » est un maillage 2D` (ou `Maillage 3D (fichier « … »)`) | vecteurs du cas d'une autre dimension que le fichier | 2 composantes en 2D, 3 en 3D |
| `éléments d'ordre 2 ou plus (…), non lus` | éléments courbes | `Mesh.ElementOrder = 1;` dans le `.geo` |
| `maillage en 2 morceaux sans face commune` | volumes maillés séparément | `Coherence;` avant de mailler |
| `… élément(s) de volume nul (aplatis)` | tétraèdres écrasés | Gmsh : « Optimize 3D », ou revoir la taille de maille à l'endroit indiqué |
| `… éléments de volume retourné(s) : réorientés` (ATTENTION) | sommets numérotés à l'envers | rien à faire : sans effet sur le calcul |
| `… face(s) à l'intérieur du fluide` (ATTENTION) | groupe de surface posé à l'intérieur du volume | ignorées : une paroi mince interne n'est pas possible |
| `… cellule(s) sans face intérieure` | une seule maille (`nx = ny = 1`) | au moins 2 cellules |
| `clé de [output] : la déplacer` (ATTENTION) | clé écrite dans une autre section | la déplacer dans la section indiquée |

Après le calcul : `Figures de champs omises : plan x = … hors du domaine` (ATTENTION) — la
cote `[output] slice_value` est hors du maillage ; les résultats (`fields.vtk`, CSV) sont
écrits, seules les figures de champs manquent : corriger la cote. Dans l'interface, cocher
« Extruder » sur un cas axisymétrique, poreux, animé… affiche `Extrusion 3D impossible : …
disponible(s) en 2D seulement` : retirer d'abord ces options.

## 2. Le calcul diverge

Le calcul s'arrête et l'affiche. Les résultats de ce calcul ne sont pas écrits.

### Incompressible, stationnaire

```
Erreur : Le calcul a divergé à l'itération 28 (vitesses infinies, non définies ou
démesurées). Pistes : démarrer en convection_U = "upwind", puis repasser en kappa et
poursuivre (--continue, ou « Continuer le calcul précédent ») ; qualité du maillage (ligne
« Maillage » en tête du calcul) ; conditions aux limites ; sous-relaxations plus faibles.
```

Causes les plus fréquentes : une condition aux limites manquante ou inversée, un maillage très
déformé, un départ trop loin de la solution. Avec `algorithm = "auto"` (défaut), un solveur
couplé qui diverge est déjà relancé avec SIMPLEC, sans rien demander. Si le message apparaît quand
même, partir du schéma `upwind`, plus stable, puis revenir à `kappa` et continuer.

**Ne pas garder le résultat en `upwind`** : il est moins précis. Mesuré sur un profil à volet
(`mesh_naca_multi.toml` complété par Re = 100, une entrée, une sortie et deux parois ; 24 382
mailles ; 23 décembre 2026), convergé dans les deux cas en 21 itérations :

| Convection de U | C_l du profil | C_d du profil |
|---|---|---|
| `kappa` (défaut) | 0.755 | 0.426 |
| `upwind` | 0.792 (+4.8 %) | 0.455 (+7.0 %) |

**Procédure en ligne de commande** :

```
microrans run2d cas.toml -o res --set solver.convection_U=upwind solver.max_iter=400
microrans run2d cas.toml -o res --continue
```

La 2e commande reprend `res/checkpoint.npz` avec les réglages du fichier
(`kappa`, le défaut) et fait `max_iter` itérations **de plus**.

**Procédure dans l'interface** :
1. Page « Étude › Schémas et arrêt » : « Convection U » = upwind, « Itérations max » = 400.
2. Page « Calcul » : « Lancer le calcul ».
3. Revenir en kappa (page « Schémas et arrêt »).
4. Page 6 : « Continuer le calcul précédent ».

**Qualité du maillage.** Chaque calcul affiche en tête :

```
Maillage : non-orthogonalité max 63.2° (moy. 8.2°), asymétrie max 19.25
  ATTENTION : asymétrie max 19.25 > 4 (seuil usuel : précision et convergence dégradées)
```

La même alerte apparaît dans la page « Maillage » de l'interface et dans
`microrans mesh`. Les seuils (70° et 4) sont ceux d'OpenFOAM. Ce sont des seuils d'alerte
usuels, pas une limite au-delà de laquelle le calcul échoue à coup sûr. Pour améliorer le
maillage :
- mailles plus fines là où la géométrie est fine (`h_surface`) ; `surface_angle` (6° par
  défaut) les resserre déjà là où le corps est courbé et au bord de fuite ;
- `growth` plus faible ;
- plus d'itérations du mailleur (`[mesh] max_iter`).

### Incompressible, instationnaire

Le message propose : pas de temps plus petit, ou `adjust_dt = true`, qui ajuste Δt au
nombre de Courant `max_co`. Avec un schéma en temps explicite, un Δt trop grand est
signalé **avant** le calcul :

```
ATTENTION : Δt = … au-delà de la limite de stabilité de rk3 (Co = …, Dn = …, limites … / …) :
risque de divergence. Réduire Δt ou activer adjust_dt.
```

Un calcul peut aussi être faux **sans s'arrêter**. Avec un schéma implicite, ce message apparaît alors
pendant le calcul, et dans `summary.json` (`warnings`) :

```
ATTENTION : la vitesse change de sens à chaque pas de temps : calcul instable, ou Δt beaucoup trop
grand ; efforts et champs ne sont pas fiables. Pistes : time_scheme = "backward", ou
cn_theta = "auto" (défaut) ; Δt plus petit (Courant < 1)
```

Cause habituelle : Crank-Nicolson avec `cn_theta = 0.5` imposé. Laisser `cn_theta = "auto"`, ou prendre
`time_scheme = "backward"`. Contrôle simple d'un réglage : quand l'écoulement devient stationnaire, le
calcul en temps doit donner les mêmes efforts que `mode = "steady"`.

### Compressible

```
Erreur : État non physique (ρ ≤ 0 ou p ≤ 0) dans 12 cellule(s). Pistes : réduire [solver]
cfl (Runge-Kutta : les exemples utilisent 0.8 à 2) ; en stationnaire, steady_scheme =
"implicit" ; démarrer à l'ordre 1 (first_order_iter) ou flux hllc ; vérifier les conditions
aux limites et la qualité du maillage.
```

Essais sur l'exemple `compressible_rampe_mach2` (5 400 cellules ; l'exemple est réglé en
Runge-Kutta RK3, `cfl = 2`) :

| Réglage | Résultat mesuré |
|---|---|
| `cfl = 2` (exemple) | converge, 722 itérations, 12 s |
| `cfl = 4` ou `8` | s'arrête dès les premières itérations (« État non physique ») |
| `cfl = 4` ou `8` avec `first_order_iter = 300` | s'arrête aussi : ne rattrape pas un CFL trop grand |
| `cfl = 8`, `steady_scheme = "implicit"` | converge, 64 itérations, 1.9 s ; même solution (pression à 3·10⁻⁸ près) |
| `limiter = "none"`, flux roe ou hllc | converge (488 itérations) |

En stationnaire, le schéma implicite est donc à essayer en premier. Il est déjà utilisé
par les exemples NACA transsonique et plaque plane.

**Corps épais à M ≥ 2** (cylindre, nez arrondi) : jusqu'à C61, arrêt dès les premières itérations, quels
que soient le schéma et le CFL. Depuis C62, un cylindre en fluide parfait converge à M = 2, 3, 6 et 10 en
implicite avec `cfl = 2`, `cfl_max = 50`. « Pas implicite : état non physique malgré la sous-relaxation »
signifie maintenant 50 pas bloqués de suite : baisser `cfl_max`, puis `cfl`.

En instationnaire, `cfl` est rapporté à la somme des flux sur les faces d'une cellule. Sur
le tube de Sod (une seule rangée de cellules carrées), `cfl = 3` reste stable et précis :
erreur sur ρ identique à celle de `cfl = 0.8`. La limite dépend donc du maillage.

## 3. « NON CONVERGÉ »

```
NON CONVERGÉ après 50 itérations (0.6 s) : résultats à vérifier (augmenter max_iter, voir les résidus).
```

Le calcul stationnaire a atteint `max_iter` avant que les résidus passent sous `tol`. Les
résultats sont écrits, mais ce n'est pas une solution convergée. En ligne de commande, le
code de sortie vaut 1.

À faire :
1. Regarder `convergence.png` (ou `history.csv`, ou le bouton « Historique » de
   l'interface).
2. Si les résidus baissent encore : continuer avec `--continue` ou « Continuer le calcul
   précédent », qui ajoutent `max_iter` itérations.
3. Si les résidus baissent lentement : regarder la ligne « Algorithme » en tête du calcul. Avec
   SIMPLEC en 2D (demandé dans un ancien fichier de cas), passer à `[solver] algorithm =
   "auto"` ou `"coupled"` : mesuré sur les exemples (README, § 5.5), 2 à 27 fois moins de
   temps, sauf pour la transition SST-γ et la convection naturelle, où il est un peu plus
   lent. « le solveur couplé a divergé… reprise… avec SIMPLEC » : repli automatique, le
   résultat est celui de SIMPLEC ; si les deux divergent, voir § 2.
4. « le calcul tourne en rond (résidu …) : relax_U 0.9 → 0.82, relax_turb … » : le programme a vu que les résidus ne baissent plus
   et que la vitesse repasse par les mêmes valeurs ; il baisse seul ces deux sous-relaxations, trois fois au plus. Rien à faire. Il ne touche
   jamais une valeur donnée dans le fichier : si le calcul oscille et que `relax_U`, `relax_turb` ou `relax_p` y sont donnés, les
   retirer d'abord. `relax_p = 0.7`, conseillé ici jusqu'au 28 décembre 2026, peut entretenir l'oscillation au lieu de la
   supprimer ([`repere_tournant.md`](repere_tournant.md), § 4, point 9).
5. Si les résidus stagnent ou oscillent toujours, l'écoulement réel est peut-être
   instationnaire : essayer `mode = "transient"`. L'inverse n'est pas vrai : un calcul
   stationnaire peut converger alors que l'écoulement réel est instationnaire (§ 4).

Résidus déjà sous `tol`, mais le calcul continue (journal : « résidus < tol, mais efforts
encore en variation… : poursuite ») : c'est le garde-fou `[solver] forces_check`. L'arrêt sur
les résidus n'est accepté que si chaque composante de l'effort de chaque paroi est restée à
1e-4 près (relatif) de sa valeur sur les 100 dernières itérations (ou le dernier cinquième
d'un calcul long) : sur un profil NACA 0012, `tol = 1e-5`
seul laissait les efforts à 0.6 à 1.3 % de leur valeur finale. Un « NON CONVERGÉ » avec des
résidus sous `tol` signifie donc que les efforts bougeaient encore : augmenter `max_iter`, ou
poursuivre avec `--continue` (depuis le 22 décembre 2026, la reprise garde l'historique des
efforts ; avant, elle s'arrêtait « convergée » au bout de 2 itérations, C_d du même profil
encore faux de 1.6e-3). Départ d'un autre calcul (balayage, multigrille, sauvegarde plus
ancienne) : fenêtre entière exigée, donc au moins 100 itérations (20 avec le solveur couplé).
`forces_check = 0` revient à l'ancien critère (déconseillé).

`monitor_tol` (arrêt quand les efforts ne bougent plus, journal : « convergé (efforts
stabilisés) ») borne la variation des efforts sur la fenêtre, pas leur erreur : mesuré, l'erreur
restante va jusqu'à 2.8 fois `monitor_tol` (calcul qui converge lentement). Pour une
précision de 1e-3 sur les efforts, régler `monitor_tol = 3e-4` (erreur mesurée : 3.3e-4 au
plus sur 24 calculs). Il peut ne jamais se déclencher si une composante d'effort est nulle
(C_l d'un corps symétrique : cylindre Re 20, de 1e-5 à 1e-3 ; canal 3D, seulement à 1e-3) :
le calcul s'arrête alors sur `tol` ou à `max_iter`.

En **compressible**, les deux critères portent sur une autre fenêtre : le dernier quart des
itérations faites (au moins `monitor_window` = 200 pour `monitor_tol`), avec l'écart maximal
de chaque composante. Erreur restante mesurée : 1e-4 au plus pour un arrêt sur `tol`
(1e-5 ou 1e-6), 2.1 fois `monitor_tol` au plus (`docs/compressible.md`, § 3.6). Un calcul qui
ne s'arrête plus alors que `monitor_tol` l'arrêtait avant : vérifier s'il oscille sans
converger (efforts dans `history.csv`) ; c'est un cycle limite, pas une solution.

## 4. « Convergé », mais résultat douteux

### y⁺ trop grand pour le traitement de paroi

Avec un modèle de turbulence et `wall_treatment = "resolved"` (défaut), la première maille
doit être à y⁺ ≤ 1.5 (à son centre). Entre 3 et 10, le frottement devient trop fort (jusqu'à +20 %) et l'échange de chaleur
aussi (jusqu'à +9 %) ; au-delà de 15, trop faible (−40 à −57 % à y⁺ = 30) ; README, § 8, point 19. Mesuré sur la plaque plane SST (exemple `plaque_plane_loi_de_paroi`,
première maille à y⁺ ≈ 50) :

| Traitement de paroi | Cd (frottement) |
|---|---|
| `"wall_function"` (exemple) | 0.00551 |
| `"resolved"` | **0.00181**, affiché « Convergé » |
| référence : maillage fin, y⁺ ≈ 0.5 | 0.00579 |

Le résumé de fin de calcul le signale désormais :

```
ATTENTION : y⁺ max = 50 sur « plate » avec le traitement résolu ; 100 % du frottement vient de
mailles à y⁺ > 2.5, seuil du modèle k-ω SST (y⁺ moyen …). Frottement faux ; erreur mesurée dans un tuyau, …
```

Seuils (centre de la première maille) : 3.5 en SA, 2.5 en k-ω et SST, 3 en SST + γ, 1 en k-ε. Au-dessous, l'erreur
mesurée sur λ est d'au plus 3 % (3.5 % en SST + γ ; en k-ε, elle est déjà de +4 à +8 % à y⁺ ≤ 1 avec des couches de
taux 1.2). L'avertissement vient quand l'erreur estimée sur le frottement de toute la paroi (part du frottement au-dessus
du seuil × erreur mesurée à ce y⁺) dépasse 3 %. Un dépassement limité à quelques mailles (point d'impact, bord d'attaque)
est signalé comme local, au-delà de deux fois le seuil ; plus bas, seule la colonne `y⁺ max` le montre.

À faire : affiner la première maille (`first_height`, `[mesh.layers]`, ou `grading` des
blocs), ou passer en lois de paroi (SA, k-ω, SST seulement).

Où lire y⁺ :
- colonne `y⁺ max` du tableau des efforts ;
- colonne `yplus` de `wall_<paroi>.csv`.

Dans les exemples fournis, y⁺ max vaut au plus 1.8 en traitement résolu (4.9 sur la plaque et 3.8 dans le
trou pour `trou_radial_tournant_3d`, maillage léger : 29 % du frottement de la plaque vient de mailles à y⁺ > 2.5, erreur estimée
sous 3 %, pas d'avertissement), et 143 avec lois de paroi.

### « Turbulence éteinte »

```
ATTENTION : turbulence éteinte : ν_t / ν ≤ 0.02 dans tout le domaine, le résultat est celui
d'un écoulement laminaire malgré le modèle de turbulence. Normal à petit nombre de Reynolds …
```

Le modèle de turbulence est actif, mais la viscosité turbulente reste partout inférieure à la
viscosité du fluide : le calcul a donné un écoulement **laminaire**. C'est normal si le Reynolds
est bas. Sinon le frottement est faux : plaque plane, Re = 5e6, k-ε, 960 mailles : C_d = 0.0008
au lieu de 0.0058, « Convergé » (cas corrigé le 23 décembre 2026 ; il partait d'un champ peu
turbulent). Avec k-ε, la couche limite peut aussi rester laminaire sur une partie seulement de la
paroi, sans message : voir README, § 8, point 5.

À faire : vérifier `nu` et les unités (Reynolds = vitesse × longueur / `nu`) ; augmenter la
turbulence d'entrée (`[turbulence] intensity = 0.01`, `viscosity_ratio = 50`) ; préférer SA ou
SST à k-ε. Le rapport maximal est dans `summary.json`, clé `nut_ratio_max`. Pas de message pour
`sst_gamma` : un écoulement laminaire y est un résultat normal.

### Écoulement réellement instationnaire calculé en stationnaire

Mesuré sur le cylindre à Re = 100 : exemple `cylindre_re100_urans`, relancé avec
`mode = "steady"`.

| Calcul | Cd | Cl |
|---|---|---|
| stationnaire | 1.104, « Convergé » en 127 itérations | ≈ 0 |
| références instationnaires (lâcher de tourbillons) | 1.33 à 1.35 en moyenne | oscille, amplitude ≈ 0.33 |

Le calcul stationnaire a trouvé la solution symétrique. Elle existe mathématiquement, mais
l'écoulement réel ne la suit pas : Cd est 17 % trop bas, sans aucun signal.

Derrière un obstacle non profilé (cylindre, plaque en travers, marche), le lâcher de
tourbillons apparaît en 2D vers Re ≈ 47 pour un cylindre (valeur de la littérature).
Au-delà, calculer en `mode = "transient"`.

### Bonnes pratiques générales (non mesurées ici)

Ce sont des règles usuelles en CFD, valables pour tout logiciel :
- **Indépendance au maillage** : refaire le calcul sur un maillage environ 2 fois plus fin
  dans chaque direction. Si Cd ou Cl change encore beaucoup, le premier maillage était trop
  grossier.
- **Taille du domaine** : les frontières d'entrée, de sortie et de champ lointain doivent
  être loin de l'obstacle, sinon elles le « sentent ». Corps isolé en 2D (`farfield` tout autour) :
  corrigé automatiquement, 15 à 30 longueurs suffisent (README § 8, point 6b). Entrée, sortie et
  parois ou symétries latérales : pas de correction, elles serrent l'écoulement comme les parois
  d'une soufflerie.
- **Nombre de Reynolds** : vérifier Re = U L / ν. Le résumé l'affiche :
  `ν = 0.01 m²/s, U = 1, L = 1 → Re = U L / ν = 100`. Une erreur d'unité sur ν change tout.

## 5. Calcul trop long ou trop gros

- **Ordre de grandeur** : ~15 µs par cellule et par itération, ce qui donne ~15 s par
  itération pour 1 million de cellules. Ce chiffre est variable selon la machine.
  L'avertissement apparaît au-delà de 500 000 cellules.
- **3D** : ~8.5 à 14 s par itération et ~3 Go pour 10⁶ hexaèdres en laminaire (SST : ~40 %
  de plus), ~1 à 2 min de préparation (maillage, distance à la paroi). Avertissement au-delà
  de 500 000 cellules (README § 7).
- **Algorithme couplé** : voir § 3. La mémoire mesurée va de 0.3 Go (16 000 cellules) à
  1.65 Go (160 000 cellules).
- **Démarrage multigrille** (`fmg_levels`) : le calcul part d'une solution obtenue sur des
  maillages plus grossiers.
- **Plusieurs cœurs** :
  - les points d'un balayage ou d'une polaire se calculent en parallèle (`-j 4`, ou « jobs »
    dans l'interface) ;
  - un calcul seul utilise un cœur (bibliothèque BLAS limitée à un fil : deux calculs
    lancés en même temps ne se gênent plus). Les noyaux Numba (`numba = true`) gagnent
    ~10 % ; le multi-fil était plus lent sur la machine de test (README).
- **Arrêter puis reprendre** : le calcul est sauvegardé (`checkpoint.npz`) toutes les 5
  minutes, à la fin et à l'arrêt demandé : bouton « Arrêter » de l'interface, ou **un**
  Ctrl-C en ligne de commande (l'itération en cours se termine, puis tous les fichiers
  sont écrits : checkpoint, résumé, champs, historique ; code de sortie 130). Un second
  Ctrl-C arrête tout de suite, sans rien écrire. Un balayage ou une polaire arrêtés par
  Ctrl-C écrivent le tableau des points déjà calculés. On poursuit avec `--continue` ou
  « Continuer le calcul précédent » : même résultat, au bit près, qu'un calcul sans
  interruption (sur le même maillage, avec les mêmes réglages).

## 6. Signaler un défaut

En ligne de commande, `microrans --debug …` affiche la trace Python complète. Pour signaler
un défaut, joindre :
- le fichier de cas ;
- la commande lancée ;
- le message obtenu.
