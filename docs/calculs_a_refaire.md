# Résultats antérieurs : lesquels refaire ?

Une correction du code peut rendre faux un résultat déjà calculé. Ce tableau dit lesquels, et de
combien ils étaient faux dans les cas mesurés. Il part du 14 octobre 2026.

**Quelle révision a produit un résultat ?**

- `summary.json` commence par `"microrans": "0.2.0 révision C57"` ; `microrans --version` et
  « À propos » donnent la révision du programme installé.
- Pas de ligne `microrans` dans le fichier : résultat d'avant C57 (23 décembre 2026). Se fier alors à
  la date du téléchargement du programme.

**Lecture** : un résultat est concerné si sa révision est **plus petite** que celle de la ligne et si
le calcul correspond à la deuxième colonne. L'écart donné est celui du cas mesuré ; il ne borne pas les
autres cas. Détail de chaque ligne : [`audit_utilisateur.md`](audit_utilisateur.md).

## Résultats faux : à refaire

| Révision | Publiée le | Calculs concernés | Écart mesuré avant correction |
|---|---|---|---|
| C71 | 29/12/2026 | **k-ω, SST et transition calculés avec C66 (28/12/2026) sur des triangles ou des prismes aplatis, hybride compris**, 2D et 3D, parois résolues. Pas les rectangles ni les hexaèdres : inchangés | Frottement trop fort, « convergé » : demi-canal, triangles allongés de 20 fois, débit −26 % (k-ω), −23 % (SST) ; de 5 fois : −15 et −9 à −11 % ; triangles seulement au-dessus de y⁺ = 30 : −7 à −8 % et −6 à −7 %. Prismes 3D, même canal : −23 et −18 % (non convergés) |
| C71 | 29/12/2026 | **Canal 1D (`microrans rans`, `urans`), k-ω, SST et `sst_gamma`** ; les autres modèles seulement si y₁⁺ > 1 | Débit trop grand : +0.6 % à y₁⁺ = 0.2 (défaut), +1.4 % à 0.5, +2.1 % à 0.8, +3.0 % à 1.4 (Re_τ = 395). Canal pulsé, k-ω : débit moyen +0.7 %, frottement oscillant −0.9 % |
| C70 | 29/12/2026 | **Aucun résultat convergé n'est faux.** Calculs stationnaires incompressibles finis « NON convergé » parce que les résidus tournaient en rond (3D turbulent fin, forte rotation) : à relancer, sans `relax_U`, `relax_p` ni `relax_turb` dans le fichier | trou tournant, 145 536 mailles : résidu bloqué à 5e-3, maintenant convergé |
| C69 | 28/12/2026 | **k-ε (Launder-Sharma), 2D, 3D et 1D** (toujours résolu jusqu'à la paroi). `[physics.model_options] compact_terms = false` rend l'ancien calcul | Frottement trop fort autour d'un profil et sur plaque : NACA 0012 à 4°, C_d +14, +9, +7 et +4 % à 48, 64, 96 et 128 mailles sur le profil ; plaque plane, C_d +7 % à 960 mailles, +0.8 % à 3 840. Tuyau : λ +1.8 % (48 mailles dans le rayon, y⁺ = 0.25), +6 % (24 mailles, y⁺ = 1). 1D : débit 0.14 % trop faible par défaut |
| C67 | 29/12/2026 (intégrée après C69) | **Température en turbulent** (SA, k-ω, SST, transition), parois résolues, `[energy] Pr_t` absent du fichier. k-ε, laminaire et scalaires passifs : non concernés. **Un cas enregistré par l'interface contient `Pr_t = 0.85` : il garde l'ancien calcul** ; choisir « Automatique » dans la page Physique, ou effacer la ligne | Flux de chaleur 5 à 8 % plus fort qu'aujourd'hui en tuyau et canal droits (Pr = 0.7 à 4), et trop fort, sauf SA à Pr > 1.5, où l'ancien était meilleur ; métal liquide (Pr = 0.025), +27 à +32 %, dont le réglage par défaut n'enlève que la moitié (`Pr_t = "kays"`). Lois de paroi : au plus 1.3 %. Exemple `trou_radial_tournant_3d` : chaleur −5.6 %, sans mesure pour trancher. Conduite carrée et canal tournant : l'ancien réglage était meilleur. Ancien calcul : `Pr_t = 0.85`. Détail : [`chaleur_turbulente.md`](chaleur_turbulente.md) |
| C66 | 28/12/2026 | **k-ω, SST et transition (`sst_gamma`), 2D et 3D, parois résolues** (y⁺ de 0.2 à 3). Aussi, moins touchés : SA à y⁺ > 2, k-ε, k-ω et SST avec lois de paroi. Solveur 1D : ligne C71 | Frottement et chaleur trop faibles. Tuyau SST, y⁺ de la première maille = 0.35 / 0.7 / 1.4 : λ −5 / −8 / −11 %, Nusselt −2.4 / −3.7 / −5.4 %. NACA 0012 à 4°, y⁺ ≈ 1 : C_d −5.5 % (SST), −8 % (k-ω), +1.4 % (k-ε), −0.3 % (SA). Plaque plane SST : C_d −4.7 %. Exemple `trou_radial_tournant_3d` : chaleur −7 % |
| C64 et C65 | 26/12/2026 | **Repère tournant** (`[rotation]`), calculé avec C63 (canal, conduite) ou C63 et C64 (2D sur triangles) | C63 : fausse force de 6.6 % de la force motrice le long d'un canal turbulent. C64, triangles : vitesse 0.5 % fausse à Ω L / U = 1, 5 % à 10, 50 % à 100 (h = 0.1) ; conduite ronde 3D laminaire : débit moins de 0.4 % |
| C63 | 26/12/2026 | **Instationnaire incompressible explicite (RK1 à RK4, AB2, ou `time_scheme = "auto"` quand le résumé indique RK3)** avec flottabilité (`beta`), rotation propre et paroi latérale tournante, milieu poreux incliné, ou force imposée normale à une paroi. Schémas implicites et stationnaire : non concernés | Convection naturelle Ra = 1e4 : vitesse 31 %, flux de chaleur +5.6 à +31 % ; cylindre à paroi latérale tournante : vitesse méridienne × 38 ; poreux à 45° : 2 % |
| C62 | 26/12/2026 | **Compressible à faible Mach** (moins de ≈ 0.3) sur un corps ; compressible visqueux avec un champ lointain (`farfield`) proche | NACA 0012, Re = 1 000, 4°, 96 mailles : C_l +24 % à M = 0.05, +18 % à 0.1, +9 % à 0.3 ; cylindre Re = 20 : C_d +4 % à M = 0.05, et +3.6 % pour un domaine de 20 diamètres au lieu de 80 (M = 0.1). Transsonique (M = 0.8) : moins de 0.4 % |
| C61 | 23/12/2026 | **Instationnaire incompressible en Euler, BDF2 ou Crank-Nicolson** (`auto` compris, sauf s'il a pris RK3), calculé avec **C55 à C60**. Plus ancien : maille fine de paroi et grand pas de temps. RK1 à RK4, AB2, stationnaire et compressible : non concernés | C55 à C60 : cylindre Re = 20, C_d 29.9 (Δt = 0.05) et 11.8 (0.5) au lieu de 2.01 ; sphère 0.684 au lieu de 1.088 ; tuyau SST +21 % ; souvent divergence. Exemple `cylindre_re100_urans` (96 × 64, Δt = 0.05) : juste. Avant C55 : cylindre Re = 20, +1.4 % (Δt = 0.05), +16 % (0.5), +33 % (2) ; NACA 0012 (SA) : divergence |
| C60 | 23/12/2026 | **Profil lu dans un fichier** (`.dat`, `.txt`, `.csv`) | En O ou en C, NACA 0012 à 128 mailles sur le profil : C_d +14 à +23 % à 4°, **1.8 à 2.4 fois trop grand à 10°**, C_l −10 à −17 % à 10° ; NACA 2412 à 4° : C_d +16 %. **En hybride**, seulement si le fichier a peu de points : C_d +51 % à 10° avec 60 points, +0.2 % avec 160 |
| C59 | 23/12/2026 | Corps isolé en 2D (profil, cylindre), domaine de moins de ≈ 300 longueurs | NACA 0012, R = 30 cordes : C_d +3.9 % à 4°, +15 % à 10° et 14° ; C_l −1.6 % à 4°. Cylindre Re = 20, R = 40 : C_d +1.6 %. Compressible sans `vortex` : C_l −4.6 % (M = 0.8, R = 30) |
| C58 | 23/12/2026 | k-ε autour d'un profil | la solution dépendait du départ : NACA 0012, C_d de 0.0107 à 0.0154 à 64 mailles, 0.0226 au lieu de 0.0179 à 48 ; divergence à 192 mailles, avec SIMPLEC et en maillage en C. Plaque plane : inchangé. k-ω et SST : mêmes solutions, départ plus sûr |
| C56 | 23/12/2026 | k-ω, SST, k-ε sur maillage non orthogonal, calculés avec C40 à C54 | précision d'ordre 0.2 à 0.3 au lieu de 2, convergence bloquée (solution manufacturée) ; efforts du NACA 0012 inchangés à 4 chiffres |
| C54 | 23/12/2026 | Instationnaire incompressible, surtout sur maillage grossier | régime établi décalé de 0.9 à 5 % sur 12² à 16² mailles ; cylindre Re = 100 (6 144 mailles) : moins de 0.1 % sur C_d en BDF2 |
| C53 | 23/12/2026 | Compressible : flux de chaleur affiché sur une paroi **mobile** | 3.2 à 9.1 kW/m² affichés au lieu de 0 (couvercle adiabatique à 104 m/s) |
| C52 | 23/12/2026 | Compressible stationnaire en domaine **fermé** | masse +0.06 à +0.17 % |
| C50 | 23/12/2026 | Lignes de maillage en biais sur une frontière (parallélogrammes, multi-blocs courbé) ; flux de chaleur affiché sur triangles | vitesse : 2.6e-3 au lieu de 1.4e-4 (canal à 45°, 64 mailles) ; flux total +9 à +12 % |
| C49 | 23/12/2026 | Compressible visqueux, flux de Roe : bilan des frontières | C_d 0.3 % trop fort (plaque plane laminaire, 3 840 mailles) |
| C47 | 23/12/2026 | Température ou scalaires avec **lois de paroi** | flux de chaleur 3.5 fois trop faible (plaque plane, y⁺ ≈ 95) |
| C46 | 23/12/2026 | Rotation propre (`swirl`) avec un fluide non newtonien | couple faux d'un facteur 480 (n = 0.5) et 100 (n = 1.5) |
| C45 | 23/12/2026 | Couple, C_m et frottement d'une paroi en rotation, incompressible | −36 % sur le couple (Taylor-Couette) |
| C43 | 23/12/2026 | Compressible : `[flow] velocity`, ou `farfield` avec `p`, `T`, `U` | C_d négatif ou axes décalés de l'incidence (NACA 0012, M = 0.5) ; `mach` + `angle_of_attack` : non concerné |
| C40 | 23/12/2026 | k-ω et k-ε autour d'un profil | divergence le plus souvent |
| C39 | 23/12/2026 | k-ε | couche limite restée laminaire sans message : C_d 0.0008 au lieu de 0.0066 (plaque plane, Re = 5·10⁶) |
| C37 | 23/12/2026 | **Triangles et hybride**, prismes compris | C_d jusqu'à +7 %, écart qui **augmente** en raffinant (cylindre Re = 40) ; +2 % à Re = 20 |
| C36 | 23/12/2026 | **Profils en maillage en O**, et hybrides | C_l +16 % à Re = 100 ; à Re = 10⁶, C_l +1.7 % et C_d +2.8 % ; M = 0.8 : C_l −5.6 % |
| C35 | 22/12/2026 | Géométrie placée loin de l'origine | aires et centres des cellules faux (domaine de 1 m à (1000, 6500), mailles de 0.02) |
| C33 | 22/12/2026 | **Hybride autour d'un petit corps** dans un grand domaine | C_d +49 % (NACA 2412, domaine de 200 cordes) |
| C31 | 22/12/2026 | Calcul repris avec `--continue` et annoncé « convergé » | arrêt trop tôt, efforts pas stabilisés |
| C30 | 22/12/2026 | Compressible annoncé « convergé » | C_d jusqu'à 2.1 % à `tol = 1e-5` ; C_l −11 à −12 % avec `monitor_tol` en RK3 ou `first_order_iter` long |
| C27 | 22/12/2026 | Maillage en C avec SIMPLEC | C_d à 0.8 % de sa valeur finale |
| C25 | 17/10/2026 | Stationnaire arrêté sur `tol` | C_d jusqu'à 1.9 % (polaire NACA 0012 à `tol = 1e-5`) |
| C24 | 14/10/2026 | SIMPLE / SIMPLEC en stationnaire | NACA 0012 : C_d faux de 0.9 %, C_l de 0.24 % ; cavités : 0.14 à 0.21 % ; convection naturelle : 0.03 % ; 14 autres exemples : 0.014 % au plus |

## Résultats justes, mais moins précis qu'aujourd'hui

À refaire seulement pour comparer avec un calcul récent, ou si le maillage était grossier : à maillage
fin, l'ancienne et la nouvelle version tendent vers la même valeur.

| Révision | Publiée le | Calculs concernés | Effet mesuré |
|---|---|---|---|
| C60 | 23/12/2026 | Profil `naca` en maillage en O ou en C | NACA 0012 à 128 mailles : C_d −0.4 % à 4° ; à 10°, −4 % en O, +5 % en C. Pas constant, comme avant pour un fichier : `[mesh] surface_points = "uniform"` |
| C55 | 23/12/2026 | Tout l'incompressible | NACA 0012 : C_d −2 % à 128 mailles sur le profil, −0.3 % à 256 ; autres cas : README, § 6. Anciens réglages : `convection_U = "linearUpwind"`, `convection_T = "linearUpwind"`, `rhie_chow = 1`, `wall_order = 1` |
| C29 | 22/12/2026 | Axisymétrique | C_d de la sphère à Re = 100 : erreur divisée par 5 (1 024 mailles : +1.4 → +0.27 %) |
