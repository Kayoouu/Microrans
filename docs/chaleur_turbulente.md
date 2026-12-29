# Chaleur en écoulement turbulent : le nombre de Prandtl turbulent

Réglage : `[energy] Pr_t` (page Physique de l'interface). Mesures du 28 décembre 2026 (révision C67), sans rotation.

## 1. En bref

La turbulence transporte la chaleur avec une diffusivité α_t = ν_t / Pr_t. Jusqu'à C66, Pr_t valait 0.85 partout, et **le flux de chaleur
était trop fort de 5 à 10 % dans les tuyaux et les canaux** (SA, k-ω, SST ; air et eau tiède), de 25 à 30 % dans les métaux liquides,
même quand le frottement était juste. Une partie venait de Pr_t : contre une paroi lisse, les simulations directes (DNS) donnent
Pr_t ≈ 1.2, et 0.85 seulement au-delà de y⁺ ≈ 50.

**Le nouveau défaut est meilleur en tuyau et en canal droits** (SST, Pr de 0.3 à 1.5 : +3 % des DNS en moyenne au lieu de +10 %), **moins bon en conduite carrée** (SST :
−6 à −7 % au lieu de 0 à +1 %, § 4), **en canal tournant** (§ 6) **et avec SA à Pr > 1.5** (§ 3). Pour encadrer un résultat : refaire le calcul avec `Pr_t = 0.85` ;
l'écart entre les deux est de 5 à 8 % à Pr ≈ 1.

| `Pr_t` | Valeur | Quand |
|---|---|---|
| absent (défaut) | `"kays-crawford"` avec SA, k-ω, SST et transition ; 0.85 avec k-ε | air, eau, huiles |
| `"kays-crawford"` | de 1.7 contre la paroi à 0.85 au loin | |
| `"kays"` | 0.85 + 0.7 α/ν_t | **métaux liquides (Pr < 0.1)** : à choisir soi-même, un avertissement le rappelle |
| un nombre, par exemple `0.85` | cette valeur partout | retrouver, au bit près, un résultat d'avant C67 |

Les mêmes noms sont acceptés pour les scalaires passifs (`[scalars.<nom>] Sc_t`) ; leur défaut reste 0.7, qui n'a pas été réexaminé.

## 2. Les formules et leurs sources

Avec Pe_t = ν_t/α, évaluées sur chaque face et dans chaque maille, à partir de ν_t seulement :

- **Kays et Crawford** (1993) : 1/Pr_t = 1/(2P) + C Pe_t/√P − (C Pe_t)² [1 − exp(−1/(C Pe_t √P))], C = 0.3, P = 0.85. Lue dans
  Yoder, [NASA 20160010069](https://ntrs.nasa.gov/citations/20160010069) (éq. 5), qui la trouve la plus proche des mesures parmi cinq
  modèles, et dans [arXiv 2203.07878](https://arxiv.org/abs/2203.07878) (éq. 5.9, avec P = 0.84). Le livre d'origine n'a pas été lu.
- **Kays** (1994) : Pr_t = 0.85 + 0.7/Pe_t. Lue dans [arXiv 2607.22246](https://arxiv.org/abs/2607.22246) (éq. 24), qui la recommande avec
  SST pour Pr ≤ 0.025.

Aucune constante n'a été ajustée ici. Essayées et écartées, sur les mêmes données : 0.90 partout (aussi bon à Pr ≈ 1 avec le ν_t des DNS, mais
+22 % aux petits Pr), Cebeci (−6 % à Pr ≈ 1), Wassel-Catton (+43 % à Pr > 1.5), Weigand (proche, mais demande un nombre de Reynolds
global, inconnu dans un cas quelconque).

## 3. Écart aux DNS, tuyau et canal

Écart moyen au Nusselt publié ; entre parenthèses, écart quadratique. 60 valeurs de six articles (liste au § 7) (Re_b = 8 800 à 63 000, Pr = 0.006 à 20,
quatre façons de chauffer). Température intégrée en 1D sur les profils du code 2D (96 mailles par rayon, y⁺ = 0.1) ; le code 2D redonne les
mêmes Nusselt à 0.1 % près sur les 72 cas refaits, et le flux de paroi équilibre la source à 2e-5 près.

| ν_t de | Pr_t | Pr < 0.06 | 0.06 à 0.3 | 0.3 à 1.5 | > 1.5 |
|---|---|---:|---:|---:|---:|
| DNS | 0.85 | +24 (25) | +10 (11) | +5.1 (5.4) | +6.4 (6.6) |
| | Kays-Crawford | +10 (10) | +0.7 (2.5) | −1.6 (2.5) | −0.2 (1.4) |
| | Kays | **+0.7 (2.0)** | −4.4 (4.7) | −5.6 (6.0) | −4.4 (4.6) |
| SST | 0.85 | +31 (31) | +14 (15) | +9.9 (10.8) | +9.2 (9.7) |
| | Kays-Crawford | +16 (17) | +3.2 (5.1) | **+2.7 (5.4)** | **+3.4 (4.3)** |
| | Kays | **+6.5 (8.4)** | −2.3 (4.4) | −1.3 (5.1) | −0.3 (2.7) |
| k-ω | 0.85 | +27 (28) | +11 (12) | +6.7 (7.5) | +5.3 (6.4) |
| | Kays-Crawford | +13 (13) | +0.4 (3.4) | **−0.1 (3.6)** | **−0.2 (3.1)** |
| | Kays | **+3.6 (5.3)** | −5.0 (5.8) | −3.9 (5.4) | −3.7 (4.8) |
| SA | 0.85 | +30 (30) | +17 (18) | +7.1 (7.6) | **−2.0 (5.9)** |
| | Kays-Crawford | +14 (15) | +7.1 (7.6) | **+1.0 (3.3)** | −7.4 (9.2) |
| | Kays | **+5.2 (6.1)** | +2.0 (2.8) | −2.6 (4.2) | −11 (12) |
| k-ε | 0.85 | +25 (26) | +8.3 (9.8) | **−2.4 (4.1)** | **−11 (13)** |
| | Kays-Crawford | +11 (11) | −1.3 (3.8) | −8.1 (8.8) | −16 (17) |
| | Kays | **+1.8 (4.0)** | −6.3 (6.9) | −11 (12) | −18 (19) |

Ce que ce tableau montre :

- **L'excès de SST avait deux causes à peu près égales.** Avec le ν_t exact des DNS, 0.85 laisse déjà +5 % : c'est la part de Pr_t. Le reste vient de
  SST : frottement 1 à 3 % trop fort, et ν_t au centre du canal jusqu'à 1.9 fois trop grand. Cette part-là n'est pas corrigée : quand la chaleur
  traverse le canal d'une paroi à l'autre, il reste +9 à +15 % (avant : +16 à +21 %).
- **k-ε garde 0.85.** Son ν_t est trop petit près de la paroi ; la bonne valeur de Pr_t y ajoute une erreur de même signe. C'est une compensation
  d'erreurs, assumée.
- **SA et l'eau froide ou les huiles (Pr > 1.5) : moins bon qu'avant**, d'environ 5 points, pour la même raison. Prendre SST ou k-ω, ou `Pr_t = 0.85`.

## 4. Vérification sur des données qui n'ont pas servi au choix

**Tuyau, corrélation de Gnielinski** (Re = 20 000, 44 000 et 83 000 ; à Re = 44 000 elle est elle-même à −3 à +1.4 % de la DNS chauffée
comme elle, Pr = 0.5 à 16) :

| | Pr = 0.71 : 0.85 | Kays-Crawford | Pr = 7 : 0.85 | Kays-Crawford |
|---|---:|---:|---:|---:|
| SST | +9 à +10 % | **+2 à +3 %** | +9 à +11 % | **+4 à +6 %** |
| k-ω | +6 à +7 % | **−1 à 0 %** | +4 à +7 % | **−1 à +2 %** |
| SA | +8 à +10 % | **+2 à +4 %** | **−5 à −4 %** | −10 % |
| k-ε | **−1 à +3 %** | −8 à −3 % | **−15 à −12 %** | −19 à −16 % |

En canal plan, cette corrélation n'est pas une référence : prise avec le diamètre hydraulique, elle est 7 à 13 % sous les DNS à Pr = 1. L'écart
de +20 % à Re_τ = 2 000 cité jusqu'à C66 exagérait donc le défaut (il est maintenant de +13 %).

**Conduite carrée : 0.85 y était meilleur.** Pr = 1, même débit que la DNS (arXiv 2203.07878, tableau 1), écoulement secondaire supprimé dans la DNS
comme il est absent de ces modèles ; 40 × 40 mailles par quart de section, y⁺ = 0.5, convergé (1e-6). Écarts à la DNS, à Re_b = 7 000 / 12 000 / 17 800 :

| modèle | frottement (C_f) | Nusselt, 0.85 | Nusselt, Kays-Crawford |
|---|---:|---:|---:|
| SST | −0.8 / −2.3 / −2.3 % | **+0.2 / +0.3 / +0.8 %** | −7.3 / −6.8 / −6.1 % |
| k-ω | −1.3 / −3.4 / −3.8 % | **−0.5 / −1.0 / −0.9 %** | −7.7 / −7.8 / −7.5 % |
| SA | −8.9 / −7.8 / −6.4 % | **−8.8 / −6.0 / −4.1 %** | −14.9 / −11.9 / −9.9 % |
| k-ε | −13.0 / −10.2 / −7.9 % | **−13.0 / −8.3 / −5.3 %** | −18.7 / −14.0 / −11.1 % |

Indépendance au maillage non démontrée : sur 64 mailles, le calcul n'a pas convergé en 3 000 itérations.

**Cause : le frottement, pas la formule.** L'écart sur Nu divisé par l'écart sur C_f ne dépend presque plus du modèle, et il est voisin partout (Pr = 1) :

| | 0.85 | Kays-Crawford |
|---|---:|---:|
| tuyau et canal (7 cas, quatre modèles) | 0 à +7 % | −6 à 0 % |
| conduite carrée (3 cas, quatre modèles) | 0 à +3 % | −7 à −3 % |

À Pr ≈ 1, la vérité est donc **entre les deux réglages** : 0.85 donne trop de chaleur pour un frottement donné, Kays-Crawford pas assez. En tuyau et en
canal, SST surestime le frottement de 3 à 7 %, ce qui compense le manque de Kays-Crawford ; en conduite carrée il le sous-estime de 1 à 2 %, et compense
alors l'excès de 0.85. Le gain de Kays-Crawford à Pr ≈ 1 est ainsi en partie une compensation d'erreurs ; à Pr plus petit ou plus grand, il reste net avec le
ν_t des DNS (§ 3, premières lignes). Réserve sur la référence : écoulement artificiel, dont le Nusselt dépasse celui de la vraie conduite carrée
(44.5 contre 41.9 à Re_b = 12 000).

## 5. Où la formule s'applique

- Partout où ν_t transporte la chaleur : stationnaire et instationnaire, 2D, axisymétrique, 3D, faces et mailles, bilans. Pr_t ne dépend que de ν_t,
  pas de T : l'équation de la température reste linéaire, et rien n'est à garder pour une reprise.
- **Pas dans les lois de paroi** : la première maille suit la loi de Kader (1981), qui a son propre réglage. À y⁺ de 30 à 80, le défaut change
  le Nusselt de −1.3 à 0 % (canal, SST, Re_τ = 2 000).
- Pas dans le solveur compressible (laminaire), ni dans le solveur 1D (sans température).
- Le résumé du calcul (`summary.json`, clé `turbulent_prandtl`) dit ce qui a servi.

## 6. Limites

- **Repère tournant : le défaut aggrave le canal tournant**, déjà trop bas (paroi instable −23 à −60 % au lieu de −19 à −58 % ; paroi stable −21 à −31 % au lieu
  de −15 à −22 % ; SST, calcul à une dimension). La cause principale est ailleurs (C68) : ce calcul exclut les rouleaux longitudinaux. Rouleaux résolus, 0.85 reste
  plus près de la DNS : Nu* −5 à +3 % contre −10 à −4 % à 2Ωh/U = 0.15, −17 à −9 % contre −26 à −14 % à 0.45 (`repere_tournant.md`, § 3.6).
- **Trou tournant** (`trou_radial_tournant_3d`) : chaleur 10.02 au lieu de 10.61·10⁻³ K·m³/s (−5.6 %), Nu moyen 28.7 au lieu de 30.4 (côté
  bien refroidi 37.0 au lieu de 39.0, côté opposé 16.0 au lieu de 17.3), sortie à 409.9 K au lieu de 410.3 ; mêmes 322 itérations
  (mesuré avant C70, avec `linearUpwind`, et avant C72, 18 192 mailles ; l'exemple d'aujourd'hui donne 9.94 et 28.5). Aucune mesure sur cette géométrie : on ne peut pas dire lequel est le plus juste.
- **Conduit carré chauffé, contre des mesures** (NASA CR-4396, `repere_tournant.md`, § 3.18) : tournant (Ωd/V = 0.24), la paroi bien refroidie passe de +12 à
  +20 % à +4 à +11 % (+8 à +15 % avec une densité plus uniforme, Δρ/ρ = 0.07) ; la paroi opposée reste fausse (−21 à −62 %, sauf un point à +16 %). Immobile, à 4.7 / 8.5 / 12.4 diamètres de l'entrée : −9 / +8 / +3 % au lieu de
  −4 / +15 / +9 %.
- Jets, sillages, recirculations : pas testés. Loin des parois, Pr_t tend vers 0.85 (0.7 est souvent cité pour les jets ; de mémoire).
- Paroi rugueuse, propriétés variables, convection naturelle turbulente : pas testés.

## 7. Références et calculs

DNS : Pirozzoli et Modesti, arXiv 2403.17689, tableaux 2 et 3 ; Rouhi, Hultmark et Smits, 2406.10396, tableau 1 ; 2609.22621, tableau 1
(canal lisse) ; 2611.40932, tableau 1 (à Pr = 1, 5 % sous la précédente au même Re : c'est la dispersion entre DNS) ; 1609.02860, tableau 1 ;
Brethouwer, 1710.10931, figure 17 ; Pr_t des DNS près de la paroi : 2611.14276, éq. 5.7 ; conduite carrée : 2203.07878, tableau 1.

Reproduire (tuyau, canal, conduite carrée ; quatre modèles) :
`PYTHONPATH=. python tools/validation/chaleur_turbulente.py`. Le tableau du § 3 vient d'intégrations 1D qui ne sont pas dans le dépôt ; cet
outil en refait la partie Pirozzoli et Modesti avec le code 2D complet.
