# Journal des lots (le plus récent en haut)

Détail des chiffres : README (§ 6 validation, § 7 performances, § 8 limites) et messages de
commit. Ce journal sert à retrouver ce qui a été fait, pourquoi, et ce qui a été constaté.

## 2026-12-29 — C73 : départ au repos ; U24 : assistant intégré à l'interface

- Accord de l'utilisateur (« jsp c'est quoi un assistant de mise en données mais vas y »). Prototype du 22 décembre relu règle par règle : sept règles
  périmées (y⁺ visé, champ lointain, seuils, « repasser en linearUpwind », numéros de pages…). Ajoutés : trou et chambre, repère tournant, études 3D avec
  perte de charge et chaleur. Durées et y⁺ prévus : exemple du trou 3.80 / 1.66 (calculés), prévus à 5 % près.
- **Constat faux écrit puis retiré avant publication** : « l'hybride diverge autour d'un profil ». Mon cas d'essai n'avait pas `[initial] U`, que tous les exemples
  ont. Fausses pistes, dans l'ordre : bord de fuite (matrice de correction du gradient amplifiée 20 fois, vrai mais sans effet), limitation de la correction (sept
  variantes, toutes divergent), termes de bord. **Trouvé en imprimant, par itération, la maille où |U| est maximal** : un coin du domaine, |U| = 100 dès la 1re.
- C73 : parti du repos, la 1re itération est presque indéterminée loin du corps. Départ par défaut en stationnaire : vitesse du champ lointain
  (`case.start_velocity`). NACA 2412 hybride 19 152 : 97 it, C_d 0.01035 (O : 0.01035), C_l 0.5446 (0.5413) ; 0012 : 0.01143 / 0.4310 (0.01145 / 0.4305).
  Maillage en O depuis le repos : converge quand même, mêmes valeurs.
- Tutoriel : neuf chiffres d'avant C55 remesurés (cavité 17 it et pas 351…). Figures de l'interface : `figure.dpi` fixé à 100 (un matplotlibrc à 200 rendait les textes énormes).

## 2026-12-29 — C72 : perte de charge du trou, mailles de la chambre

- Une direction à la fois en axisymétrique : ce qui compte est le rapport entre mailles voisines. Chambre 1.70 selon le rayon +1.6 %, selon l'axe +2.3 % ; trou
  selon le rayon 1.76 : −4.4 % et chaleur −5 %. Avertissement au-delà de 1.4 (`hole_ratios`, `_hole_warning`).
- 3D : 9 maillages essayés, avec et sans rotation. Retenu : 6 / 10 / 36 / 16 / 20, 23 136 mailles (+27 %). Sans rotation 135.8 → 134.0 (limite ≈ 130).
- 1.5 fois plus fin : ancien 133.8 / 231.4 (57 216), nouveau, en rotation, 231.2 (71 424). **En rotation l'ancien exemple tombait
  juste (231.2) par compensation** ; le nouveau est à −0.6 % (229.7). Aucun gain en rotation, gain sans rotation : 4.5 → 3 %. Retenu pour l'erreur la plus grande des deux.

## 2026-12-29 — C68 : chaleur en rotation (agent `rotation`, relu et intégré)

- La chaleur trop faible du canal tournant (−19 à −60 % côté instable) vient surtout du calcul en y seul, qui exclut les rouleaux longitudinaux de la DNS.
  Section (x, y), SST corrigé : −10 % (défaut) ou −5 % (0.85) à 2Ωh/U = 0.15, −14 ou −9 % à 0.45, encore −38 à −55 % ou −34 à −53 % à 0.65.
- Pr_t = 0.85 plus près de la DNS dans les neuf comparaisons. **Défaut gardé (décision de l'agent principal)** : sans rotation Kays-Crawford est meilleur, et en
  rotation la NASA (conduit fermé, plus proche du trou) dit l'inverse sur la paroi bien refroidie ; changer de formule avec `[rotation]` serait un réglage
  sur un seul cas. À dire à l'utilisateur : encadrer avec `Pr_t = 0.85`.
- EARSM (Wallin-Johansson) : écarté, frottement +10 à +14 % à 0.45 (SST +2 à +5 %). Correction de Hellsten : écartée.
- Option `buoyancy_production` (G_k, SST) : convection naturelle Ra 2e7, Nu −21 → −18 % ; NASA non convergé, aucune conclusion. Éteinte par défaut.
- Paroi opposée NASA : toujours fausse ; la mesure monte avec Δρ/ρ au premier point, le calcul descend.
- Contrôle d'ensemble, code réuni (0988fc5), conduit NASA, Ωd/V 0.24, `relax_p = 1`, ≈ 30 min chacun à trois en parallèle : 0.13, 1 500 it, mêmes Nu qu'à 500
  (opposée 0.33 / 0.34 / 0.42) ; 0.07, convergé en 1 132 it (opposée 0.83 / 0.15 / 0.23, bien refroidie +8 à +15 %) ; 0.13 avec G_k, opposée 0.51 / 0.35 / 0.44.
  L'erreur vient du modèle ou du coude ignoré, pas de la convergence. **Remplace « aucune conclusion » ci-dessus pour G_k** : effet utile sur un point sur trois.
- Durées du trou, machine libre, au bout : 259 s, 1 169 s, 5 194 s (f = 1, 1.5, 2 ; 321, 444, 822 it). C67 à C71 : +1 % au profileur ; A / B 47 et 54 s contre 55 et 56 s.

## 2026-12-29 — C71 : canal 1D, seuils y⁺, triangles aplatis (agent `un_d`, relu et intégré)

- **Régression de C66 (poussée le 28)** : la borne de |∇g| (plus forte pente vers une voisine) effaçait 3Γ|∇g|²/g sur les triangles aplatis, dont aucune
  voisine n'est dans la direction du gradient : débit −26 % (k-ω), −23 % (SST), « convergé », et raffiner n'y changeait rien. `FVM.descent` divise la
  pente par le cosinus de l'angle ; rectangles et hexaèdres inchangés. Reste −3.7 / −1.6 % au plus fin.
- 1D : g = 1/√ω pour les dix schémas en temps, ν_t aux faces en puissance de y : débit −0.1 / −0.3 % à y₁⁺ 0.2 / 0.8 (avant +0.6 / +2.1 %).
- Avertissement de première maille : un seuil par modèle, pesé par le frottement (`report.yplus_warning`, table `YPLUS`).
- Gradient d'ordre 1 au bord et sur triangles : une production d'ordre 2 éloigne le débit de la limite dans 24 cas sur 27 : laissé.
- **Contrôles ajoutés à la relecture** : (1) colonne k-ε de la table refaite après C69 : y⁺ 3, λ +13 à +19 % (avant C69 : +22 à +35 %) ; (2) le script
  de mesure construisait `Solver2D` sans `start_solver` : k-ε depuis un champ uniforme, turbulence éteinte dès y⁺ 2.5 (λ −46 à −94 %), depuis C69 (terme E compact ;
  le borner à 1.5 fois l'ancien ne suffit pas). Une solution turbulente existe et le départ SST des fichiers de cas la trouve toujours (18 cas, y⁺ 0.2 à 15) :
  documenté, pas corrigé en Python direct ; (3) prismes aplatis 3D : débit −18 % (SST) et −23 % (k-ω) → −1 et −5.5 % ; (4) SST + γ sur triangles aplatis : débit
  +42 %, non convergé, avant comme après.

## 2026-12-29 — C70 : convergence sans réglage caché (agent `robustesse`, relu et intégré)

- Trou tournant à 145 536 mailles : résidu bloqué à 5e-3 avec les défauts, il fallait savoir donner `relax_U = 0.8`. `_watch_cycle`
  (`fv2d/solver.py`) : sur 50 itérations, résidu qui baisse de moins de 20 % et vitesse revenue près du départ (déplacement < 0.3 × chemin
  parcouru) → (1 − α)/α doublé pour `relax_U` et `relax_turb` **automatiques** seulement, trois fois au plus. Reprise : valeurs gardées.
- Preuve : 797 it, 55 min, tous défauts (historique relu : la baisse est à l'it 201, puis descente régulière). Avec l'ordre 2 pour k et ω : 5e-6
  à 700 it, arrêté là, **pas déclaré convergé**. Moins bon : ≈ 425 it avec `relax_U = 0.8` donné dès le départ.
- Contrôle ajouté à la relecture : cylindre laminaire Re 100 stationnaire, identique (167 it SIMPLEC, 46 couplé, mêmes efforts, 0 baisse) ;
  Re 1 000 à 7° (pas de solution stationnaire stable trouvée) : « NON convergé » avant et après, efforts de la dernière itération sans valeur dans les deux cas.
- Exemple du trou au schéma par défaut (`kappa`, `relax_p = 1`) : 321 it, perte 235.0 → 231.2, chaleur 10.02 → 9.92, Nu 28.7 → 28.4.
- Rejeté : `convection_turb` d'ordre 2 par défaut (k-ε diverge sur le NACA en O et en C, SST en C ne converge pas en 3 000 it).
- Pas prouvé : mécanisme de l'oscillation ; seuils choisis sur peu de cas ; l'ancien code aurait peut-être fini par converger (jamais mené au bout).

## 2026-12-29 — C67 : Prandtl turbulent variable (agent `prandtl`, relu et intégré après C69)

- Pr_t = 0.85 partout → formule de Kays et Crawford (`fv2d/turbulent_prandtl.py`), sauf k-ε. `"kays"` pour les métaux liquides. Détail et
  sources : `docs/chaleur_turbulente.md`. 60 valeurs de DNS, SST : +9.9 → +2.7 % (Pr 0.3 à 1.5), +9.2 → +3.4 % (Pr > 1.5).
- **Décision du défaut (agent principal)** : gardé malgré la conduite carrée (0 à +1 → −6 à −7 %) et le canal tournant (pire partout), parce
  qu'avec le ν_t exact des DNS il est à −1.6 % (0.85 : +5.1 %), et que le trou de l'utilisateur est un tuyau. À Pr ≈ 1 une partie du gain vient
  de l'excès de frottement de SST. Encadrer : refaire avec `Pr_t = 0.85` (5 à 8 % d'écart). À revoir après C68.
- Trou tournant : chaleur −5.6 %, Nu 30.4 → 28.7, mêmes 322 it. NASA, paroi bien refroidie : +12 à +20 → +4 à +11 % ; opposée toujours fausse.
- Révision : reste « C69 » (intégré après) ; seule l'ambiguïté du commit 62444fa, quelques heures. C70 porte la révision C70.
- Pas montré : indépendance au maillage de la conduite carrée (64 mailles, non convergé).

## 2026-12-29 — C69 : k-ε près des parois (agent `keps`, relu et intégré)

- Cause : k ∝ y² ; ∇·(ν∇k) et D = 2ν|∇√k|² discrétisés à part ne se compensent pas (k de la 1re maille à 76 % puis 57 % de l'exact en
  raffinant). Remède : 2√k ∇·(ν∇√k) (`FVM.root_diffusion`, 1D : `numerics._coefficients`). Terme E : pente entre centres voisins aux
  faces en vis-à-vis (`gradient.has_opposite`) ; triangles et tétraèdres inchangés (cette pente n'y converge pas).
- Référence : `tools/validation/ke_reference.py` (équations du modèle, solve_bvp) : λ −7.48 % de Prandtl à Re_τ 550. **Le modèle est
  faible, plus le code** : débit à −1.52/−0.45/−0.12/−0.03 % de l'exact (48 à 384 mailles), avant −2.38/−0.62/−0.11/0 par compensation.
- NACA k-ε : autant de solutions que de départs (C_d 0.0118/0.0104/0.0084, toutes convergées) : S10 (c) clos, limite du modèle (Rumsey 2006).
- Moins bon : itérations +6 à +135 % selon le cas ; maillage en C à 96 mailles : 1e-6 plus atteint en 1 500 it (avant 299), efforts stables.
- Relecture : limite explicite 1D annoncée 1.4 à 1.5 fois plus grande (D n'est plus un puits), mais encore prudente : stable à 1.4 fois la
  limite, diverge à 1.6 (avant : 2 et 2.5). Essai abandonné : « E centré », deux branches de solution sur maillage étiré (≥ 1.4).

## 2026-12-28 — C66 : ω à la paroi, frottement et chaleur trop faibles en k-ω et SST (« Corriger la chaleur »)

- Deux causes. (1) ω = 6ν/(βy²) ne peut pas être suivi par un schéma centré : l'erreur sur la diffusion ne diminue pas près de la paroi.
  Remède : transporter g = 1/√ω, linéaire en y, nul à la paroi ; l'état, les sorties et les reprises gardent ω. (2) ν_t aux faces, interpolée
  linéairement alors qu'elle varie comme y⁴ : interpolée en puissance de y là où Δy est grand devant y (tous modèles).
- **Pièges, dans l'ordre où ils sont venus** : terme 3Γ|∇g|²/g traité aux itérations → oscille au bord d'attaque d'une plaque (réparti
  implicitement sur les faces descendantes, `FVM.downhill`) ; à un minimum de g, ∇g par les faces n'est pas nul, 1/g vide la maille (ω infini
  dans le sillage, k-ω) → |∇g| borné par 2 fois la pente descendante ; tétraèdres : `descent` recevait une valeur de face extrapolée
  sous φ_P → ω à 1e300 ; il faut φ_P si gradient nul ; unités : `1/sqrt(ω)`, exact pour les puissances de 4 seulement.
- Prototype B d'avant (exposant local) : perte de charge −4 à −5 % sur le trou, jugé moins bon ; c'était l'ancienne valeur qui était
  fausse dans l'autre sens. Limite commune des deux codes : perte 130, chaleur 10.3e-3.
- Bancs : 20/20 et 20/20 (stationnaire et en temps). NACA k-ω 413 → 334 it, SST 324 → 225, tuyau SST 245 → 159 ; T3A 500 → 603, T3A- 731 → 1 521.
- **L'exemple du trou converge maintenant complètement** (p à 3e-9 en 500 it ; avant : plancher 5e-6 puis remontée). À 145 536 mailles,
  bloqué à 5e-3 avec `relax_U` automatique (0.9), 4.6e-6 en 425 it avec 0.8 : chaleur 10.84e-3 (10.61, 10.75 sur les deux premiers), encore en hausse.
  `upwind` pour k, ω et `relax_p` 0.4 ou 0.7 : bloqués aussi. Un essai d'abord lancé muet (ancienne copie du script) : relancé.
- **Des accords publiés reposaient sur une compensation d'erreurs** : canal chauffé SST +7 → +11 % ; conduit NASA, paroi bien refroidie, −3 à
  +16 → +3 à +24 % ; Nu du tuyau +6 → +15 % (Gnielinski). Frottement du tuyau à Re_τ 550 et 2 000 : SST +5.4 et +2.7 %, k-ω +3.4 et −0.2 % (Prandtl).
- **CI rouge après le premier envoi (9e92c15), Python 3.12 seulement** : `g ** 3` arrondi différemment sur une machine sans AVX-512, amplifié à 1e-7
  par les 100 itérations du départ SST ; `test_ke_unites` exige 1e-10. Reproduit ici (`NPY_DISABLE_CPU_FEATURES`), corrigé par `g * g * g`
  (écart nul sur les trois jeux d'instructions). Aucun effet sur les résultats.
- Conduit NASA à 0.475, calcul en temps : 3.51, 4.16, 4.17 et 0.46, 0.52, 0.66, écart-type 16 à 23 % (7 à 10 % avant C66).
- Trouvé en passant : k-ε, λ −3.5 % puis −7.5 % en raffinant (ancien code aussi), pas corrigé. Solveur 1D pas corrigé.
- Transition, bord d'attaque : première maille de 3 mm trop longue ; raffinée, ancien et nouveau code donnent le même C_f. Conclure
  « le nouveau code est moins bon » sur le premier tableau aurait été faux.

## 2026-12-27 — T6 : chaleur turbulente en rotation contre des mesures (NASA CR-4396) et une DNS

- Hôtes ntrs.nasa.gov et arxiv.org autorisés par l'utilisateur. Lus : CR-4396 vol. 1 (NTRS 19910021175, 39 essais, conduit carré, figures 15, 19, 29)
  et Brethouwer 1710.10931 (tableau I ; figure 17a relevée dans le tracé vectoriel). `u_τ` instable à 2Ωh/U = 0.45 : 0.964, pas
  0.988 (extrait de moteur de recherche faux).
- Canal plan : frottement SST −0 à −7 % ; chaleur −19 à −60 %, car le Prandtl turbulent réel tombe sous 0.2 côté instable (0.85 ici).
- Conduit carré 3D (52 800 mailles, 200 à 500 it, 3 à 8 min) : 5 essais tournants, 30 valeurs. Écart avec correction : paroi trailing −7 à
  +18 % ; leading −62 à +18 % (moyenne −39 %) ; sans : −24 à +4 % et +1 à +86 % (+36 %). Mesure entre les deux : 25 / 30.
- Sensibilités à (0.24, 0.13) : mailles ×1.5, 4 et 17 % ; entrée plate −27 % au premier point ; L = 26 d, 1 et 9 % ; SA +26 à +34 / −40 à −76 %.
- 0.475 avec correction : pas stationnaire. Dernière itération (3.51, 4.18, 4.34) publiée un moment dans le brouillon ; moyenne
  d'un calcul en temps : 3.35, 3.98, 4.01. Exemple du trou : avec / sans correction, chaleur 9.89 / 9.92e-3, Nu côté +x au bout 9.9 / 11.2.
- Écarté : profil de jet du premier essai (débit 0.73 remis à l'échelle → cœur à 2.2 V au lieu de 1.6) ; faux numéro NTRS écrit de mémoire,
  corrigé avant envoi. Paroi de chambre frottante : chaleur −0.03 %, perte de charge +0.02 % (les deux chiffres de la doc étaient justes).

## 2026-12-26 — T5 : temps et mémoire du trou radial tournant ; C66 trouvé (ouvert)

- `tools/validation/cout_trou_tournant.py`, machine libre, une mesure : 18 192 mailles 152 s (0.59 s/it, 0.28 Go) ; 57 216 : 798 s
  (2.10 s/it, 0.57 Go) ; 145 536 : 6.3 s/it, 0.97 Go ; 491 184 : 22.7 s/it, 2.86 Go. Numba : 120 s au lieu de 152 (même it).
  Trois calculs à 145 536 mailles ensemble : 5 à 6 s/it chacun.
- **×2 (145 536) ne converge pas avec relax_p = 0.7** : cycle de 26 it, p entre 6e-4 et 1e-3 vers 740 à 780 it. Vu seulement après une
  heure, le calcul étant muet : arrêté. Règle : un calcul long écrit toujours son historique.
- Suite : avec relax_p = 0.4, ×2 descend à 3.5e-5 (it 400) puis remonte à 3e-3 (it 1 500) ; Q 10.31e-3, perte 228.8, T 409.99,
  Nu 29.5 (38.3 / 16.6). **L'exemple publié a le même défaut, caché par sa tolérance** (1e-5) : prolongé à 0.7, plancher 5e-6 puis
  2.1e-5 à 1 000 it ; à 0.3 et 0.4, remontée à 2.6e-3 et 8e-4. relax_U 0.8 : idem. Sans rotation : 8e-7, sans remontée.
  Écart type maximal en (0.4, ±0.05, 0.84) d : bulle, côté +x. En temps (BDF2, 20 µs) : état convergé immobile 20 ms ; état
  perturbé : oscille, écart 0.112 (12 ms) → 0.082 (20 ms) ; à 50 µs (Courant 36), irrégulier dès 3.5 ms, effet du pas : écarté.
- **C66** : la cause des +1 % de chaleur par doublement (T4) est ω à la paroi (60ν/(β₁y₁²), Menter) : ω calculé décalé de 1.2 y₁, erreur
  d'ordre 1 sur frottement et chaleur en k-ω et SST. Tableau : README § 8 point 19. L'accord publié du tuyau (SST +1.8 %, k-ω −0.1 %)
  venait en partie de là (+4.4 et +2.4 % sur mailles 4 fois plus fines). Prototypes A et B (`c66_prototype.patch`, chiffres dans
  `a_faire.md`) : B divise l'erreur par 2 à 8 sous y⁺ 1.4 et rend la chaleur du trou juste à 2 % dès 1 001 mailles, mais la perte de
  charge y perd 4 à 5 % : pas intégré.

## 2026-12-26 — T4 : trou radial tournant en 3D ; U23

- `mesh3d/hole.py` : trou d'axe z et sa chambre cylindrique, papillon (carré central + couronnes), arête vive ; frontières inlet,
  chamber, plate, hole, outlet. Exemple, interface, catalogue, démarrage multigrille.
- Résumé : débit, pressions, pression totale, température de mélange par entrée / sortie, perte de charge (`port_report`) ; en
  rotation, sur p_tot − ½Ω²r². Relecture : u_θ du swirl oubliée dans la pression totale (corrigé avant publication) ; profil de
  la sortie `p_mean` pas rétabli à la reprise (affichage, corrigé).
- Validation (`tools/validation/trou_tournant.py`) : laminaire sans rotation contre l'axisymétrique, établi en rotation contre le
  code spectral. Turbulent : contre l'axisymétrique sans rotation seulement ; aucune mesure en rotation.
- Convergence : première explication fausse (« la bulle oscille ») écrite dans la doc puis corrigée. En axisymétrique, SIMPLEC avec
  relax_p = 1 ne converge pas sur 16 224 mailles (1 500 it), 468 it avec 0.7, même résultat que le couplé (359 it) : c'est
  l'algorithme. En 3D sur le maillage de l'exemple, `kappa` ne converge pas même avec 0.7 ; `linearUpwind` : 251 it.
- Chaleur en axisymétrique : 9.65, 9.90, 10.08, 10.18e-3 (1 001 à 64 896 mailles) : lente. Bulle d'abord, puis aval (+1 % par
  doublement à y⁺ < 0.4), cause trouvée ensuite : C66.
- Écarté : `fmg_levels = 1` sur l'exemple (466 it, 346 s contre 298 it, 216 s) ; Numba : −16 % de temps (machine chargée).

## 2026-12-26 — T3 : thermique et flottabilité centrifuge ; C65

- Force −β(T − T_ref)∇φ, φ = ½|Ω×r|² + g·r, intégrée de maille en maille (`_centrifugal_buoyancy`) ; clé `[energy] cp` :
  U·∇φ / c_p (rothalpie). `gravity` : 0 par défaut avec `[rotation]`, refusée si elle n'est pas parallèle à l'axe.
- **C65** : sur triangles, Coriolis (Green-Gauss simple) et ∇p (corrigé de l'asymétrie) n'avaient pas le même opérateur :
  vitesse d'une cavité 2D fermée fausse de 5 à 50 %. Vu parce que le fluide stratifié au repos donnait 0.38 au lieu de 0 à
  Ω = 100 sur 8 triangles. Remède : `SkewCorrection.grad_from_steps` = fvm.grad et fvm.grad_p d'un potentiel connu par ses
  écarts (`_from_steps`), et force aux faces tirée du même gradient (`_face_force`). La première moitié du remède (mailles sans
  les faces) ne divisait l'écart que par 5 à 20 : les deux sont nécessaires.
- Faux problème : le taux de croissance de la convection centrifuge « ne convergeait pas » (384 × 64 : +74 %). Perturbation de
  1e-4 noyée dans la tolérance du solveur ; 1e-2 : déjà saturée (−34 %). Avec 1e-3 : Ra_c +2.1 / +0.66 / +0.47 %.
- Turbulent : Nu immobile +6 % sur Gnielinski ; en rotation, paroi stable × 0.33 à 0.42, instable × 1.7 à 2.2 : **pas validé**,
  aucun chiffre lisible (NASA CR-4396, Wagner, Johnson et Hajek ; seuls des extraits de recherche vus).
- Scripts : `tools/validation/thermique_tournante.py` ; résultats : `docs/repere_tournant.md` § 3.9 à 3.14.

## 2026-12-26 — T2 : canal et conduite en rotation, laminaires et turbulents ; C64, U22

- Coriolis par les débits, intégré de maille en maille (`solver._coriolis`) : exactement 2Ω(ψ_N − ψ_P) en 2D. Avant
  (C63) : fausse force de 6.6 % de la force motrice le long d'un canal turbulent. Contrepartie mesurée : sur des triangles
  extrudés (disque 3D), 1.4 à 2.1 fois moins précis que C63 ; ordre 2 conservé. Pas de remède cherché.
- Couplé : la pression suit la variation de 2Ωψ (`_coriolis_pressure`) : itérations indépendantes de Ω.
- SIMPLEC : la correction de pression oublie Coriolis ; au-delà de 2Ω Δt = 1 (Δt pseudo-pas), chaque itération n'avance que
  de 1 / (1 + (2Ω Δt)²). Essayé d'abord : réponse r / (1 + c (2Ω r)²) perpendiculaire à l'axe, tensorielle (stable en
  analyse de Fourier pour c = ½) : diverge sur les vrais cas (conduite 3D, cavité). Retenu : pseudo-pas ≤ 1 / 2Ω,
  avec la correction de Majumdar maille par maille (solution indépendante du pas à 1e-7 près). Facteur 0.5, 1, 2 essayés : 1.
- Résidu de vitesse en rotation : norme commune aux composantes (sinon bruit / bruit là où Coriolis équilibre ∇p). Première
  idée (compter la force de Coriolis dans la norme) rejetée : critère de plus en plus lâche quand Ω augmente.
- Correction de Spalart et Shur (SST, SA) : la turbulence oscille sans fin avec `relax_turb_cfl` (f_r1 saute de 0 à 1.25 au
  cœur du canal, vorticité absolue ≈ 0) ; relaxation uniforme 0.5 avec la correction. SST pas convergé à 2Ωh/U ≥ 0.9.
- Résultats : `docs/repere_tournant.md` § 3.5 à 3.8 ; scripts `tools/validation/conduite_tournante.py`, `canal_tournant.py`.
- Deux affirmations fausses corrigées auprès de l'utilisateur en cours de lot : « 0.2 % » pour la conduite laminaire (0.33 % à
  forte rotation) ; « tous convergent » en turbulent (SST à forte rotation et SIMPLEC échouaient).

## 2026-12-26 — T1 : repère tournant laminaire, et C63 (schémas explicites)

- `microrans/fv2d/rotation.py`, clé `[rotation]` (omega ou rpm + axis, center), `frame = "absolute"` par frontière.
  Centrifuge dans la pression réduite (exacte à l'arrondi) ; Coriolis implicite : composantes résolues ensemble
  (BiCGStab, inverse exact du bloc de maille), et dans la matrice du couplé 2D. Reprise explicitement, elle
  amplifie les oscillations d'inertie.
- Validation (`tools/validation/repere_tournant.py`) : Ekman 0.029 % à 96 mailles sur 6 δ, ordre 1.8 ;
  Taylor-Couette 0.11 % ; cavité invariante à 0.13 % (Ω L / U = 1, 64²) mais 13 % à Ω L / U = 100 : maillage fin à
  forte rotation ; oscillation d'inertie : ordre de chaque schéma conservé. Coût ×1.6 à 2.2 (disque 3D).
- **C63 trouvé en faisant rejoindre à chaque schéma en temps son calcul stationnaire** : en explicite, le débit
  prédit à la paroi oubliait la force f·n, alors que le gradient de pression imposé la contient. Convection
  naturelle Ra = 1e4 en RK3 : vitesse 31 % fausse, sans message, depuis l'origine des schémas explicites. Le banc
  instationnaire (C61) n'avait que des cas implicites : 2 cas explicites ajoutés.
- Première correction de la paroi courbe mise dans `_boundary_force_normal` seul : divergence (gradient et débit
  incohérents) ; il faut le terme dans la force elle-même.
- Deux défauts de ce lot vus par la suite avant la poussée : page Résultats de l'interface plantée en compressible
  (`static_p_b` absent) ; signature de `cell_force` changée alors que 11 tests et 5 campagnes la remplacent
  (rétablie). L'auto-test de l'interface, au lieu d'échouer, restait bloqué sur une boîte de dialogue : corrigé.
- Maillage en C 384 × 128 à M = 0.8 (reste de C62) : deux solutions stationnaires des mêmes équations, chacune stable
  quand on repart d'elle ; ce n'était pas une erreur de C62.

## 2026-12-26 — C62 terminé (compressible : faibles Mach, champ lointain, corps épais)

- Pression de paroi : réduction z = x (2 − x), x = min(2 M, 1). z = M (version du 24) décalait C_l de −0.4 % à
  M = 0.8 à tout raffinement ; z = min(4 M, 1) (coude) empêchait la convergence sans limiteur.
- `shock_fix` : le premier détecteur (saut d'une face à l'autre, 1.5 à 3) se déclenchait pendant le démarrage du NACA
  à M = 0.8 : 4 000 itérations sans converger (sans limiteur, 192 × 64) contre 442 ; O 384 : 1 622 it. au lieu de 748.
  Trouvé en remesurant le tableau « sans limiteur » de la doc, pas par la suite de tests. Remplacé par le saut sur une
  maille et ses voisines (2 à 4) : indépendant du nombre de mailles du choc ; 482 et 955 it. Seuils essayés : 9
  combinaisons (par face 1.5–3, 2–4, 2.5–5, 3–6 ; voisines 2–3, 2–4). Aucun ne converge partout : à M = 3, 64 × 32
  couches, résidus bloqués à 1e-5 (C_l < 2e-6, p d'arrêt stable) ; 64 × 42 : converge.
- Coût : ≈ 25 % d'itérations de plus en transsonique (champ lointain à pression imposée surtout).
- Preuves : `echoue_avant.py` sur c00b09a, 9 tests en preuve forte, 7 (`wall_pressure`) en preuve faible (fonction
  absente) ; le 17e (transsonique inerte) vise une régression interne au lot, il ne peut pas échouer sur C61.
- `tools/validation/compressible_tableaux.py` refait tous les tableaux. README § 8 point 7 : cylindre Re = 100.

## 2026-12-24 — C62 commencé, puis pause demandée par l'utilisateur

- Aucun travail de 22:45 UTC le 23 à 16:49 UTC le 24 (session inactive, cause non établie ; 32 relances
  horaires en attente).
- C62 (compressible : faibles Mach, champ lointain, corps épais à M ≥ 2) : écrit et mesuré, pas terminé.
  Relecture des chiffres avant la doc : à M = 0.8 l'écart de C_l avec l'ancien schéma ne diminue pas avec
  le raffinement, à cause de la réduction bas Mach dans la pression de paroi. Détail, mesures et
  correctif : `en_cours/c62.md`, `en_cours/c62.patch`.
- Pause : trois relances désactivées, calculs arrêtés, prototype d'interface sauvegardé
  (`en_cours/prototype_interface.patch`).

## 2026-12-23 — Sprint : C61 (instationnaire implicite instable, régression de C55)

- Trouvé en remesurant le cylindre Re = 100 en 192 × 128 : C_d de 45 à 950 sans message. **Cause : C55**
  (`rhie_chow = "auto"`, χ = 0.25), poussé depuis 35a65d2 et présent dans les exécutables proposés à
  l'utilisateur. La correction PISO (p′ avec V/a_P) est une itération qui diverge dès ν Δt/h² ≈ 10 ; C55 a
  abaissé le seuil, il existait avant (mailles allongées, grand Δt).
- **Pourquoi la suite n'a rien vu** : tous les tests en temps utilisaient des mailles carrées et un petit Δt ;
  le banc de turbulence est stationnaire. Contrôle qui l'aurait vu en 30 s : poursuivre un calcul en temps
  jusqu'au régime établi et comparer au stationnaire. D'où `tools/dev/banc_instationnaire.py` (18 cas).
- Méthode : analyse de von Neumann du pas complet (`$S/co/vn*.py`), qui a donné la cause, le remède (projection
  incrémentale rotationnelle) et ses limites avant d'écrire le code. Sans le terme rotationnel : stable aussi,
  mais pression 2 à 4 fois moins précise et fausse à la paroi pendant longtemps.
- Second défaut, plus ancien : Crank-Nicolson à θ = 0.5 (rien n'amortit). **Trois règles avant la bonne** :
  θ = 0.55 partout (échoue sur un hybride grossier, part non orthogonale 0.66 : il faut 0.88) ; 0.5 jusqu'à
  Courant 2 (limite lue pour 2 itérations externes ; avec 1, réglage de l'exemple, c'est 1.25 : cylindre
  192 × 128 instable après t = 5, suite et bancs verts) ; enfin l'enveloppe de θ_min(C, κ, itérations)
  calculée par bissection. Leçon : une limite de stabilité se calcule pour **tous** les réglages
  permis (κ, itérations, direction), et se vérifie sur un calcul long et fin, pas à t = 5.
- Fausse piste, 40 min : profil SA « instable » à Δt = 2 c/U : c'est l'écoulement qui met plus de 200 c/U à
  s'établir (tourbillon de démarrage) ; efforts stables à 0.2 % en partant du stationnaire.
- Vu par la suite : départ amorti (Euler, 2 pas) inutile sur maille large (tuyau, maillage doublé : erreur divisée par 3.07 au lieu de 3.6 à 4)
  et refait à chaque reprise (reprise non exacte) → réservé à ν Σg Δt/V > 10, rang du pas sauvegardé.

## 2026-12-23 — Sprint : C60 (points de maillage sur un corps ; profil lu dans un fichier)

- Trouvé en cherchant pourquoi C_d restait 17 % trop bas en C aux conditions de la NASA (α = 10°) :
  bord d'attaque trop lâche ET couches normales trop espacées (rapport 1.28). En lisant le code du premier :
  un profil importé était découpé à pas constant sur des cordes. **C_d × 1.8 à 2.4 à 10°, sans message.**
  Aucun audit ne l'avait vu : tous les cas de profils utilisaient `type = "naca"`. Leçon : tester chaque
  **entrée équivalente** (même objet par deux chemins) ; c'est la preuve la moins chère.
- Loi retenue (O et C, 64 à 256 mailles, 4 et 10°) : 35 % des points selon courbure^0.7, 30 % du reste
  vers les bords de fuite (points en i² sur 20 % du périmètre), le reste uniforme. Essais écartés : loi
  par côté calée sur le rayon du nez (C_d 0.0169 à 10°, moins bon), bord de fuite moins resserré (C_l
  +2 %), cosinus resserré au nez (`f = 0.5`, aussi bon à 128 mailles, diverge à 64).
- Vérifié en faisant ce que ferait l'utilisateur (fichier Lednicer, bord de fuite épais, corde de 100) :
  deux messages manquaient (corps plus grand que le domaine ; longueur de référence restée à 1).
- 14° : l'écart entre 128 et 192 mailles tombe de 5 / 12 % (avant C55) à 1 / 2 % (C_l / C_d).

## 2026-12-23 — Sprint : C59 (champ lointain corrigé de la vitesse induite par le corps)

- Demande de départ : S10 (e) et la limite 6b du README (R = 30 cordes : C_d +3.9 % à 4°). La frontière
  lointaine imposait l'écoulement uniforme ; le corps y induit un tourbillon Γ = L′/U∞ et une source
  Q = D′/U∞. Imposés maintenant sur `farfield` et `outlet`, avec la pression de Bernoulli ; mis à jour à
  chaque itération. Compressible : la correction existait (tourbillon seul, à demander) → automatique, avec
  la source (débit linéarisé : Q × (1 + (γ − 1) M²), Prandtl-Glauert).
- Effet : erreur de domaine sur C_d divisée par 30 et plus en O à 4°, ≈ 10 à 14°. En C, il reste −0.8 %
  entre R = 15 et 300, avec ou sans correction : c'est le maillage (progression du sillage), pas le domaine.
- **L'accord à 0.6 % avec Dennis & Chang (2.045) du cylindre Re = 20 était dû à l'erreur de domaine** :
  corrigé des deux erreurs, C_d ≈ 1.999, contre 2.000 (Fornberg 1980, valeur citée par arXiv 2205.15886).
- Instationnaire : efforts filtrés sur R/U∞ (la vorticité met ce temps à atteindre la frontière) ; sans
  filtre, C_l oscillant créerait un tourbillon oscillant sans réalité physique au loin.
- Vu par la suite, pas par les mesures : un cas 2D extrudé en 3D n'était pas corrigé (2D ≠ 3D une couche,
  et plantage) → étendu aux extrusions entre deux plans de symétrie.
- Trouvé en relisant : dans l'interface, modifier le tableau des frontières effaçait `vortex` (clé sans
  colonne) → conservé, test.
- **CI rouge non vue pendant 80 minutes** (35a65d2 puis 6f315cf) : `sympy`, importé par un test de C56 à
  travers tools/audit, n'est pas installé en CI. J'avais écrit « CI verte » en me fiant au code de sortie de
  `ci.py attendre … | tail -15` (celui de tail), sans lire « tests : failure ». → sympy dans l'extra `test` ;
  `ci.py` finit par « VERDICT : … » ; `avant_push.py` refuse un import absent de la CI, et une poussée sur
  une CI rouge si le commit n'en parle pas. Règle : lire la sortie, jamais le seul code de sortie.
- Leçon : `echoue_avant.py` disait « absent » pour tout le fichier : un import de module nouveau en tête
  d'un fichier de tests empêche la preuve. L'importer dans les seuls tests qui l'utilisent.

## 2026-12-23 — Sprint : C58 (k, ω, ε résolus partout ; départ de k-ε) et κ automatique

- Point de départ : la borne de C56 avec « accord des gradients » (ci-dessous) faisait diverger k-ε au banc
  et échouer k-ω à 96 mailles. Cinq variantes de borne (sans autre changement) : k-ε converge en 346
  à 1 021 itérations vers des C_d de 0.01249 à 0.01317. Conclusion : la borne n'était pas la cause.
- **Cause de fond (aussi celle de C40)** : tolérance linéaire 0.1 sur la norme globale, dominée par ω ≈ 1e7
  aux parois ; ω faux de 97 % ailleurs. Système mis à l'échelle maille par maille → trois bornes
  différentes donnent la même solution à 0.06 % : retour à la plus simple, |Δφ| + min(φ).
- **k-ε, départ** : ν_t s'emballant servait de déclencheur ; sans cela, le départ uniforme de C39 oscille
  ou décolle. Niveau du départ (12 essais, 48 et 64 mailles) : un seul converge, 0.2 / 1000, par hasard.
  Départ depuis SST (100 itérations) : converge partout. 20 itérations de SST ou 40 de k-ω ne suffisent pas.
- Conséquence : k-ε converge avec SIMPLEC (734 it) et en maillage en C (430), déclarés
  impossibles jusque-là.
- **κ = 1/3 sur tétraèdres et triangles** : moins bon que 0 (README § 5.4), vu en remesurant les lignes
  « tétraèdres » du README ; C55 n'avait été mesuré que sur quadrangles et hexaèdres. → `"auto"`.
- Leçon : un correctif qui « marche » sur un cas et déplace le défaut sur un autre (deux fois dans C56)
  = chercher la cause en amont, comparer l'étape à une solution de référence (ici le solveur direct).

## 2026-12-23 — Sprint : C55 (précision à maillage donné) et C56 (turbulence non orthogonale)

- **C55**, suite de la remarque sur RK3 dans C54. Quatre changements : χ = `rhie_chow` (0.25 sur
  quadrangles / hexaèdres, 1 ailleurs), `kappa` = 1/3 pour U et T, `wall_order = 2`, ν non newtonienne aux
  faces. κ = 0 serait 5 fois meilleur sur la cavité Re 1000, κ = 0.5 sur le profil : 1/3 est un compromis.
- SIMPLEC avec χ < 1 : oscillations de pression amorties 7 fois trop lentement → filtre
  `_damp_oscillations` (gain 6 ; stable jusqu'à 11 en théorie, divergence mesurée à 16).
- **Paroi d'ordre 2 : la part implicite est nécessaire.** Tout en explicite : couplé 2 fois plus lent ET
  Crank-Nicolson divergent (cylindre Re 100, t = 1.4). Un quart en implicite : couplé rapide, mais CN
  diverge encore (t = 1.95). 0.75/d (le vrai coefficient) : stable. Vu par le cylindre long, pas par la
  suite. Toutes les mesures commencées ont été refaites.
- Contrôle : anciens réglages = anciens résultats au bit près (4 cas, `np.array_equal`).
- **C56**, trouvé par la campagne c24 (solutions manufacturées, sources recodées) : la borne de C40
  tronquait la diffusion de k, ω, ε. Essais autour du NACA k-ε 48 : borne 0.8 du flux ou aucune → diverge
  (ε → 0 près de la paroi, ν_t s'emballe) ; borne |Δφ| + c·min(φ), c de 0.1 à 1 : converge et mêmes
  efforts à 48, 64 et 96 mailles, mais k-ω s'emballe à 128 (ω vidé dans une maille isolée), vu au
  banc : cause trouvée ensuite, C58. Première version : terme de frontière appliqué aussi aux parois → diverge.
- **k-ε sur profil : plusieurs solutions prouvées** (reprises croisées, 1e-10) : C_d 0.0162 / 0.0175 à 48
  mailles ; seul change l'endroit où le modèle devient turbulent. Diverge à 192 mailles (avant aussi).
- **Cavité rhéofluidifiante n = 0.5** : deux solutions discrètes dans les coins (|U| < 1e-4), prouvé de
  la même façon ; le test ne compare ν qu'où |U| > 1e-4.
- `convection_turb` d'ordre 2 sur le NACA : C_d change de 0.2 à 0.5 %, SST ne converge plus (64 mailles),
  SA 2.5 fois plus lent à 64 : `upwind` reste le défaut.
- Première version de c24 : maillage 3D « déplacé » identique au régulier (géométrie non recalculée) :
  toujours vérifier qu'une variante de maillage change bien le résultat.

## 2026-12-23 — Sprint, audit 4 : c23, C54 (intégration en temps)

- Point de départ : ordre en temps de chaque physique avec un gradient de pression (les tests
  n'avaient que Womersley, p uniforme). L'état final dépendait de Δt, l'ordre tombait à 0.5–1.
- Remède : l'écart c = F − U_f·S a sa propre équation, r₀ dc/dt + c = D(r₀), r₀ = V/a_P sans terme en
  temps ; faces à pression imposée comprises (`Fb` dans l'historique et la reprise).
- **Première version instable** en Crank-Nicolson (cylindre Re 100, divergence à t = 12.85) : c en
  Crank-Nicolson n'est pas amorti (−1 par pas dans les cellules raides). c suit BDF2. Les tests
  passaient tous : c'est le cylindre long qui l'a montré.
- **RK, AB2** : même défaut en pire (dérive de 5 % ; c remis à 0 à chaque pas). Corrigé dans
  `_rates`. Contrepartie : l'ancien RK3 perdait la dissipation de Rhie-Chow et était plus précis sur
  écoulement régulier (cavité forcée 32² : 0.9 % contre 2.0 %) → origine de l'étude C55.
- Premier jet de `_rates` : RK3 1.5 à 1.75 fois plus lent ; gradient et interpolation mis en commun :
  +10 à 16 % (machine chargée).
- c23 : k-ε était laminaire dans la campagne (ν_t ≈ 0) ; ses ordres ne comptent pas.
- Erreur de ma part : dossier de code supprimé pendant que des calculs l'utilisaient (résumé final
  perdu, historique relu). Un dossier par version, jamais effacé tant qu'un calcul tourne.

## 2026-12-23 — Sprint, audit 4, suite : c22, C52 et C53 (compressible)

- c22, solutions manufacturées : Euler ouvert, supersonique, glissement ; laminaire en enceinte
  fermée (T imposée, Sutherland, adiabatique). Après correction, ordre 1.3 à 2.1 partout (frottement
  et q en triangles : 1). Première version de la campagne : cas mal posés (champ lointain avec
  cisaillement imposé à la frontière), erreur qui ne décroissait pas : la campagne, pas le code.
- C52 masse, C53 q des parois mobiles : lignes de l'audit. Un RK3 à M = 0.3 sur 16² mailles n'est
  pas convergé en 20 000 itérations (implicite : 151) : temps visqueux de la cavité, pas un défaut.
- Une suite lancée sans `env.sh` : 48 erreurs d'import en 2 s, à ne pas prendre pour des échecs.

## 2026-12-23 — Sprint, audit 4 : C42 à C51, quatre campagnes de cohérence

- **c19** (chaque clé modifiée une par une sur 15 cas) → C43 et C44. En vérifiant un avertissement
  de C44 (`omega` hors swirl : « utiliser U = ["-y", "x"] »), le couple du cylindre tournant était à
  −36 % → **C45** ((∇U)ᵀ·n oublié). Puis la même vérification en swirl → **C46**. Un conseil écrit
  dans un message se vérifie en le suivant.
- **C47** : limite connue et écrite, mais sans message : diffusivité moléculaire à la paroi avec
  lois de paroi. Kader (1981). **C48** en mesurant C47 : 2 049 → 197 itérations.
- **c20** (bilans) → **C49** : 0.27 % entre l'effort affiché de la plaque compressible et le bilan.
  Mes premières versions de la campagne avaient quatre erreurs à elles (p − p∞, dérivée normale aux
  frontières ouvertes…) : une campagne nouvelle se valide d'abord sur Poiseuille.
- **c21** (solutions manufacturées) → **C50** et **C51**. Premier essai sur maillage courbé : ordre 1.
  Cause : pied de la perpendiculaire ≠ centre de la face aux frontières ; C37 savait déjà le
  corriger, mais « auto » ne l'activait que pour l'intérieur. Seuil de 1 % essayé : il touchait des
  couches minces d'un nez rond (biais 1.6 % en O(h)) ; 3 % retenu, comme à l'intérieur. En reprenant
  tous les flux affichés : q affiché faux sur triangles à flux imposé (0.050 à 0.110 pour 0.05),
  introduit par C37 le matin même.
- **C51** : cycle de période 4 dans la cellule de coin d'une cavité n = 0.5. ν gelée : 5 itérations
  suffisent ; donc boucle de ν. Facteur local (÷ 2 si la variation change de signe, × 1.2 sinon,
  plancher 0.02) : 111 it ; (0.7 ; 1.1) équivalent. Les divergences en triangles venaient du départ :
  ν_max partout sauf au bord ; première itération avec ν(γ̇_ref) : 20 maillages sur 20.
- Essais écartés : terme transposé exact à la paroi (bilan exact, traînée un peu moins bonne) ;
  `relax = 0.25` uniforme pour ν (208 it, et rien pour le départ).
- La suite complète a trouvé `q = "1,5"` accepté (j'avais retiré le contrôle en ouvrant T et q aux
  formules) : formule maintenant évaluée en un point avant le maillage.

## 2026-12-23 — Sprint : C38 à C41, quatre défauts trouvés en vérifiant C37

- **C38** (introduit par C26, la veille) : couplé + SA divergeait sur maillage en C à R = 100 et
  300 cordes, et à 14°. Bissection par commits (`git archive` de 7 révisions) : 0e023a3 diverge à
  la 51e itération, b90354d à la 28e. Cause : c_b2|∇ν̃|² explicite, quadratique, sans frein depuis
  la relaxation locale. `SOURCE_RATE = 0.2` pour ν̃ seulement ; sur k et ω il fait diverger k-ω.
  À 14°, 2849f11 convergeait (221 it) : la divergence n'y vient qu'avec C37 (vu par le banc).
  Écart de C_d de 3 % à 14° entre les deux gradients à 128 mailles : 0.2 % à 192, où C_d a baissé
  de 12 % : erreur de maillage, pas de gradient.
- **C39** : k-ε Launder-Sharma, deux solutions stationnaires ; les planchers 1e-14 (dimensionnés)
  décidaient. Planchers à l'échelle, départ turbulent, avertissement « turbulence éteinte ».
  Départ ν_t/ν = 50 : le couplé échoue sur la plaque de l'exemple ; 10 marche sur les 4 cas.
- **C40** : ω et ε négatifs près des parois. Essais sur 5 maillages (O 64 / 96 / 128, C 64 / 96) :
  part négative du second membre passée dans la diagonale (Patankar) : k-ω couplé converge,
  SIMPLEC et k-ε non ; correction bornée à 0.5 ou 0.33 : 3 à 4 maillages sur 5 selon la valeur ;
  sans correction d'asymétrie sur ω : pire. Retenu : correction bornée à 0.5 ET portée par le
  coefficient de la face (toujours ≥ 0) : k-ω 5 sur 5. k-ε : 3 sur 5 (les deux
  en C : pas convergés après 700 itérations ; C_l à 5e-4 et C_d à 3e-3 près, en relatif, des essais
  convergés avec une borne de 0.33) ; SIMPLEC, O 128 : k-ω 647 it, k-ε pas convergé en 800.
- Un test peut cesser de protéger : celui de C38 (R = 300, 64 mailles) passait sans C38 une fois
  C37 et C40 faits ; remplacé par R = 100, 96 mailles (diverge à la 20e itération sans C38).
- **C41** : j'avais écrit C39 « corrigé » sur la foi d'un test à 960 mailles ; la campagne
  d'invariances sur l'exemple entier (7 168) donnait encore 0.18 d'écart à U = 100 : couplé
  divergent, repli sur SIMPLEC. Norme du résidu GMRES = U²·L + U·L. Système mis à l'échelle par
  `U_ref` ; par `u_scale` (max |U|, variable) la plaque k-ε diverge même à U = 1 : le couplé k-ε
  est à la limite de la stabilité au départ.
- Méthode : c'est en écrivant « k-ω diverge sur le NACA » dans les limites que j'ai vu qu'il
  convergeait deux commits plus tôt. Un défaut à documenter se cherche d'abord dans l'historique.

## 2026-12-23 — Sprint, S7b : gradient faux sur triangles et en hybride (C37)

- Green-Gauss prend la valeur d'une face là où la droite des centres la coupe : erreur d'ordre 0
  sur maillage irrégulier (champ linéaire : 17 à 35 % en moyenne ; O-grid d'un cercle et
  rectangles ≤ 0.1 %). Cylindre Re 40, triangles : C_d 1.567 → 1.662 en raffinant ; corrigé
  1.548 à 1.552.
- Essais : moindres carrés partout (ajoutés le même jour pour les tétraèdres) : diverge à la 9e
  itération sur un NACA hybride (couches étirées), et à la 210e sur le cylindre hybride ; mélange
  moindres carrés / Green-Gauss : idem. Retenu : Green-Gauss + valeur ramenée au centre de la
  face, système linéaire résolu par Jacobi par blocs, 1 à 5 passes choisies pour < 0.1 % sur un
  champ linéaire. Sur tétraèdres : 15 % moins précis que les moindres carrés en vitesse (canal),
  mais un seul algorithme, qui marche avec le couplé, l'axisymétrique et le compressible.
- Piège 1 : la correction faisait diverger le NACA en O à 64 mailles (12e itération) : au bord de
  fuite le point d'interpolation sort de la face (jusqu'à 15 épaisseurs de maille). Décalage borné
  à la demi-largeur de la face.
- Piège 2 : la clé `gradient` n'était pas transmise au solveur compressible (`_SETTINGS`) ; vu
  dans la table de référence générée (« incompressible seulement »), pas par les tests.
- Piège 3 (de méthode) : j'ai d'abord « confirmé » le C_d des triangles par une valeur du README
  venue d'un autre domaine (coïncidence). Arbitre refait : quadrilatères multi-blocs dans le même
  domaine, 2.1718 / 2.1700 / 2.1697 ; triangles 2.217 → 2.177, hybride 2.214 → 2.168. L'accord
  2.217 / 2.214 du README avait servi de validation croisée : même erreur des deux côtés.
- Piège 4, trouvé en remesurant les chiffres publiés, juste avant la poussée : corriger PARTOUT
  dégrade les maillages réguliers courbes. NACA 0012 à 10°, maillage en C de 128 / 192 / 256 /
  360 mailles : C_d 0.01125 / 0.01106 / 0.01142 / 0.01182, contre 0.01325 / 0.01230 / 0.01222 en
  Green-Gauss (même limite, ~0.0122) ; traînée parasite d'Euler à M = 0.5 : +17 à +43 %. Autour
  d'une paroi courbe l'asymétrie vient de la courbure des lignes et décroît comme h² (bord
  d'attaque : 2.5 / 0.6 / 0.35 % à 96 / 192 / 256 mailles) ; dans une couche limite, G·r fausse une
  moyenne déjà juste. Ablation : c'est le décalage des débits qui agit. Terme de courbure
  ⅛(G_P − G_N)·d essayé sur une couche limite courbe analytique : gradient meilleur dès 24 mailles
  sur le demi-cercle, mais valeur aux faces 2 à 40 fois plus fausse ; abandonné.
  Retenu : correction LOCALE, nulle sous 1 % d'erreur de Green-Gauss, entière au-delà de 3 % ;
  mêmes gains sur triangles et hybride, profils réguliers au moins aussi bons qu'avant.
- Piège 5 : k-ε divergeait à la 5e itération sur tétraèdres (la version publiée le matin
  convergeait) : correction non orthogonale de k, ε, ω. Bornée d'abord en 3D seulement, puis
  traitée partout par C40.
- Au moins une passe : sinon, 6 mailles du bord de fuite gardaient 10 à 38 % d'erreur (O 384 × 128).
- « auto » : corrigé si une cellule au moins se trompe de plus de 3 % (une règle sur la moyenne
  ratait quelques mailles tordues dans un grand maillage régulier).
- Compressible : même opérateur ; tourbillon d'Euler sur triangles gradués : erreur −14 à −62 %.
- S1e, fin : le compressible tourné de 37° s'écarte de 1.3 % (une maille) : limiteur appliqué
  composante par composante ; 1e-14 sans limiteur ; moyenne 4e-5. Documenté, pas corrigé.

## 2026-12-23 — Sprint, S7 : import de maillages 3D Gmsh (agent E, relu et fusionné)

- Lecture MSH 2.2 / 4.1 / 4.2, texte et binaire ; tétraèdres, pyramides, prismes, hexaèdres ;
  exemple `tube_gmsh_3d` (1 599 tétraèdres, 12 s) ; guide `docs/maillage_3d_gmsh.md`.
- Découverte de fond : Green-Gauss est faux de 41 à 62 % sur tétraèdres et pyramides à tout
  raffinement (`fv2d/gradient.py` : moindres carrés, valeurs ramenées au centre des faces).
  Perte de charge à 34 017 tétraèdres : +17 % → −0.4 % ; sphère Re 100 : 1.168 → 1.077 à 1.081
  (réf. 1.085). Le même défaut existe en 2D sur triangles → C37.
- Relecture : sondes perdues sur tétraèdres (0.3 % annoncé par l'agent) : 0 sur 40 000 après
  fusion (corrigé par C28, absent de sa base) ; k-ω « ne converge pas » : c'est la correction non
  orthogonale sans limite (`nonorth_limit = 0.33` : 225 it), pas les tétraèdres ni le gradient.
- Fusion : 3 conflits (solver, app, reference_cas) ; `algorithm = "auto"` → SIMPLEC en 3D.

## 2026-12-23 — Sprint, S1e : invariances (c18), premiers résultats

- Même cas sans dimension, translaté / tourné / en miroir / × 1000 / vitesse × 100. À nombre
  d'itérations fixé, écarts jusqu'à 1e-2 (plaque SA tournée, loi de paroi × 100, convection) ;
  **à convergence (1e-9) : ≤ 2.6e-6** pour ces trois cas : pas de défaut, chemins d'itération
  différents (symétrie inclinée explicite, arrêt des solveurs linéaires). Comparer à convergence
  (`--tol`).
- Corrigé dans l'outil : nombres numpy dans les expressions, `t_end` pas mis à l'échelle.

## 2026-12-23 — Sprint, S1d : éventail du bord de fuite (C36)

- Cause : `_normals(smooth=5)`, 5 passes sur n points : l'éventail du bord de fuite garde 5
  rangées quel que soit n. Correction : passes = 0.005 n² (largeur 5 % des points) en O ; en
  hybride, lissage jusqu'à 2 × `surface_angle` entre deux lignes (39° avant).
- Arbitrages, avant → après : Re 100 (NACA 2412, 4°) C_l 0.287 → 0.248 (C : 0.246) ;
  Re 1e6 (0012, 4°) 0.4324 / 0.01225 → 0.4243 / 0.01194 (C : 0.4250 / 0.01190) ; Re 2e6 (2412,
  3°) hybride 0.5504 → 0.5417, raffiné 0.5406, O 0.5388 ; Re 6e6 (0012, 10°) O 1.0951 /
  0.01334 → 1.0742 / 0.01265 (C : 1.0709 / 0.01230 ; CFL3D 1.0909 à M = 0.15).
- **Transsonique : 0.3333 → 0.3524** (référence 0.3529). Le lot 30 avait « expliqué » l'écart
  de 4.5 % par la géométrie de la référence et le seuil du limiteur, avec des mesures justes
  mais toutes sur la même famille de maillage : les deux effets étaient amplifiés par le défaut
  (4 % → 1.3 % ; 5 % → 0.15 %). Une « référence » lue dans un résumé (0.333) avait servi de
  confirmation. À retenir : ne pas changer de référence pour retrouver son résultat ; tester une
  autre famille de maillage d'abord.
- Deux tests figeaient des valeurs de l'ancien maillage (l'un affirmait l'effet du limiteur) :
  récrits. Suite : 2 échecs attendus au premier passage, tout passe au second.
- NASA TMR : miroir public tmbwg.github.io (dépôt GitHub tmbwg/turbmodels) trouvé, mais hôtes et
  ajout du dépôt refusés ici : à autoriser par l'utilisateur.
- Outil : `suite.py -h` lançait pytest au lieu d'afficher l'aide : corrigé.

## 2026-12-22 — Sprint, S1c : mailleur (C33, C34, C35)

- Départ : agent D, « hybride C_d +50 % » sur un NACA. Une cause supposée (pas constant au
  nez) réfutée seule : points en cosinus → 0.0191, pire. Carte des pertes de pression totale,
  puis dessin du maillage : triangles trop gros près du corps → `h_min` cherché au hasard.
  Il fallait les deux corrections : 0.01646 → 0.01417 (h_min) → 0.01068 (+ courbure).
- NACA 2412, α = 3°, Re 2e6, SA, 200 cordes : maillage en O 128×80 : 0.01135 / 0.5514 ;
  256×160 : 0.01104 / 0.5513 (extrapolé à l'ordre 2 supposé : 0.01094) ; hybride 6° : 0.01068 / 0.5504 ; 8° : 0.01061 / 0.5503 ;
  12° : 0.01073 / 0.5531 (75 à 79 it). Le O n'est pas convergé en maillage : l'erreur
  réelle de l'hybride est sans doute plus proche de −2.4 % que de −3.3 %.
- C34 : le couplé divergeait à 8, 10 et 12° et pas à 6° : j'avais d'abord choisi 6° « parce
  que ça marche ». Systèmes linéaires résolus exactement, diverge aussi en décentré, dans les
  coins du domaine → cellules voisines de triangles plats. À retenir : une divergence dans un
  coin du domaine = regarder la géométrie des cellules avant le schéma.
- C35 : le test de C34, écrit en coordonnées géographiques, a révélé la perte de précision des
  aires et des centres en 2D.
- Arbitrage (Re = 100, profil seul) : hybride 0.427 / 0.249, triangles 0.430 / 0.248, maillage en
  C 0.424 / 0.246, maillage en O 0.438 / 0.287 : le O est faux → C36. Donc l'écart hybride / O
  ci-dessus est surtout l'erreur du O. Règle : deux maillages d'une même famille qui
  s'accordent ne prouvent rien ; prendre un arbitre d'une autre famille.
- Deux profils (`mesh_naca_multi`, Re = 100), profil principal : 6° h 0.01 : 0.4341 / 0.7570 ; 3°
  h 0.005 : 0.4336 / 0.7582 ; pas constant 0.01 : 0.4386 / 0.7672 ; pas constant 0.005 : 0.4473 /
  0.7698 : le pas constant ne converge pas (une seule maille au bord de fuite, même cause).
- Triangles purs : le C_d du cylindre bouge de 0.4 % quand l'arrangement change (2.226 →
  2.217) ; l'ancien « +3.6 % » du README n'était plus vrai (0.1 à 0.6 % remesuré).
- Preuves : deux tests C33 passaient d'abord sur l'ancien code (domaine de 150 m au lieu de
  300 m) → refaits ; 5 tests échouent avant (outil `echoue_avant.py`).

## 2026-12-22 — Sprint, S1b : `algorithm = "auto"`

- Comparaison SIMPLEC / couplé sur 17 cas (tableau README § 5.5) : 14 gains de 2.4 à 22,
  lois de paroi 0.7, convection naturelle 0.9, cylindre hybride SST Re 1e5 : couplé diverge à
  l'it 3 (relax_U = 1). SIMPLEC mené à convergence sur triangles / hybride / multi (1 362 /
  1 566 / 2 142 it) : mêmes efforts à 1.6e-5 près.
- Repli : copie de l'état initial, reprise avec SIMPLEC ; résultat identique au bit près au
  SIMPLEC direct sur le vrai cas (hybride SST, 40 it).
- Trouvé par la suite (24 échecs, tous examinés) : 23 tests supposaient SIMPLEC ; 1 vraie
  faiblesse : canal périodique SA, couplé en cycle (résidu 6e-3 à 1 500 it dès Re_τ = 1 000).
  `pseudo_cfl` : dépend de la maille en x → pas global h/u_τ : 165 à 337 it, Re_τ 180 à 5 000 ;
  à 20 000, rien ne converge en 600 it (ni pas 5, 2, 1, 0.5).
- Reprise en couplé : pas au bit près (factorisation non sauvegardée) : NACA C_d à 1.3e-6.
- Multigrille avec le couplé : NACA 65 → 42 it, plaque SA 79 → 50.
- Prototype d'interface (agent D) rendu : patch `scratchpad/patches/D_assistant.patch`, 4
  captures envoyées à l'utilisateur ; NON intégré (décision de l'utilisateur). Son constat
  « hybride C_d +50 % » a mené à C33 : un défaut du mailleur, pas du solveur.

## 2026-12-22 — Sprint, S2 : critères d'arrêt (C30 à C32, U21)

- Agent A (compressible) : 4 causes de « convergé » à tort (voir C30). Intégré après relecture
  avec un changement : critère **par composante** au lieu de la norme (cohérent avec C27).
  Mesuré sur ses 52 historiques, dernier quart des itérations : norme : C_l à 1.9e-4 au pire,
  × 1.26 à tol 1e-6 ; composante sans plancher absolu : 2 cas symétriques jamais arrêtés
  (portance nulle attendue à 5e-9) ; composante + plancher (coefficient 1e-3) : ≤ 1e-4 à
  tol 1e-4 et 1e-5, ≤ 3.3e-5 à 1e-6, × 1.32. Fenêtre it/5 : jusqu'à 6.4e-4 → écartée.
  Calculs réels des exemples : 387 / 347 / 722 (émulé : 386 / 346 / 722).
- C31, signalé par l'agent A : `--continue` contournait `forces_check`. NACA SA SIMPLEC coupé
  à 359 it (résidus < tol) : « convergé » en 2 it, erreur 1.6e-3 ; fenêtres 10 / 20 / 50 /
  100 : 5.9e-4 / 2.7e-4 / 8.3e-5 / 2.6e-5. Couplé : 20 it → 1e-7. Historique des efforts dans
  le checkpoint ; `warm_start` : fenêtre entière.
- C32, trouvé en testant C31 : sauvegarde automatique stationnaire avec `iterations_total`
  périmé. U21 : défauts de l'interface en compressible.
- `echoue_avant.py` confond deux tests de même nom dans deux fichiers : donner des noms
  distincts.

## 2026-12-22 — Sprint, S2b : gradient axisymétrique (C29), plancher du garde-fou

- Gradient de Green-Gauss axisymétrique : surfaces pondérées par r moins φ/r → plan
  méridien (`fvm.gSi`, `gSb`, `gV`). Étude d'ordre : ordre 2 dans les deux cas sur un champ
  lisse (RMS), 1re rangée d'ordre 1 dans les deux cas mais erreur moitié moindre. Sphère
  Re = 100, C_d à 256 / 1 024 / 4 096 / 16 384 cellules : avant 1.1596 / 1.1040 / 1.0916 /
  1.0890 ; après 1.1012 / 1.0913 / 1.0889 / 1.0884 ; 36 864 : 1.0884. Variante « radiale
  seulement » : 1.1404 / 1.1001 / 1.0909. Segmenté, couplé et Numba : même C_d à 7 chiffres.
  Autres exemples axisymétriques : 2e-4 au plus.
- Régression trouvée dans le lot S1 (ceab28b) : plancher de 1 % par composante trop strict,
  SIMPLEC sur triangles et hybride (cylindre Re 20, portance nulle) jamais arrêté à 1 500 it.
  Plancher 3 % : arrêt à 1 362 it, erreur 5e-5 ; aucun autre historique ne bouge sauf
  naca_a10 (1 003 → 959 it, 2e-5). Le lot S1 ne l'avait pas vu : pas de cas à maillage non
  structuré parmi les 11 historiques (ajouté : `triangles`).
- Suite : 530 passés, 3 sautés (10.9 min, machine partagée avec 3 agents).
- S1b, comparaison SIMPLEC / couplé (17 cas) : couplé 2.4 à 16 fois plus rapide sur 13 cas,
  moins rapide sur 2 (convection naturelle ×0.9, lois de paroi ×0.7), et **diverge à l'it 3**
  sur le cylindre hybride SST Re = 1e5 (`relax_U = 1`) : pas de défaut couplé sans repli.

## 2026-12-22 — Sprint, S2a : profils et sondes (C28)

- Agent B (copie isolée), relu et contre-éprouvé (script indépendant, 20 000 points dans des
  cellules connues : NACA 29 perdus, plaque SA 10, mesh_naca_multi 21 → 0). Solution
  symétrique aux centres (≤ 1e-10) : les vitesses non nulles venaient du choix d'une seule
  cellule pour un point sur une face. En-tête de filtre_poreux_conduite : Δp 15.72 → 15.71
  (mesuré 15.708). Suite 528 / 3 ignorés (2.9 min).
- C27 confirmé par le calcul réel : maillage en C niveau 0, SIMPLEC : arrêt à 3 609 it (= prévu
  par l'émulation), C_d à 8e-5.

## 2026-12-22 — Sprint, S1 : relaxation locale de la turbulence (C26), garde-fou par composante (C27)

- Reprise à la demande de l'utilisateur (« Continue un peu », puis sprint de 3 jours).
  Conteneur neuf : Python 3.12, NumPy 2.5.5, SciPy 1.18.1 ; ruff 0.16.9 a d'autres règles par
  défaut (299 signalements) → règles d'avant écrites dans pyproject.toml. Historiques du
  17 octobre perdus avec l'ancien conteneur. Suite de référence sur 83054a7 : 477 + 14
  ignorés (Qt sans libEGL), aucun échec.
- Piste : étude O / C sans pseudo_cfl → solveur couplé : O à 1e-9 en 53 it, C bloqué. Turbulence
  figée : 1e-14 en 50 it ; vitesse figée : ν̃ seule bloquée ; LU direct : pareil ; relax_turb 1 :
  1e-14 en 30 it, mais calcul complet en cycle (O compris). D'où une borne locale.
- Réglage (C niveau 0, couplé) : (CFL, vorticité) = (5, /5) 99 it ; (2, /2) 228 ; (10, /10) et
  (20, /20) cycle ; sans vorticité cycle ; (10, /2.5) 86 ; **(20, /2.5) 72** ; O : 53 partout.
- Suite de tests : k-ε relaminarisait (U_b 110 au lieu de 18.4) → échelle de temps ε/k (× 5)
  essayée : bonne solution, aucun gain → k-ε exclu ; k-ω / SST : terme 5 β*ω ajouté.
- Mesures avant / après : voir README § 5.4, § 5.5 ; SST en C 1 000+ → 226 it ; k-ω canal
  1 454 → 1 210. Le test CPU / carte simulée en k-ω comparait un solveur de turbulence
  itératif (1.2e-4) : direct des deux côtés → 3e-11.
- C27 : trouvé parce que SIMPLEC en C s'annonçait « convergé » à C_d +0.8 %. 11 historiques,
  8 variantes ; retenue : composante, max(100, it/5).
- Étude O / C à 1e-9 : ordre apparent de C_l 5.9 (O) et 4.4 (C) : niveau grossier hors zone
  asymptotique, pas une erreur d'itération.
- `tools/dev/suite.py --parties N` : fichiers de test en parallèle.
- Raté : le commit 97a9556 annonçait le plan du sprint, qui n'y était pas (commande bloquée en
  entier par le hook) ; écrit dans ce lot.

## 2026-10-19 — Audit 3, partie 2 : `monitor_tol` mesuré ; campagnes du lundi

- Relance quotidienne (03:53 UTC). Lundi : campagnes c1, c6, c7 (parallèle), puis c8 après
  c6. CI verte au départ (5f6a312). Conteneur redémarré à 03:53.
- c1 : 25 / 25 (code 0, tous convergés, aucune valeur non définie ni avertissement ;
  polaire 448 s, mémoire max 1 151 Mo — mesh_naca_multi). c6 : 22 exemples identiques,
  écarts seulement sur des chemins de fichiers (lines.*), Sod ignoré. c7 : 18 / 18 au bit
  près. c8 à 20 it : écarts relatifs sur des grandeurs nulles comme le 12 ; menée à
  convergence (4 000 it, tol 1e-30) : C_d ≤ 4e-6, C_m ≤ 1.0e-5, plaques 3.5e-7 / 8.3e-7
  (comme le 12) ; C_l de T3A −1.33e-3 : 2.2e-4 relatif (2.9e-7 absolu).
- monitor_tol, après coup sur les 24 historiques du 17 (g4/ex, g4/h_*) — scripts
  scratchpad g6/moniteur*.py : erreur restante 1e-5 → 2.8e-5 (14°), 3e-5 → 3.0e-5,
  1e-4 → 1.6e-4, 3e-4 → 3.3e-4, 1e-3 → 2.3e-3 (tuyau SST). Extremum : aucun arrêt faussé
  (par composante) ; variante norme par paroi : 12°, 1e-4 → 1.3e-3 (faussée). Cylindre :
  C_l 8e-17 bloque le critère (jamais déclenché). Variante fenêtre croissante max(100,
  it/2) + plancher + écart maximal : erreur ≤ 1.8e-5 à 1e-3 mais +65 à +74 % d'itérations
  (NACA 636 → 1 105 à 1e-4) : écartée. Calculs réels : NACA tol 1e-12 → arrêt « efforts »
  792 it (= émulation), C_d 2.3e-6, C_l 3.0e-6 de la référence ; cylindre : pas d'arrêt
  par monitor_tol (résidus 1e-12 à 418 it). Pas de changement de code ; clé (avec le
  critère compressible, différent, non mesuré), README § 5.4, dépannage § 3, audit.
- Erreur : `git add -A microrans` pendant c8 a pris un fichier temporaire de c8
  (`microrans/examples/_audit_*.toml`) : retiré avant la poussée (amend local) ;
  `.gitignore` complété.
- Suite 521 réussis, 2 ignorés (14.8 min, machine chargée ; une 1re suite arrêtée pour
  corriger le texte de la clé). Commit 20b0f9d, CI verte : tests
  https://github.com/Kayoouu/Microrans/actions/runs/39198772733, exécutables 39198781641.

## 2026-10-18 — G2 : figures (L8 à L11)

- Relance quotidienne (03:53 UTC). Dimanche ; campagnes du 12 (6 jours) : pas de campagne
  (lundi 19). CI verte au départ (e9f3e67).
- L8 : sondes retirées de convergence.png, de la courbe et du texte de progrès de
  l'interface ; ligne de progrès « résidus  | sondes : … » ; nouvelle figure probes.png
  (postprocess.plot_probes : une grandeur par graphe, une courbe par sonde ; compressible :
  sondes relevées toutes les 10 it, tracées aux seules lignes présentes). Figure du sang :
  avant, probe1_Ux / p plats vers 0.19 / 3e-3 sur l'axe « résidu » ; après, résidus seuls.
- L9 : mesure des profils des exemples (sorties c17) : bruit d'arrondi seulement au canal 3D
  (U_y 1e-16, U_z 1e-31, p 2.5e-16 relatifs) et à la conduite carrée (2e-16) ; cavité
  cubique U_z 4e-4, éolienne U_y 3e-4, filtre poreux U_y 1.5e-3 : **pas** du bruit
  (l'audit se trompait ; noté aux petits travaux). Règle (sampling.profile_note) : < 1e-9
  → constant + « nul : bruit d'arrondi » ; < 1e-2 → tel quel + taille relative ;
  line_*.png, Profil de l'interface, probes.png (tube de Sod : U_y des sondes 8e-25).
  p : la moyenne tracée est ramenée à 0 si elle est elle-même du bruit (canal : −5.5e-14).
- L10 : _body_size(bodies_only=True) pour le cadrage seulement (paroi entièrement sur la
  boîte englobante = frontière) ; 1er essai sur toutes les utilisations : changeait la
  taille de corps de 13 exemples (échelle de la vorticité, cavité : singularité du
  couvercle écartée) → limité au cadrage ; script de comparaison : seul le tuyau change.
- L11 : _thin_band (étendue tracée > 50:1, miroir compris) → figures de champs omises +
  avertissement ; seul le tube de Sod (1:400) ; sang et tuyau thermique 1:20 lisibles.
- 7 tests (tests/test_figures_g2.py), 6 échouent avant, 1 preuve faible (fonction nouvelle,
  couverte par le test réel). Sorties identiques au bit près (ab.py, sang, tuyau, Sod).
- Suite 521 réussis, 2 ignorés (6.2 min). Commit e69803a (04:26), CI verte 04:34 : tests
  https://github.com/Kayoouu/Microrans/actions/runs/39097108480, exécutables 39097111987.
- Fausse alerte : le test du Profil de l'interface plantait (300 points contre 200) faute
  d'avoir chargé le cas 3D (ligne à 2 composantes) ; parcours réel correct.

## 2026-10-17 — C25 : garde-fou des efforts sur l'arrêt par les résidus

- Relance quotidienne (03:53 UTC). Samedi ; campagnes du 12 (5 jours) : pas de campagne.
  CI verte au départ (273e8dd).
- Mesure (historiques efforts / résidus à chaque itération, menés à 1e-11 ; scratchpad g4/) :
  polaire NACA, arrêt à résidus < 1e-5 → erreur 5.7e-3 (4°, continuation), 5.8e-3 (4°, départ
  du repos), 1.3e-2 (10°), 1.3e-2 (14°) : **le diagnostic d'hier (continuation) était faux** :
  c'est le critère sur les résidus ; au moment de l'arrêt, les efforts varient de 1e-2 à
  3e-1 sur 100 it. Cylindre Re 10 → 20 (orthogonal) : 1e-4 à tol 1e-5.
- Critères essayés après coup sur 36 historiques (17 exemples, 3 couplés, polaire, cylindre) :
  dérive sur 100 it < 1e-3 ou 3e-4 : laisse passer 3e-3 (10°, dérive lente) ; estimation de
  type Aitken : sous-estime jusqu'à ×3e4 ; dérive entre les deux bouts < 1e-4 : bon sur les
  historiques, mais la polaire réelle a laissé passer 1.3e-3 à 12° (passage par un minimum de
  C_l : bouts égaux) → **écart maximal sur la fenêtre** (amplitude) < 1e-4, fenêtre
  min(100, it/2) (sinon le couplé serait forcé à 100 it) : erreur ≤ 5e-5 partout, +5 %
  d'itérations sur les exemples (sphère 100 → 222, cylindre 182 → 246, convection 84 → 99,
  plaque SA 290 → 363, T3A +19 %, couplé cylindre 19 → 27, NACA 80 → 109 ; cavité 351 → 352).
  Surcoût du calcul des efforts : cavité +3 % (ab.py temps, 3 mesures alternées).
- `[solver] forces_check = 1e-4` (0 : désactivé ; sans paroi : sans effet). Exemples NACA et
  test de la polaire revenus à tol 1e-5 (le test échoue avant). Polaire de l'exemple : 6 216
  it (hier 5 866 à tol 1e-7), C_l à 5.8e-5, C_d à 0.015 % de la référence. NACA : 636 it ;
  §5.5 SIMPLEC 636 it 29.8 s / couplé 109 it 9.6 s.
- Calculs réels = émulation sur historiques (mêmes itérations, 7 cas vérifiés).
- Suite 514 réussis, 2 ignorés (10.6 min). Commit 643462f (04:39), CI verte : tests
  https://github.com/Kayoouu/Microrans/actions/runs/39003378859, exécutables 39003381187 et
  39003896034 (le second en double, voir ci-dessous ; tous deux verts).
- c17 relancée sur 643462f : 21 exemples « convergés » sur les résidus ; après prolongation,
  efforts stables à ≤ 5.8e-5 (plaque compressible, hors garde-fou ; incompressibles ≤ 4.5e-5,
  tuyau SST) au lieu de ≤ 4.6e-4 le 13 (sphère : 6.2e-8). Paroi adiabatique de la
  convection : 1.0 rapporté à sa propre norme, mais résultante 1.7e-6 contre 1 365 sur les
  parois chaude / froide (bruit, comme le 13 ; chaude / froide 2.7e-8).
- Outil : `ci.py attendre --executables` relancé après un redémarrage de la session a
  lancé une 2e construction en double ; corrigé : il suit une construction existante du
  commit, `--relancer` pour en forcer une (vérifié : 3 exécutions, aucune nouvelle).

## 2026-10-16 — Limiteur de la correction non orthogonale : défaut ψ = 1

- Relance quotidienne (03:54 UTC). Vendredi ; campagnes du 12 (4 jours) : pas de campagne.
  CI verte au départ (51bb613).
- Mécanisme : `nonorth_flux` borne la correction à ψ/(1−ψ)·Γg|Δφ| ; ψ = 0.5 → partie
  différée aussi forte que la partie implicite là où la borne agit : plateau.
- Étude `tools/validation/nonorth_limiteur.py` (ψ = 0.5 / 1, sans arrêt sur les efforts) :
  NACA O (76°) p plateau 1.2e-4 / résidus 1e-12 en 1 457 it, C_d −0.019 %, C_l +0.006 % ;
  NACA C (78°) p 1.9e-4 / U, p 1e-6 (ν̃ 8.7e-5 dans les deux : lenteur connue du C) ;
  cylindre hybride (55°) sous 1e-5 à 1 094 / 1 069 it, C_d +0.003 %, C_l −0.0085 → −0.0006
  (nul en théorie) ; triangles (46°) 989 / 968 it, C_d +0.045 % ; mesh_naca_multi (63°,
  laminaire Re 100, linearUpwind : lancé ainsi par erreur, [schemes] n'existe pas) 1 097 /
  1 087 it, C_d main +0.11 % : **aucune divergence** ; la divergence de l'audit 1 sur ce
  maillage n'est pas reproduite (conditions peut-être différentes).
- NACA de l'exemple sans limiteur : efforts à 1e-3 / 1e-4 / 1e-5 / 1e-6 du final aux it
  404 / 553 / 710 / 866 (résidu max 6.4e-6 / 6.3e-7 / 6.1e-8 / 6.2e-9) → `tol = 1e-5` arrête
  trop tôt (c17 : 373 it, ΔF 0.16 %). Exemples NACA : `tol = 1e-7` → 677 it, ΔF 1.6e-5 (c17).
- Polaire : sans limiteur, tol 1e-5 : 2 247 it mais erreurs d'itération (C_l 4° −0.56 %,
  C_d jusqu'à 1.9 %, continuation). Référence (tol 1e-11) 13 195 it ; tol 1e-7 : 5 866 it,
  C_l à 8e-5, C_d à 0.02 % de la référence (défaut d'hier : 8 047 it). Polaire du nouvel
  exemple = 5 866 it, pente 0.1081, |C_m| ≤ 0.0074, C_l(0) −3e-6.
- **Correction d'hier** : l'ancienne polaire (avant C24) s'arrêtait sur les résidus à 10-14°
  (316-406 it) avec une erreur d'itération ; comparaison menée à convergence (4 000 it,
  ψ = 0.5 des deux côtés) : C24 = C_d +2.2 % à 10°, +3.4 % à 14° (publié hier +1.9 / +3.6),
  C_l −0.46 / −0.81 %. Et l'écart polaire ψ = 0.5 / référence ψ = 1 à 10° (C_l 3e-4, C_d
  0.08 %) est l'effet du limiteur (discrétisation), pas une erreur d'itération : polaire
  ψ = 0.5 = son calcul convergé à 5e-5 près.
- Couplé, petit profil : 157 → 36 it. pseudo_cfl = 20 : plus lent sans limiteur (niveau 0
  1 055 → 1 683 it ; niveau 1 2 063 → > 3 000) : le terme explicite C24 ne peut pas garder
  le limiteur seul (point fixe dépendrait de pseudo_cfl) → README : avec pseudo_cfl, garder
  0.5 ; naca_o_c.py fixe ψ = 0.5 (étude du niveau 2 arrêtée après 25 min).
- Domaine (naca_domaine, ψ = 1) : O R = 30 / 100 / 300 C_l 0.432161 / 0.436517 / 0.437758,
  C_d 0.012658 / 0.012377 / 0.012293 (convergés à 1e-12) → 0.43838 / 0.01225.

## 2026-10-15 — Lot G1 (C24), partie 2 : remesures après la correction

- Relance quotidienne (03:53 UTC). Jeudi ; campagnes du lundi faites le 12 : pas de
  campagne. CI verte au départ (c9d3b09).
- Remesuré (nouveau code ; ancien code = worktree 1ab9c2e quand comparé côte à côte) :
  - domaine NACA (naca_domaine, 3 000 + 3 000 it) : O R = 30 / 100 / 300 C_l 0.43214 /
    0.43652 / 0.43778, C_d 0.012660 / 0.012378 / 0.012293 → R∞ 0.4384 / 0.01225 (p ≈ 1 ;
    erreur d'itération 5e-6) ; C : 0.42463 / 0.42951 / 0.43118, C_d 0.012257 / 0.011922 /
    0.011797 → 0.4323 / 0.01170 (erreur d'itération ≤ 6.8e-4). Écart C / O : C_l −1.74 /
    −1.61 / −1.51 %, C_d −3.2 / −3.7 / −4.0 %.
  - O / C (naca_o_c, pseudo_cfl 20, arrêt 1e-5) : O niveaux 2 / 1 / 0 C_l 0.43238 /
    0.43213 / 0.41879, C_d 0.012250 / 0.012666 / 0.015937 ; C 0.42513 / 0.42462 / 0.41129,
    C_d 0.011904 / 0.012270 / 0.015428. pseudo_cfl 20 (niveau 1) contre calcul par défaut
    6 000 it : C_d +0.05 %, C_l 0.001 % (avant C24 : +0.77 %) : C24 confirmé sur le NACA.
  - sillage proche : méthode du 12 octobre non écrite et non retrouvée (aucune fenêtre ne
    redonne les nombres de cellules et vitesses publiés) ; nouvelle méthode écrite dans
    naca_o_c.py (cellules traversées par x = 1.1, |y| ≤ 0.15) : O 8 / 11 / 16 cellules,
    U min 0.839 / 0.873 / 0.869 ; C 14 / 75 / 146, 0.751 / 0.594 / 0.594. Conclusion
    inchangée.
  - polaire, ancien / nouveau côte à côte : C_d +0.41 % (0°) à +3.57 % (14°), C_l −0.21 à
    −0.82 % ; pente 0.1081 /° (moindres carrés −4..4) ; |C_m| ≤ 0.0074. Itérations 6 465 →
    8 047 (+24 % ; 10° 316 → 945, 12° 406 → 975, 14° 321 → 678) : le résidu p plafonne à
    1.3e-4 à 1.9e-4 (limiteur non orthogonal), arrêt sur les efforts au lieu de tol = 1e-5.
    Figure docs/ refaite : l'ancienne (2026-09-29) avait C_m de signe opposé (convention
    changée le 30 septembre, 7816ad7, figure jamais refaite).
  - GCI : cylindre identique à 4 chiffres ; cavité 32² −0.21152 (−0.21151), p 2.48 ;
    conduite 3D identique ; domaine du cylindre 2.0800 / 2.0374 / 2.0194, R∞ 2.006.
  - Ghia (cavité 64²) : écart max u 0.0041, v 0.0087, ancien = nouveau.
  - de Vahl Davis (nouveau script tools/validation/vahl_davis.py) : ancien = nouveau à
    1e-6 ; la ligne Ra = 1e6 publiée (8.8447) non reproduite : 8.8546 (réglages d'origine
    inconnus) ; maillages tous resserrés (g = 3), le README disait « 48² ».
- README § 5.5 (fourchette d'itérations −1 % à +3.7 %), § 6 (note C24, NACA, O / C,
  polaire, de Vahl Davis, GCI), § 8 points 3 (coût de la polaire), 6, 6b, 10 ; en-tête
  naca0012_sa. Mentions « avant C24 » retirées.

## 2026-10-14 — Lot G1 (C24), partie 1 : Rhie-Chow indépendant de relax_U / pseudo-temps

- Relance quotidienne (03:53 UTC). CI verte au départ (1ab9c2e).
- Mécanisme (lu dans solver.py) : à convergence, φ − interp(U)·S = terme de Rhie-Chow de
  coefficient rAU = V / a_P, et a_P contient 1/relax_U (sous-relaxation implicite) ou a0·V
  (pseudo-temps). Le couplé utilisait déjà la diagonale physique.
- Correction : `_pressure_correction(..., steady_ref=(relax, a0))`, appelée par run_steady
  seulement : terme explicite RC(V/a_P0 − rAU) (gradient cellule interpolé moins gradient
  normal de l'équation de pression, partie non orthogonale et forces aux faces comprises ;
  faces à pression imposée aussi). Instationnaire, compressible, couplé : identiques au bit
  près (ab.py egalite, 3 cas).
- Vérification : cavité 16² / 24², SIMPLEC 0.9 / 0.6, SIMPLE 0.7, pseudo_cfl 50, pseudo_dt
  0.3 : solution du couplé à 1e-8 près (ancien code : 2e-4 à 2.3e-2) ; itérations ±2 %.
  Tests : test_coupled.py (nouveau test du point fixe + assertion SIMPLEC = couplé
  resserrée 1e-2 → 1e-6), échouent sur l'ancien code.
- tools/validation/rhie_chow_reglages.py (avant → après, écart des efforts au défaut) :
  cavité relax 0.5 1.0e-2 → 7e-9, pseudo_cfl 2.0e-3 → 2e-7 ; cylindre 1.1e-4 → 1.5e-9 ;
  plaque 1.9e-3 → 2e-9 ; NACA avant : relax 0.5 C_d −0.60 %, pseudo_cfl +0.77 %.
- 19 exemples stationnaires incompressibles, ancien / nouveau code, mêmes réglages : tous
  convergés ; NACA C_d 0.012548 → 0.012660 (+0.89 %, = couplé du README § 5.5), C_l
  −0.24 %, traînée de pression +3.6 % ; polaire α = 0 C_d +0.41 % ; cavités −0.14 à
  −0.21 % ; convection +0.034 % ; autres ≤ 0.014 % ; itérations −7 % à +4 %.
- Après la poussée de f9bc44e (CI verte) : NACA, résidus bloqués à Uy 1.4e-4, p 3.5e-4
  (ancien : 2.5e-6, 1.2e-5), efforts stables. Isolé : partie non orthogonale du terme
  explicite (correction différée amplifiée par 1/α) ; avec `nonorth_limit = 1`, ancien et
  nouveau descendent à 2e-8 en 600 it → le limiteur est la cause du plateau (déjà au README
  « vers 1e-5 »). Remplacé, pour relax_U, par la correction de Majumdar (1 − α)·D(itération
  précédente) : exacte (α uniforme), mêmes résultats, plateau NACA Uy 3e-5 / p 1e-4 (10 fois
  l'ancien), sans limiteur identique à l'ancien ; pseudo-temps : terme explicite gardé
  (pseudo_cfl 20 : résidus comme l'ancien code). 19 exemples refaits : mêmes chiffres,
  itérations −1 % à +3.7 %.
- README : mécanisme (§ 4, § 5.5, § 8 points 3 et 6 : l'explication « monitor_tol » était
  fausse), note C24 en tête du § 6, valeurs d'avant marquées ; en-tête naca0012_sa. Partie
  2 : remesures (naca_domaine, naca_o_c, polaire, GCI, § 5.5, convection).

## 2026-10-13 — Audit 3, partie 1 : campagnes, convergence annoncée (c17), figures

- Relance quotidienne (03:53 UTC, mardi). CI verte au départ (e45922e). Toutes les
  campagnes relancées en arrière-plan (scratchpad audit3) : c2, c3, c3b, c3c (argument
  « contexte », lancé d'abord par erreur avec « 3c » : relancé), c4, c9, c9b, c10, c12,
  c13, c14, c16 ; c11 et c15 en dernier. Aucune régression par rapport à l'audit 2 et aux
  corrections F1 à F4 ; faux constats des scripts notés (c2 max_steps et case_path, c4
  set_combo, c14 limite 900 s). c9b : écart 2e-4 à 20 it (plaque, lois de paroi), nul à la
  convergence (variante du script, tol 1e-9).
- Nouvelle campagne `tools/audit/c17_convergence_annoncee.py` : chaque exemple
  stationnaire avec ses réglages puis prolongé (même nombre d'itérations, 500 à 3 000) ;
  variantes `exemple:clé=valeur`. 21 exemples : tous convergés (20 sur les résidus), efforts
  stables à 4.6e-4 près au plus (sphère), 18 à ≤ 7e-5 (parois adiabatiques de la convection :
  résultante 1e-5, bruit). Métrique de pression corrigée (canal périodique :
  p presque uniforme → rapportée à max(étendue, ½ max|U|²)).
- **C24 (résultat faux silencieux)** : NACA SA + `pseudo_cfl = 20` : « convergé (efforts) »
  à 1 542 it, C_d +0.87 %, C_l −0.20 % ; +1 542 it : +0.79 %. Contre-épreuve (script
  scratchpad pcfl_point_fixe.py) : de la solution convergée par défaut, pseudo_cfl = 20
  déplace F_x de +0.75 % en 100 it puis F_x stable (0.7541 à 0.7549 % de 934 à 1 534 it) :
  point fixe différent. Cause probable : Rhie-Chow (rAU = V / a_P avec terme de
  pseudo-temps ou de relaxation). README § 8 point 6 (explication par monitor_tol) faux.
  Lot G1.
- Polaire, même point (14°) en série puis `-j 4` : C_d 0.03665 / 0.03660, C_m 0.6 %
  d'écart : erreur d'itération à tol = monitor_tol = 1e-5.
- Figures (136 de c1 du 2026-10-12 ; 55 regardées en planches) : L8 sondes sur la figure
  des résidus (3 exemples ; aussi la ligne de progrès et l'interface), L9 bruit d'arrondi à
  pleine échelle dans les profils (canal 3D U_y 1e-15, p 1e-14…), L10 tuyau
  axisymétrique cadré sur la paroi, L11 champs 2D du tube de Sod. Lot G2.
- Observation : itérations 4 à 10 fois plus chères une fois les résidus à l'arrondi
  (machine partagée : à remesurer).

## 2026-10-12 — Maillage en C, partie 3 : origine de l'écart O / C

- Relance quotidienne (03:53 UTC). Lundi : campagnes c1, c6, c7, puis c8 (après c1 et c6,
  pour éviter les fichiers temporaires de c8). CI verte au départ (cca362d). TMR toujours
  refusé (3e jour).
- Cp le long du profil (R = 30, mêmes faces de paroi dans les deux maillages) : l'écart O / C
  est réparti sur toute la corde (ΔCp ≈ 0.003 à 0.005, plus au bord d'attaque et au bord de
  fuite) : écart de circulation. Condition de Kutta respectée des deux côtés (Cp extrados ≈
  intrados au bord de fuite : O 0.180 / 0.178, C 0.200 / 0.198) ; niveau différent.
- Sillage proche à 0.1 corde du bord de fuite (fenêtre ±0.15) : O 2 / 7 / 15 cellules, U min
  0.934 / 0.870 / 0.854 sur les 3 finesses ; C 74 / 298 cellules, U min 0.594 / 0.573. L'O ne
  résout pas le sillage proche ; son C_l ne bouge plus (0.4323 → 0.4324, ordre apparent 6.7)
  alors que son sillage change encore : convergence apparente trompeuse. Cause la plus
  probable de l'écart ; non démontrée (pas de référence). Écrit au README § 8 point 6, § 6,
  § 9 (TMR : validation partielle, site inaccessible).
- Jalon A : maillage en C fait (TMR impossible, écrit) ; prochaine tâche : audit 3.
- Campagnes : c1 25 / 25 ; c6 22 identiques hors chemins (pas de faux écart, c8 lancée
  après) ; c7 18 / 18 ; c8 identique au 2026-10-11 (convergé : C_d ≤ 4e-6, C_m ≤ 9e-6).
  Commit f02f6a0 (03:58), CI verte : https://github.com/Kayoouu/Microrans/actions/runs/38201862925
  (docs seulement : pas d'exécutables reconstruits).

## 2026-10-11 — Maillage en C, partie 2 ; taille du domaine des profils

- Relance quotidienne (03:53 UTC). Dimanche ; c8 datait de 8 jours : campagnes c1, c6, c7,
  c8 d'abord. c1 25 / 25 ; c7 18 / 18 au bit près (Sod ignoré) ; c6 : identiques hors
  chemins de fichiers (lancée en même temps que c8, elle a ramassé un `_audit_*.toml`
  temporaire de c8 : pas une régression) ; c8 à 20 itérations : écarts relatifs sur des
  grandeurs nulles (C_l de plaque, vitesse moyenne d'une cavité ~1e-15) ; relancée
  convergée (4 000 it) sur ces 4 cas : C_d ≤ 4e-6, C_m ≤ 9e-6, comme le relevé (≤ 2e-6 sur
  les cas déjà mesurés : plaques SA 3e-7, lois de paroi 8e-7). CI verte (e035fd4).
  TMR toujours refusé.
- Convergence du maillage en C : ce n'est pas une oscillation (ma conclusion d'hier était
  fausse) : décroissance régulière, ν̃ ÷2 environ toutes les 2 500 it (10 000 it). Sans effet
  : convection_U limité ou upwind (ν̃ 8.3e-5 à 3 000 it) ; SST lent aussi (k 4e-6). Aide :
  relax_turb 0.5 (ν̃ 4.8e-5 à 3 000, 2.8e-5 à 6 000), 0.3 (3.5e-5 à 3 000). Efforts stables à
  0.05 % entre 3 000 et 6 000 it. Cause non établie (mailles 10 fois plus épaisses le long
  de la coupure ne réglaient pas non plus).
- Taille du domaine (`tools/validation/naca_domaine.py`, relax_turb 0.5, 3 000 + 3 000 it,
  erreur d'itération < 0.05 %) : O R = 30 / 100 / 300 : C_l 0.43318 / 0.43769 / 0.43897,
  C_d 0.012548 / 0.012257 / 0.012170 → R infini 0.4396 / 0.01212 (ordre ≈ 1) ; C : C_l
  0.42521 / 0.43008 / 0.43174, C_d 0.012170 / 0.011834 / 0.011709 → 0.4328 / 0.01162.
  L'écart O / C reste (C_l 1.84 / 1.74 / 1.65 %) : pas un effet de domaine. Les exemples
  NACA (R = 30) ont C_l ≈ −1.5 %, C_d ≈ +3.5 % d'erreur de domaine : écrit (README § 6,
  § 8 6 et 6b, en-têtes des deux exemples NACA).
- Commit 1a21eb7 (04:36) ; suite 511 / 2 ignorés (6.9 min) ; CI verte : tests
  https://github.com/Kayoouu/Microrans/actions/runs/38112114733, exécutables
  https://github.com/Kayoouu/Microrans/actions/runs/38112114618.

## 2026-10-10 — Maillage en C, partie 1 (jalon A, point 1)

- Relance quotidienne (03:53 UTC). Samedi ; campagne la plus ancienne (c8) du 2026-10-03,
  7 jours pile : pas de campagne (lundi). CI verte au départ (be6a249).
- NASA TMR : `turbmodels.larc.nasa.gov` refusé par la politique réseau de l'environnement
  (403 au CONNECT) ; pas de contournement ; à faire autoriser par l'utilisateur.
- `microrans/mesh2d/cgrid.py` (`[mesh] type = "cgrid"`, mêmes clés que l'O-grid + `n_wake`,
  `wake_length`) : ligne j = 0 sillage → profil → sillage, coupure fusionnée (faces
  internes), demi-cercle de rayon R centré au bord de fuite. Trois défauts trouvés en le
  construisant : coin rentrant au bord de fuite (normales qui convergent → cellules
  retournées ; corrigé par rotation monotone des normales), lignes resserrées au bord de
  fuite jusqu'au bord extérieur (non-orthogonalité 86° ; points extérieurs du sillage
  répartis), épaisseur commune en fraction de L (asymétrie 297 sur la coupure ; progression
  propre à chaque ligne → 8.6). Validation des clés, FMG, interface (« expérimental »),
  préréglage naca0012-cgrid, aide, glossaire, dépannage, référence des clés. 6 tests
  (6 « échoue avant : OK »).
- NACA 0012 α = 4°, Re = 1e6, SA, 128 mailles sur le profil : O (8 192 cellules) C_d 0.01255
  (pression 0.00369), C_l 0.4332, convergé 834 it / 34 s ; C (12 288) non convergé à 3 000 it
  (180 s), 10 000 it : C_d 0.01217 (0.00333), C_l 0.4252, résidu ν̃ 2e-5. Oscillation
  localisée (différence de champs sur 50 it) dans le sillage proche, x = 1.03 à 1.5, mailles
  de 2e-5 le long de la coupure. Essais : 1re maille croissante dans le sillage (pire,
  rejeté et retiré), index_blend 0.8 (rien), pseudo_cfl 5 / 20 (efforts stables, résidus
  non), first_height 2e-4 (stable mais C_d 0.01382), n_wake 64 (rien), couplé (ν̃ 6.5e-5).
- 3 maillages chacun (pseudo_cfl 20, monitor_tol 1e-5) : traînée de pression C 6 à 10 % sous
  O, frottement à 0.5 % près, C_l 1.7–1.8 % sous O même au plus fin (0.4251 / 0.4324).
  GCI non publié : sur le même maillage en O, pseudo_cfl change C_d de 0.7 % (0.01264 contre
  0.01255 ; arrêt monitor_tol à 1 542 it, résidus qui ne descendent plus), plus que la bande
  GCI (0.62 %). Noté pour l'audit 3.
- Commit 38d02bb (04:45) ; suite 511 réussis / 2 ignorés (8.9 min) ; CI verte : tests
  https://github.com/Kayoouu/Microrans/actions/runs/38025180188, exécutables
  https://github.com/Kayoouu/Microrans/actions/runs/38025181460.

## 2026-10-09 — Lot GCI : convergence en maillage (jalon A, point 1)

- Relance quotidienne (03:53 UTC). Vendredi, campagnes de moins de 7 jours : pas de
  campagne. CI verte au départ (cea2d8a).
- `microrans/gci.py` : procédure de Celik et al. (2008) (ordre apparent par point fixe,
  Richardson, GCI facteur 1.25, convergence oscillante signalée) ; `tests/test_gci.py` :
  exemple chiffré de l'article (p 1.53, φ_ext 6.1685, GCI 2.2 %), données exactes d'ordre 2
  en 2D / 3D, entrées refusées. Pas de preuve « échoue avant » possible (module nouveau).
- `tools/validation/gci_maillage.py` (12 calculs, cavité 128² la plus longue : 99 s) :
  cylindre Re = 20 C_d 2.0573 / 2.0374 / 2.0327, p 2.08, extrapolé 2.0312, GCI 0.09 % ;
  cavité u min −0.21151 / −0.21351 / −0.21387, p 2.47, extrapolé −0.21395, GCI 0.05 % ;
  conduite 3D 3.5670 / 3.5276 / 3.5177, p 1.99, extrapolé 3.514401 contre 3.514425 exact.
- Erreurs de ma part corrigées en cours : conduite d'abord avec r = (N1/N2)^(1/3) alors que
  seuls y et z sont raffinés (p 2.98 faux → dim = 2, p 1.99) ; tol 1e-11 jamais atteinte en
  3D (plancher ~1e-9) → tol 1e-9, erreur d'itération mesurée 2e-7.
- Trouvé : l'accord du README « C_d 2.037 contre 2.045, 0.6 % » dépend du rayon du domaine :
  R = 20 / 40 / 80 → 2.0801 / 2.0374 / 2.0195 ; extrapolé R → ∞ ≈ 2.007 (p 1.25,
  estimation). Écrit dans README § 6 (ligne du cylindre, nouvelle section « Incertitude de
  maillage »), limite 7, tutoriel § 6 (« Le domaine est-il assez grand ? », commandes
  vérifiées : 2.08 et 2.02), en-tête de l'exemple, glossaire (GCI). Cavité : u min s'éloigne
  de Ghia en raffinant (au point y = 0.4531 : −0.21095 / −0.21335 / −0.21383 contre −0.21090) ;
  impossible de trancher sans référence plus fine vérifiée (recherche en ligne : Fornberg
  1980 et valeurs spectrales de la cavité non vérifiables depuis l'environnement → non cités).
- Commit d5fa2d6 (04:46) ; suite 505 réussis / 2 ignorés (6.2 min) ; CI verte 04:56 :
  tests https://github.com/Kayoouu/Microrans/actions/runs/37885434071, exécutables
  https://github.com/Kayoouu/Microrans/actions/runs/37885435897. Rétro : skill § 2.4.

## 2026-10-08 — Lot F4 : textes et documentation (T1, T2, D5 à D8)

- Relance quotidienne (03:53 UTC). Jeudi : pas de campagnes. CI verte au départ (995af3e).
- T1 : « 2D et 3D » dans `microrans --help`, « À propos » (texte sorti dans
  `gui.app.about_text()`, paragraphe 3D), pyproject, description du fichier Windows
  (`packaging/version_info.txt`), docstring du paquet. T2 : message d'ouverture d'un cas 3D.
- D5 : vérifié d'abord : faces z en symétrie = `[boundary.back]` / `[boundary.front]`
  `type = "symmetry"` suffit ; `patch_types` seul → « Conditions aux limites manquantes ».
  README § 3 : extrait complet (cylindre extrudé) + variante symétrie, calculés par un test.
- D6 : tutoriel § 7 « Un cas 3D » (interface, ligne de commande, extrusion du cylindre).
  Mesuré : conduite 3.528 (+0.38 %, 406 it, 7.3 s), 16² : 3.567 (+1.50 %) ; cylindre
  extrudé 1 couche entre symétries : C_d 2.037 en 183 it (2D : 182 it) ; `fields.vtk` lu
  et coupé (x = 0.25) par la bibliothèque VTK 9.7 (U_x max 7.36) — ParaView lui-même non
  essayé (absent de la machine).
- D7 : glossaire (pavé / extrusion, hexaèdre / prisme, périodiques, plan de coupe) ;
  dépannage : 3 lignes (type inconnu, periodic sans effet, slice en 2D) + figures omises,
  extrusion impossible ; test : extraits cités = vrais messages.
- D8 : « un calcul = un cœur » vrai depuis P1 (cavité : 6.6 s CPU / 6.7 s mur). Cylindre
  RK3 + adjust_dt du § 3 : **1 780 s** aujourd'hui (audit 2 : 1 061 s, tableau : 949 s) ;
  ab.py temps e5deb38 (avant F1) contre l'arbre, t_end = 10 : 160.2 / 160.5 s, CPU = mur
  dans les deux cas (BLAS non parallèle sur ce cas, P1 sans effet) → pas de régression,
  variation de la machine (la cavité, elle, était plus rapide qu'hier). README : « 16 à
  30 min » avec les trois mesures. periodic d'un maillage importé : limite 6.
- 5 tests (`tests/test_docs_f4.py`), 5 « échoue avant : OK ».

## 2026-10-07 — Lot F3 : interface 3D, figures, sorties (P2, L7, L5, U15, U18, U19, U20)

- Relance quotidienne (03:53 UTC). Mercredi : pas de campagnes. CI verte au départ (53acaf5).
- P2 mesuré d'abord (cavité, défaut, 351 it, 4 cœurs, A/B alternés) : interface 34 à 46 s,
  sans la courbe de convergence 8.1 à 9.1 s, ligne de commande 9.6 s (démarrage et figures
  compris ; solveur 5.9 à 6.2 s). Fil de l'interface : 30 s de processeur contre 0.2 s sans
  courbe → la courbe (figure reconstruite toutes les 0.25 s, 0.15 à 0.5 s par tracé, verrou
  de Python tenu) bloquait le calcul. Trouvé en mesurant : un résidu nul tracé à 1e-300,
  axe de 1e-314 à 1e14 (convergence.png de la ligne de commande aussi : figure de la cavité
  illisible depuis toujours). Corrigé : `postprocess.log_values` (≤ 0 → non tracé, 4
  endroits) ; retracé quand le temps écoulé atteint 10 × le coût processeur du tracé (≤ 2 s),
  courbes mises à jour sans reconstruire la figure, ≤ 2000 points. Après : 8.9 à 9.6 s avec
  courbe contre 8.7 à 8.8 s sans.
- L7 : colonnes p, area, nx, ny (, nz), tau_x, tau_y (, tau_z) dans tous les CSV
  pariétaux (aire sur 360° en axisymétrique) ; Σ (p n + τ) A redonne C_d de pression et de
  frottement du résumé à 1e-10 (cylindre, sphère axisymétrique, conduite 3D, plaque
  compressible). Efforts non changés (choix : 0.08 % du C_d du cylindre, écart de
  discrétisation qui tend vers 0 ; ne pas changer les chiffres publiés pour cela).
- L5 : `[output] slice_axis` / `slice_value` (vérifiés avant calcul ; hors domaine :
  ATTENTION et figures omises) ; conduite carrée : section x ; noms d'axes ; figure moins
  large pour un domaine haut (1500 → 840 px).
- U20 : `microrans/stop.py` (fonction de test installée par la tâche de l'interface,
  `check_stop()` dans les boucles de `triangulate`) ; arrêt du maillage hybride 0.07 à
  1.5 s après la demande (avant 21.8 à 39 s), signal `stopped` (pas de message d'échec).
- U15 : sondes / lignes à 3 composantes (z = milieu) à l'extrusion et retour ; extrusion
  refusée tout de suite avec des options 2D seulement ; extrusion proposée en multi-blocs.
  U19 : profil par défaut à travers le domaine, bouton animation, zoom grisé en coupe x / y,
  légende de la vue 3D sous la vue, types de frontière en clair (`patch_label`). U18 :
  fichiers relatifs copiés à l'« Enregistrer sous » ailleurs, reprise en chemin absolu.
- Outil : `ab.py` compare les colonnes communes quand des colonnes sont ajoutées (avant :
  « DIFFÉRENT » sans détail) ; test ajouté.
- Vérifié : 8 tests (`tests/test_sorties_f3.py`), 8 « échoue avant : OK » ; `ab.py egalite`
  sur 6 exemples (cylindre, sphère axisymétrique, conduite 3D, plaque compressible, cavité,
  NACA SA) : tout identique au bit près sauf les colonnes ajoutées.

## 2026-10-06 — Lot F2 : messages (M13 à M22, U16, L6)

- Relance quotidienne (03:53 UTC), premier lot suivant le skill `lot`. Mardi : pas de
  campagnes de non-régression.
- Reproduction d'abord : `tools/audit/c16_messages_f2.py` (campagne 16, 17 cas). Constats
  en plus de l'audit : Gmsh binaire → « Erreur interne (KeyError 'Nodes') » (l'audit
  supposait un message obscur) ; clés compressibles en texte → erreur interne
  (UFuncTypeError).
- Corrections : `tomlio.read_text` (BOM, repli Windows-1252 avec ATTENTION) et `loads`
  (syntaxe TOML en français), utilisés par `load_config` et l'interface ;
  `mesh2d.mesh.check_patch_names` / `unknown_patch_type` (2D et 3D) ;
  `validate.missing_bc_message` (incompressible et compressible ; faces d'extrusion :
  symmetry ou [mesh.extrude] periodic, vérifié) ; `_Check._home` (clé mal placée) ;
  clés expert de [solver] vérifiées (nombres, entiers, bornes, choix, booléens) ;
  `build_solver` refuse 0 face intérieure ; `_error_text` (fichier existant, pas un
  dossier, « Factor is exactly singular ») ; `resolve_example` (dossier homonyme) ;
  `parse_points` (virgule décimale, U16) et sondes vérifiées avant le lancement ;
  résumé : bruit d'arrondi de U moyen → 0 (L6) ; trailing_edge hors NACA → ATTENTION ;
  `--steps-per-period` dans le message de la phase ; en-tête de mesh_naca_multi.
- Non fait (choix) : abréviations d'options (argparse) laissées actives ; seul le message
  de M19 change.
- Vérifié : 12 tests (`tests/test_messages.py`), 12 « échoue avant : OK » (echoue_avant,
  aucune preuve faible) ; `ab.py egalite` identique au bit près sur cavité, rampe M = 2,
  conduite 3D, filtre poreux, cylindre URANS (sondes) ; les 23 exemples de calcul passent
  la vérification ; campagne 16 après : chaque cas a un message en français avec choix
  ou suggestion.
- Campagnes relancées : 3c (12 clés « expert » dans un cas où elles servent, texte puis
  −1) : 24 / 24 erreurs claires avant calcul (audit : erreurs internes et acceptations
  silencieuses) ; 3b (toutes les clés numériques) : 88 erreurs claires, 4 acceptées en
  silence (dt, t_end invalides dans un cas stationnaire, où ils ne servent pas) →
  désormais vérifiés aussi en stationnaire (second commit, test complété) ; 3b refaite :
  92 / 92 erreurs claires.
- CI de a063d20 verte (tests 37412579973, exécutables 37412583026) ; suite après le second
  commit : 489 réussis, 2 ignorés.

## 2026-10-05 — Outils et automatismes de travail (demande de l'utilisateur)

- Demande : « améliore autonomement ton workflow », avant les lots quotidiens.
- Constats tirés des derniers lots : preuve « le test échoue avant » faite à la main
  (`git stash`, risque de perdre du travail) ; comparaisons avant / après et mesures
  (getrusage) réécrites à chaque fois ; suite lancée pendant l'édition de la doc (course
  avec test_reference_document_up_to_date) ; attente de la CI par boucles de sleep + MCP ;
  règles de CLAUDE.md (ruff, suite, pas de force, pas de nom de modèle, tomllib) vérifiées
  de mémoire ; aucune mesure estimé / réel alors que des délais sont annoncés.
- Fait : `tools/dev/` (suite.py, echoue_avant.py, ab.py egalite / temps, ci.py,
  avant_push.py, _commun.py) ; hook PreToolUse (Bash) avant poussée ; hook Stop étendu
  (travail non commité / non poussé) ; état de la CI au démarrage (SessionStart) ; skill
  `lot` (procédure) ; `bilan_lots.md` (estimé / réel, indicateur du jalon A : résultats
  faux silencieux par audit 8 → 3 → 2, campagnes de non-régression) ; routine mise à jour
  (suit le skill ; campagnes le lundi). Accès API : add_repo Kayoouu/Microrans (push), car
  `gh api` refusait le dépôt (ancien nom → chemin numérique refusé par le proxy).
- Essais : echoue_avant sur les tests de F1b contre 898cffa~1 : 3 « échoue avant : OK »,
  C17 « preuve faible » (KeyError avant l'égalité des champs : juste), test FMG préexistant
  « ne prouve pas » (juste). ab egalite : cavité identique ; conduite 3D avant / après C15 :
  coefficients ×9, champs identiques (déjà mesuré à la main). ab temps : cavité 200 it,
  B / A = 1.007. ci.py : état et artefacts du run 37263377558 relus.
- Défauts trouvés en essayant : ab avalait --ref avec la commande, et deux exécutions en
  erreur donnaient « identique » (corrigés) ; le hook prenait « git push » cité dans un
  texte pour une poussée et bloquait sa propre correction (motif limité à la position de
  commande ; correction faite avec l'outil Edit). Tests : tests/test_outils_dev.py (4).

## 2026-10-05 — Jalons A, B, C inscrits dans a_faire.md

- Question de l'utilisateur (2026-10-04) : délai pour un usage académique / pré-industriel.
  Réponse : A (2D académique crédible) fin octobre à mi-novembre 2026, B (3D académique,
  petite géométrie) janvier–février 2027, C (pré-industriel) pas atteignable avec
  l'architecture actuelle. Estimations, pas des mesures. Accord pour les inscrire :
  « oui écris ».
- Réordonnancement qui en découle : GCI et maillage en C + NASA TMR (jalon A) passent
  avant l'import Gmsh 3D et le multi-cœur (jalon B) ; ajout de l'audit 3 (critère du
  jalon A : plus de résultat faux silencieux) et d'un cas 3D turbulent comparé à des
  données publiées (jalon B). Compressible turbulent : seulement sur demande.
- Restes de l'estimation A après C15 et F1b (faits en 2 lots, estimés 2 à 3) : 9 à 16 lots.

## 2026-10-05 — Lot F1b : plantages et reprises

- Relance quotidienne (03:53 UTC). Un test par point, chacun vérifié en échec sur l'ancien
  code (`git stash push <fichiers>`).
- C16 : `perturbation_center` en 3D : [x, y] = tube selon z, ou [x, y, z] ; autre taille
  refusée (case.py, doc de la clé, reference_cas.md régénéré).
- C22 : `_freestream_change.rot` (sweep.py) ne tourne que les 2 premières composantes.
- C23 : `restart._interpolator` retire les axes d'épaisseur ≤ 1e-9 × taille avant
  Delaunay (couche unique au niveau grossier). Canal 3D, fmg_levels = 1, tol 1e-10 :
  écart 3.7e-8 avec le calcul sans FMG ; 2 629 it (+102 grossières) contre 3 321.
- C19 : cli.py `_ctrl_c_stops_cleanly` : 1er Ctrl-C = drapeau d'arrêt (fin d'itération,
  tous les fichiers, code 130), 2e = KeyboardInterrupt ; workers de balayage ignorent
  SIGINT. Campagne 11 : 3/3 cas avec checkpoint, résumé, champs, historique, CSV paroi,
  reprise ok ; balayage parallèle arrêté en 0.4 s, 2 points écrits. Windows non vérifié
  (test ignoré sous win32).
- C17 : état du pilotage gardé par le solveur (`_ctrl` : cfl, cfl_cap, prev, best, since,
  cuts, path, q_start, derniers relevés d'efforts), `_res0_count`, `_psi_frozen`, Γ du
  tourbillon que l'itération suivante lirait (calculé avant le résidu final, ou à la
  sauvegarde automatique) → `restart_state()` / `set_restart_state()` dans le checkpoint
  (méta JSON + tableaux `state_*`). Relevés monitor / monitor_tol sur `gi % 10` (avant
  `it % 10`, décalés à la reprise). Restauré seulement si stationnaire → stationnaire et
  signature (réglages hors max_iter/tol/monitor_tol/log_every, gaz, amont) inchangée ;
  sinon pilotage neuf (`restart.controller` dans summary.json). Vérifié : N + N = 2N au
  bit près (NACA 120+120, 90+90 fenêtre 50, arrêt sur efforts à 240 repris à 205, plaque
  limiter_freeze 20, rampe) ; calcul continu = ancien code au bit près (5 variantes) ;
  campagne 7 : 18/18 exemples exacts (Sod non découpable).
- Suite : 474 réussis, 1 ignoré (6 min 30 s). README (reprise, Ctrl-C), dépannage § 5,
  audit (statuts) mis à jour.

## 2026-10-04 — C15 : une seule vitesse de référence

- Demande : « La meilleure solution pour C15 » (choix délégué). Mesuré d'abord : 4 usages,
  2 conventions (1 pour ν et γ̇_ref ; vitesse imposée max OU vitesse initiale pour les
  coefficients) ; interface : 1 écrit. Seuls 2 exemples sans `reference_velocity` : cavité
  cubique (auto 1 = 1) et conduite carrée (auto 3 = **vitesse initiale**, arbitraire).
- Règle retenue (`choose_reference_velocity`, solver.py, utilisée par le solveur et par
  build_solver avant ν) : donnée > vitesse d'entrée (inlet U ou débit, farfield ;
  moyenne pondérée par l'aire, ×r en axisymétrique ; la plus grande + avertissement) >
  paroi mobile > 1. Entrée prioritaire sur la paroi : cylindre tournant → Re sur U∞.
  Reynolds sans vitesse imposée : avertissement. U_ref et origine dans le journal et
  summary.json (`reference_velocity_source`). Interface : champ vide = auto ; affichage
  de ν / Re dérivé avec la même règle.
- Vérifié : reynolds = 100 + entrée U = 2 → ν = 0.02 (avant 0.01, Re 200) ; campagne 6 sur
  22 exemples : interface = ligne de commande partout (hors chemins) ; ligne de commande
  avant / après : seuls les coefficients de la conduite changent (×1/9 ; champs identiques
  au bit près). T3A : C_l (≈ 5e-4) change de 1.7e-6 relatif entre l'audit 2 et maintenant :
  dû à P1 (ordre des sommes BLAS), identique au bit près avant / après C15 à BLAS égal.
- Tests : 3 nouveaux ; suite 468 réussis, 1 ignoré (5 min 35 s).

## 2026-10-04 — Lot F1 : résultats faux, calculs perdus

- Relance quotidienne (03:53 UTC). C15 laissé de côté : décision de convention posée à
  l'utilisateur, pas de réponse (le silence ne vaut pas accord).
- P1 : `microrans/__init__.py` fixe OMP / OPENBLAS / MKL / VECLIB à 1 avant l'import de
  NumPy (valeur utilisateur conservée, NUMBA_NUM_THREADS non touché : Numba garde 4 fils).
  Mesuré A/B/B/A sur 6 cas (cavité 2D, plaque compressible, cavité 32³, NACA SA 200 it,
  cylindre URANS t = 10, cavité 64³ 10 it) : aucun cas plus lent avec 1 fil ; CPU ÷ 4 sur
  plaque et cavité 32³. Deux calculs simultanés : plaque 9.1 / 9.5 s (avant 137.2 s),
  cavité 32³ 17.9 / 18.6 s (avant 104.0 s).
- C11 : dossiers de sortie `.resolve()` (case.py, compressible_case.py, sweep.py).
- C13 : `_load_extrude` compare aux noms `names.back/front`.
- C14 : `check_force_patches` avant les itérations (refus en 0.3 s).
- C18 : `_numbers` : « ; » (ou tabulation sans point) → virgule décimale. Première version
  (découpage sur les seules tabulations) écartée : une ligne .dat « 1.0 \t 2.0  3.0 »
  aurait été ignorée.
- C20 (avancé de F1b) : valeurs entières pour les clés de maillage balayées.
- C21 : `check_sweep_key` (nouvelle clé comparée aux avertissements de check_case) :
  refuse aussi une clé sans effet (mesh.nx sur un maillage en O, solver.cfl en
  incompressible) ; `bodies.0.radius` : refus clair (set_key ne traverse pas les listes).
- U14 : signature [mesh] / [domain] / [[bodies]] mémorisée au maillage ; remaillage annoncé.
- U17 : première version (flèches à l'échelle de |U| complet) écartée après avoir regardé
  la figure : l'écoulement secondaire réel de la cavité cubique (plan x = 0.5 : 11 % de
  |U|) devenait invisible. Retenu : rien sous 0.1 % de |U|, sinon échelle automatique +
  « flèches agrandies (max 11 % de |U|) » dans le titre.
- Tests : 11 nouveaux, chacun vérifié en échec sur l'ancien code ; suite 465 réussis,
  1 ignoré (5 min 33 s). Campagne 1 : 25 / 25 (avant 24 / 25).
- Campagnes 2 et 4 relancées : identiques à l'audit 2, sauf « extrusion cochée / décochée
  après maillage » (1 erreur → 0, effet de U14). Campagne 6 : canal interface = ligne de
  commande au bit près ; conduite toujours ×9 (C15). Exécutable local : 1 fil BLAS
  effectif. CI : tests 37177299915, executables 37177304448 (verts).

## 2026-10-04 — Audit 2 approfondi : cohérence des résultats, fichiers, arrêts

- Demande : « Faire ce qui a déjà était fait est quand même une bonne ideee mais n'hésite
  pas à approfondir l'audit ».
- Méthode : chercher les résultats faux par des contrôles sans référence extérieure (deux
  chemins qui doivent donner la même chose), puis les usages réels. Campagnes 6 à 15 dans
  `tools/audit/` (c6 à c15 ; c1 accepte `MICRORANS_EXE` pour l'exécutable).
- Constats les plus graves : C15 (vitesse de référence : C_d × 9 entre interface et ligne
  de commande sur conduite_carree_3d ; `reynolds = 100` + entrée U = 2 calculé à Re = 200
  sans avertissement), C18 (contour CSV « x;y » virgule décimale → 14 Go, processus tué),
  C21 (balayage d'une clé mal écrite accepté), C19 (Ctrl-C : rien d'écrit), P1 (BLAS
  4 fils : 2 calculs simultanés 137.2 s au lieu de 9.7 s).
- Vérifié juste : interface = ligne de commande au bit près (21 / 23) ; reprise exacte au bit
  près en incompressible et RK3 (pas en compressible implicite / NS : C17, convergé
  identique mais +14 % d'itérations) ; 2D = 3D une couche à 2e-6 près ; OpenFOAM
  structurellement correct ; .msh / .su2 aller-retour exact ; pression = intégration des
  CSV (frottement : 0.195 % d'écart sur le cylindre, composante normale incluse dans le
  résumé, ajouté à L7) ;
  exécutable = Python (24 / 25, même vitesse, pic mémoire 113 contre 158 Mo).
- README : la commande RK3 + adjust_dt du cylindre Re 100 a pris 1 061 s (17.7 min) sur
  machine libre, au-dessus des « 2 à 16 min » écrits (ajouté à D8).
- Pièges : un essai de contour CSV français sans limite mémoire a fait tuer un processus à
  14 Go (les scripts limitent maintenant à 4 Go) ; deux calculs simultanés faussent tous
  les chronométrages (P1) : un seul calcul à la fois pour mesurer.
- Lots F1 (avec P1, C15, C18, C21 en tête), F1b (plantages, reprises) ajoutés ; F2 à F4
  complétés ; la mesure « Numba multi-fil plus lent » est à refaire après P1.

## 2026-10-04 — Audit 2 : fouille bugs et expérience utilisateur

- Demande : « Avant de continuer le lot 3D, je pense que ce serait bien de faire une session
  fouille pour ses bugs, pour l'expérience utilisateur, ect ect ».
- 5 campagnes (scripts versionnés dans `tools/audit/`, sorties en scratchpad) :
  1. 25 exemples, commande d'en-tête copiée, dossier vide : 24 / 25 ; la polaire échoue au
     2e point (C11) ; durées conformes (canal 3D 23.6 s au 1er lancement = cache des
     polices de Matplotlib, 10.6 s ensuite).
  2. 25 exemples dans l'interface : aucun plantage ; canal_turbulent_3d calculé faux (C13 :
     C_d du fond 0.00791 au lieu de 0.008889, faces z devenues parois).
  3. 44 variantes invalides (36 correctes, 8 à reprendre) + 116 valeurs sur les clés
     numériques (M18 : clés expert non vérifiées, « erreur interne »).
  4. 38 scénarios 3D dans l'interface (+ 5 à part) : maillage périmé utilisé (U14), sondes
     / profils non convertis en 3D (U15), virgule décimale des sondes (U16).
  5. Relecture + 4 captures : vecteurs de bruit (|U_y|, |U_z| ≈ 7e-16) dessinés comme un
     écoulement secondaire (U17) ; textes périmés (T1, T2) ; doc 3D (D5 à D7).
- Pièges de la campagne : `set_combo` bloque les signaux Qt (deux faux constats évités en
  refaisant avec `setCurrentIndex`) ; une variante de ma part était fausse
  (`[physics] moment_center` : la clé est dans [output]) → devenue M16 (message sans la
  bonne section).
- Non testé : exécutables eux-mêmes (artefacts non téléchargeables), Windows, écran réel.
- Lots F1 à F4 placés avant l'import Gmsh 3D dans a_faire.md.

## 2026-10-03 — Lot #30 : écart transsonique NACA 0012 expliqué

- Demande : « Envoie la purée pour un lot entier ». Budget : une journée.
- Références : accès aux articles bloqué par le proxy (Stanford, scispace, arXiv, NASA
  GRC, su2code.github.io) ; non contourné. Valeurs trouvées seulement dans des résumés de
  moteur de recherche : Dolejší & Roskovec (DG hp-adaptatif, arXiv 2007.06840)
  C_l = 0.333, C_d = 0.02135 ; Vassberg & Jameson 2010 (profil pointu) « C_L ≈ 0.347 »,
  « C_D = 0.022453440 » ; workshop High-Order CFD : profil fermé −0.1036 (= le nôtre),
  chocs ≈ 0.6 et 0.35.
- Mesures (192 × 64 sauf mention, résidus < 1e-8) :
  - bord de fuite (K = 0.3) : closed 0.3337 / sharp 0.3343 / open 0.3460 ; 384 × 128 :
    0.3333 / 0.3340 / 0.3477. « ≈ 0.35 » = profil ouvert (AGARD).
  - limiteur : K = 0.05 → implicite 0.3139, RK3 0.3162 (96 × 32) : deux solutions ; K ≥ 0.1
    ou sans limiteur → une seule ; sans limiteur 0.3308 / 0.3332 / 0.3330 (96/192/384) ;
    K = 0.3 0.3308 / 0.3337 / 0.3333 ; dépassement C_p au choc 0.04 (K 0.05) → 0.23 (0.3)
    → 0.29 (sans) ; K = 0.1 : 0.10, C_l 0.3267 (96) / 0.3348 (192).
  - J'avais d'abord conclu à un effet géométrique (sharp −2.2 %) : faux, artefact de
    K = 0.05 (avec 0.3 : +0.2 %). Corrigé avant d'écrire la doc.
  - sans effet notable : 128 mailles radiales (−0.04 %), valeur de paroi des gradients
    extrapolée (+0.25 %, essai non retenu).
  - entropie parasite dans la 1re maille de paroi : 6.3e-3 (K 0.05), 3.8e-3 (sans limiteur),
    née au bord d'attaque ; amont < 3e-8. C_d +2 % (+0.0004) non expliqué (traînée parasite
    subsonique 384 × 128 : 0.00013, un tiers).
  - M = 0.5 : K = 0.05 abaisse C_l de 0.2-0.5 % et augmente la traînée parasite de 31-57 %.
  - méthode des panneaux (Hess-Smith, vérifiée Joukowski / Kármán-Trefftz) : C_l
    incompressible 0.15093 ; corrections de compressibilité trop dispersées (0.174-0.182 à
    M = 0.5) pour un contrôle fin.
- Fait : `trailing_edge = closed | open | sharp` (NACA, défaut inchangé, testé), exemple
  `venkat_k = 0.3`, test `test_transonic_example_limiter_threshold_matches_unlimited_solution`
  (22.6 s), figure régénérée, docs (compressible § 2, 3.5, 4, 5 ; README), E731 corrigée.
- Chronométré machine libre : exemple 192 × 64 50 s (452 it) contre 112 s (1 011 it) avec
  K = 0.05 ; 384 × 128 409 s (868 it).
- Commit 688df2a ; suite locale 454 réussis, 1 ignoré (6 min 37 s). CI tests verte
  (run 37145806547), exécutables verts (run 37145810874, Windows 11281804767, Linux
  11282345490).
- Environnement : `gh api` refusé pour ce dépôt (ancien nom → redirection par identifiant
  numérique refusée ; nouveau nom « non activé pour la session ») ; les outils MCP
  (owner Kayoouu, repo Claude-test) marchent : les utiliser pour suivre la CI.

## 2026-10-03 — Lot E4 : coupes x / y dans l'interface 3D

- Relance quotidienne (routine) ; CI verte au départ.
- Fait : `PlaneSlice` (`mesh3d/slice.py`) : cellules coupées repérées par le signe de
  x − c aux sommets, intersection des arêtes (tableaux par type : hexa 12 arêtes, prisme 9,
  pyramide 8, tétraèdre 6), points en double fusionnés (plan par un sommet), polygones
  d'aire nulle écartés, sommets rangés par angle autour du barycentre ; plan sur une face :
  cellule du dessus (comme ZSlice), face extrême haute : cellule du bord. `slice_mesh` :
  ZSlice pour z (inchangé), PlaneSlice pour x / y.
- Interface : « Plan de coupe (3D) » = axe (z / x / y) + cote ; vecteurs = composantes
  dans le plan ; vorticité = composante normale au plan (ω_x, ω_y, ω_z) ; axes nommés ;
  zoom sur les corps seulement en coupe z ; vue du maillage : plan dessiné en perspective.
  `_selftest` : coupe x de la conduite (titre « plan x = 0.25 », axe horizontal y).
- Vérifié : somme des aires = aire exacte de la section à 1e-15 près (pavé gradué, plans par
  les nœuds et les faces extrêmes ; extrusion autour d'un cylindre : épaisseur × longueur de
  la droite dans le maillage 2D ; 1 296 tétraèdres de Kuhn déformés ; 6 pyramides, plan par
  le sommet commun) ; coupe z PlaneSlice = ZSlice (mêmes cellules, mêmes aires). Coût 10⁶
  hexaèdres : 0.35 à 0.41 s (ZSlice 0.65 s).
- Captures regardées : conduite carrée x = cte (section, U_x max au centre), cavité cubique
  x = 0.5 (écoulement secondaire), y = 0.5 ω_y (antisymétrique par rapport à z = 0.5,
  attendu), vue du maillage avec le plan (plan gris discret mais visible).
- Défauts trouvés en route : numérotation des sommets cumulée par ligne au lieu de
  globalement (aire 4.13 au lieu de 3 : vue par le contrôle des aires) ; variable de boucle
  `w` qui écrasait la page Résultats (Qt : « QVBoxLayout already deleted », vue par les
  tests). Corrigés avant commit.
- Commit c1747e2 ; suite 452 réussis / 1 ignoré ; CI verte (tests 3.10 / 3.12 ; exécutables
  Windows et Linux par workflow_dispatch, run 37095760981, auto-test avec coupe x).

## 2026-10-02 — Lot E3 : VTK binaire

- Fait : `write_vtk(..., binary=True)` (VTK legacy BINARY, gros-boutiste, `>f8` points et
  champs, `>i4` connectivité ; en-têtes UTF-8 comme le texte), ancien texte gardé dans
  `_write_vtk_ascii` (identique octet pour octet à l'ancien code sur 5 maillages, polygones
  compris), `read_vtk` (texte et binaire), `[output] vtk_format = binary | ascii` (valeur
  inconnue refusée avant calcul), `write_mesh(binary=)`. Interface : clé conservée (le
  formulaire n'écrit que ses champs).
- Mesures côte à côte, mêmes champs (cavité cubique, U + 4 scalaires) : 10⁶ cellules
  14.0–15.1 s / 173 Mo → 0.31–0.35 s / 121 Mo ; 64³ 1.9 s / 48 Mo → 0.07 s / 32 Mo ; 32³
  5.6 → 4.0 Mo. Gain en taille limité (~30 %) : double précision gardée (exactitude).
- Vérifié avec le lecteur officiel VTK 9.7 (vtkUnstructuredGridReader, installé dans le
  conteneur, pas une dépendance) : triangles, quads, polygones (type 7), hexaèdres,
  prismes + hexa, vecteurs 2D complétés, noms accentués ; valeurs et points au bit près ;
  volumes VTK / solveur 1.7e-14 (2e-8 en texte).
- Défaut trouvé à la relecture du diff : nom de champ accentué (scalaire passif nommé par
  l'utilisateur) → UnicodeEncodeError en binaire (en-tête encodé ASCII) ; corrigé (UTF-8)
  et testé.
- Constat annexe : hexaèdres à faces gauches → volumes VTK ≠ volumes du solveur par cellule
  (proportionnel au gauchissement, total égal) ; nos maillages actuels ont des faces planes ;
  noté pour la tâche « import 3D ».
- Tests : `tests/test_vtk.py` (8), `test_case3d` / `test_mesh2d` relisent par `read_vtk` ;
  CI exécutables : en-tête « BINARY » vérifié sur le calcul 3D.
- Commit a4693bd ; CI verte (tests 3.10 / 3.12, exécutables Windows et Linux, run
  37076055233). Titre du commit « 40 fois » : vrai à 10⁶ cellules (40 à 49), 27 fois à 64³
  (corps du message exact ; historique non réécrit).

## 2026-10-02 — Lot E2 : distance à la paroi accélérée

- Profil (64³) : 91 % des cellules « incertaines » (test best ≤ d_k − R avec R = plus grand
  rayon de face), ~43 faces calculées chacune ; 28 s sur 37 dans le point le plus proche
  sur triangle. Pire : paroi à faces de tailles très différentes (cylindre extrudé sur un
  fond maillé) : 112 s pour 24 576 cellules, 207 s pour 64 179 (82 M paires).
- Fait : borne inférieure exacte par face (`_face_lower_bound` : écart au plan + écart dans
  le plan, marge 1e-9), arbre de boîtes englobantes commun 2D / 3D (`mesh2d/bvh.py`) à la
  place de query_ball_point, recherche k-d sur tous les cœurs (`workers=-1` : 18.8 s →
  8.3 s à 10⁶, même résultat). 2D : k-d + arbre de boîtes au lieu de tous les segments,
  égalités départagées comme avant (plus petit numéro).
- Essayé et rejeté : supprimer la recherche k-d (première estimation par descente vers la
  boîte la plus proche) → 64³ : 228 s (boîtes contenant le point, distance 0) et vecteurs
  différents aux égalités (plan diagonal de la cavité).
- Mesures côte à côte, même jour : distance 32³ 2.72 → 0.41 s, 64³ 34 → 3.7 s, 100³
  206 → 25.5 s ; calcul complet 10⁶ cellules 10 it : 375 → 195 s ; fields.vtk et
  history.csv identiques octet pour octet ; 2D 490 000 cellules 91 → 2.7 s.
- Tests : `tests/test_wall_distance.py` (force brute sur faces gauches, tailles de faces
  ×200, prismes + paroi courbe, 2D étirés, structure de l'arbre) ; ils passent tous par
  l'arbre de boîtes (vérifié). Avertissement « gros maillage » : préparation ~1 à 2 min à
  10⁶ (avant 3 à 5).

## 2026-10-02 — Mémoire persistante

- `CLAUDE.md` (consignes, préférences, pièges), `.claude/memoire/` (état, liste de travail,
  journal), hooks `.claude/settings.json` : SessionStart réinjecte `etat.md` et
  `a_faire.md` ; Stop bloque une fois si du code a été commité après la dernière mise à jour
  de la mémoire.
- `.gitignore` : `.claude/*` reste ignoré sauf `settings.json`, `memoire/`, `hooks/`.
- Autonomie : l'utilisateur a choisi « 1 lot par jour sauf exception » → routine
  `trig_01RCTjquBZw82GuKW83rPuSG`, tous les jours à 03h53 UTC dans cette session.
- Non vérifiable dans le tour : les hooks du projet ne sont chargés qu'au démarrage d'une
  session (ou relance du conteneur) ; scripts testés à la main (pipe-test), JSON validé.

## 2026-10-01 — Lot E : 3D dans l'exécutable (f08fb62, b289a91)

- Demande : « La 3D et le plus gros doit fonctionner coûte que coûte sur le .exe. Quitte à
  changer de format / de langage ». Changer de langage : écarté, mesure à l'appui
  (exe = Python à 1 % près sur 10⁶ cellules).
- Interface : type « Pavé 3D », cadre d'extrusion (case, z0, z1, nz, faces z périodiques /
  symétrie / parois / à régler), vecteurs à 3 composantes (`Vec2.set_dim`, `follow_dim`,
  `z_default` : raffinement z = 1, pas 0 — bug trouvé par le test : cas refusé « rapports
  > 0 »), colonne Uz des conditions limites, page Résultats : plan de coupe z, champ Uz,
  vue du maillage en perspective + coupe, plan hors domaine → message (ZSlice lève
  ValueError), messages du canevas repliés (textwrap).
- Tests : 3 tests d'interface 3D (formulaire pavé, case d'extrusion aller-retour, maillage
  + calcul + tracés) ; `_selftest` : conduite carrée 3D 128 cellules ; build.yml : calcul
  et maillage 3D par l'exe en CI (Windows et Linux verts).
- Mesures : 10⁶ cellules exe 461 s / 13.8 s par it / 3.09 Go ; Python 456 s / 13.6 s /
  3.18 Go ; la valeur publiée 8.5 s / it venait d'un jour où la machine était plus rapide →
  README, dépannage et avertissement donnent la fourchette 8.5 à 14 s. Interface 64³ :
  maillage 11.6 s, 3 it 65.5 s, figures < 1 s, 1.19 Go.
- Limite assumée : coupes z seulement (pour la conduite carrée, la section x = cte serait
  plus parlante) → tâche E4.

## 2026-10-01 — Lot D4 : 3D, périmètre réduit (1701163 → 2f818ee)

- D4.1 maillage 3D (Mesh3D hexa/prismes, pavé, extrusion) ; D4.2 opérateurs VF en
  dimension d ; D4.3 solveur incompressible 3D validé (conduite carrée : débit +0.38 % sur
  la série exacte) ; D4.4 turbulence + PIMPLE 3D (ABC, canal périodique identique au 2D et
  au 1D, conduite carrée turbulente SST : λ à 10 % de Blasius, pas d'écoulement secondaire —
  limite des modèles linéaires) ; D4.5 fichier de cas 3D, VTK 3D, sondes, reprise, efforts
  (A_ref = L_ref × étendue z, Cs, Cm autour de z), exemples, docs.
- Constats : extrusion multi-couches ≠ 2D (Rhie-Chow, Cd 2.17561 au lieu de 2.17575) et
  SIMPLE 2× plus lent ; une couche entre symétries = 2D exact. Résidu U_z plancher ~1e-9.
- Défauts de coût corrigés : distance à la paroi calculée deux fois (cache vidé par
  set_patch_types), géométrie des faces d'un bloc (5.2 Go → 1.6 Go par paquets), listes de
  query_ball_point (~5 Go) par paquets.

## 2026-10-01 — Audit utilisateur et lots 2 à 4 (1c07b07 → 283313e)

- Audit débutant / expert (`docs/audit_utilisateur.md`) : bugs critiques de l'interface,
  fautes de frappe signalées, valeurs impossibles refusées avant calcul, ligne de commande
  en français sans trace brute, interface (U1 à U13), tutoriel, dépannage, glossaire,
  référence des clés générée. Tous les points du tableau sont « corrigé ».

## 2026-09-30 — Lots D1 à D3 et extensions

- D1 noyaux Numba facultatifs (8ac9dbb, ~10 % de gain, multi-fil plus lent sur la VM) ;
  D2 solveur compressible en densité (Roe/HLLC, MUSCL, implicite SGS-GMRES, Sod, rampe,
  plaque, NACA transsonique : C_l ~4.5 % bas non expliqué) ; D3 solveur couplé
  pression-vitesse (1a79008).
- Scalaires passifs, non newtonien, zones poreuses, swirl, disques actuateurs, transition γ
  (Menter 2015), balayages parallèles, backends Intel / AMD, durcissement sécurité avant
  passage public, dépôt renommé Kayoouu/Microrans.

## 2026-09-29 — Socle

- 1D RANS/URANS (SA, k-ε, k-ω, SST), mailleur 2D, solveur 2D SIMPLE/PIMPLE, AMG, schémas en
  temps, interface PySide6, exécutables PyInstaller (macOS retiré ensuite), backend GPU
  (CuPy, non testé sur carte réelle), énergie + Boussinesq, lois de paroi, reprise,
  polaires, axisymétrique, FMG, sondes, débit / pression totale, animations, licence MIT.
