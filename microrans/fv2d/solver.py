"""Solveur incompressible RANS / URANS, volumes finis colocalisés, 2D et 3D (le nombre de
composantes de la vitesse est la dimension du maillage : mesh2d ou mesh3d). En 3D :
axisymétrique, rotation propre, disques actuateurs, zones poreuses et solveur couplé
indisponibles (refus explicite).

Algorithmes (à la manière d'OpenFOAM) :
- stationnaire : SIMPLE ou SIMPLEC (« consistent »), sous-relaxations U, p, turbulence ;
- instationnaire : PIMPLE (boucles externes + corrections PISO), schémas Euler implicite ou
  « backward » (BDF2), correction ddtCorr du flux.
Couplage vitesse-pression : forme OpenFOAM de l'interpolation de Rhie-Chow
(HbyA = H/a_P, flux φ = φ(HbyA) − (1/a_P)_f ∇p·S).

Conditions aux limites physiques par patch (type, à la manière de SU2) :
  wall      paroi adhérente (option U = [ux, uy] pour une paroi mobile)
  inlet     vitesse imposée U (constante ou expressions en x, y), turbulence amont ;
            ou débit imposé flow_rate = Q (normal à la frontière, profile = "uniform" ou
            "parabolic" ; par unité de profondeur en plan, total sur 360° en axisymétrique)
  pressure_inlet  pression totale imposée p0 : p = p0 − ½|U|² en entrée (p0 en sortie),
            U à gradient nul (totalPressure + pressureInletOutletVelocity d'OpenFOAM)
  outlet    pression imposée p (défaut 0), gradient nul pour U et la turbulence ; ou p_mean : seule
            la moyenne de p est imposée, son profil prolonge l'écoulement (conduite tournante :
            Coriolis veut une pression variable en travers, p uniforme déforme la sortie)
  symmetry  glissement (vitesse normale nulle)
  farfield  champ lointain : U∞ imposée en entrée, p∞ en sortie (selon le signe de U∞·n)
  axis      axe de révolution (axisymétrique) : comme symmetry, surface nulle
Les patches périodiques sont gérés par le maillage (pas de condition à donner).

Axisymétrique (axisymmetric=True ; x = axe, y = rayon, sans rotation propre) : géométrie
pondérée par r (voir fvm.py ; gradients dans le plan méridien) ; terme circonférentiel de la contrainte visqueuse
−τ_θθ/r = −2 ν_eff u_r / r² (implicite) ; taux de déformation complété par (u_r / r)².

Scalaires passifs (scalars = {nom: {diffusivity | schmidt, Sc_t, source, initial, scheme}}) :
∂c/∂t + ∇·(Uc) = ∇·((D + ν_t/Sc_t)∇c) + S ; conditions par patch : [boundary.<p>.scalars]
nom = valeur imposée (défaut 0 en entrée, gradient nul ailleurs), [boundary.<p>.scalar_flux]
nom = flux entrant. Fluides non newtoniens : viscosity = {model, …} (voir rheology.py).

Zones poreuses (porous = [{name, region, darcy | permeability, forchheimer, angle}, …]) :
perte de charge de Darcy-Forchheimer S = −(ν D + ½|U| F)·U (vitesse superficielle, comme
explicitPorositySource / DarcyForchheimer d'OpenFOAM et les milieux poreux de Fluent) ; D, F
tenseurs diagonaux dans les axes de la zone (angle) ; partie diagonale implicite.

Rotation propre (swirl = True, axisymétrique) : composante u_θ transportée,
∂u_θ/∂t + ∇·(U u_θ) = ∇·(ν_eff ∇u_θ) − (ν_eff/r² + (∂ν_eff/∂r)/r + u_r/r) u_θ + f_θ, et force
centrifuge u_θ²/r dans l'équation radiale. Disques actuateurs (actuator_disks) : force de
poussée (et couple, avec swirl) répartie dans une zone mince (hélice, éolienne, ventilateur).

Repère tournant (rotation = {omega, center}, 2D plan et 3D) : rotation.py. self.p est alors la pression
réduite ; la pression statique est static_p().
"""
from __future__ import annotations

import time
from dataclasses import dataclass, replace

import numpy as np

from ..linalg import array_module
from ..mesh2d.mesh import Mesh2D
from ..models import canonical_name, get_model
from .farfield import FarField, body_center
from .fvm import FVM, normalized_residual, residual_parts
from .rotation import RotatingFrame, check_gravity, relative_boundaries
from .turbulent_prandtl import default_pr_t, eddy_diffusivity
from .turbulent_prandtl import parse as parse_pr_t

BC_TYPES = ("wall", "inlet", "outlet", "symmetry", "farfield", "axis", "pressure_inlet")

# Schémas en temps. Limites de stabilité des schémas explicites (convection linearUpwind) :
# co_max = Courant convectif (mesuré sur le tourbillon de Taylor-Green advecté, avec marge :
# instabilité observée à 1.04 / 1.31 / 1.47 / 1.66 / 0.73 pour rk1..rk4 / ab2 ; rk1 est de
# plus faiblement instable en convection pure ; en théorie (von Neumann, 1D), linearUpwind :
# 1.00 / 1.17 / 1.38 / 0.49 pour rk2 / rk3 / rk4 / ab2, kappa = 1/3 : 0.87 / 1.62 / 1.74 /
# 0.58), dn_max = nombre de diffusion (théorie :
# intervalle réel de stabilité / 2 : 2, 2, 2.51, 2.79, 1).
TIME_SCHEMES = {
    "euler": dict(kind="implicit", order=1, label="Euler implicite (PIMPLE)"),
    "backward": dict(kind="implicit", order=2, label="BDF2 / backward (PIMPLE)"),
    "crankNicolson": dict(kind="implicit", order=2, label="Crank-Nicolson (PIMPLE)"),
    "rk1": dict(kind="explicit", order=1, co_max=0.5, dn_max=1.0, stages=1,
                label="Euler explicite + projection"),
    "rk2": dict(kind="explicit", order=2, co_max=0.85, dn_max=1.0, stages=2,
                label="RK2 (Heun, SSP) + projection"),
    "rk3": dict(kind="explicit", order=3, co_max=1.2, dn_max=1.25, stages=3,
                label="RK3 SSP (Shu-Osher) + projection"),
    "rk4": dict(kind="explicit", order=4, co_max=1.4, dn_max=1.39, stages=4,
                label="RK4 classique + projection"),
    "ab2": dict(kind="explicit", order=2, co_max=0.5, dn_max=0.5, stages=1,
                label="Adams-Bashforth 2 + projection"),
}
_ALIASES = {"bdf1": "euler", "implicit_euler": "euler", "bdf2": "backward",
            "cn": "crankNicolson", "cranknicolson": "crankNicolson", "crank-nicolson":
            "crankNicolson", "explicit_euler": "rk1", "heun": "rk2", "ssprk3": "rk3"}

# tableaux de Butcher (A strictement triangulaire inférieure, b, c)
RK_TABLES = {
    "rk1": ([[0.0]], [1.0], [0.0]),
    "rk2": ([[0.0, 0.0], [1.0, 0.0]], [0.5, 0.5], [0.0, 1.0]),
    "rk3": ([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.25, 0.25, 0.0]], [1 / 6, 1 / 6, 2 / 3],
            [0.0, 1.0, 0.5]),
    "rk4": ([[0.0, 0.0, 0.0, 0.0], [0.5, 0.0, 0.0, 0.0], [0.0, 0.5, 0.0, 0.0],
             [0.0, 0.0, 1.0, 0.0]], [1 / 6, 1 / 3, 1 / 3, 1 / 6], [0.0, 0.5, 0.5, 1.0]),
}


def canonical_time_scheme(name: str) -> str:
    if str(name).lower() == "auto":
        return "auto"
    key = _ALIASES.get(str(name).lower(), str(name))
    if key not in TIME_SCHEMES:
        low = {k.lower(): k for k in TIME_SCHEMES}
        key = low.get(key.lower(), key)
    if key not in TIME_SCHEMES:
        raise ValueError(f"Schéma en temps inconnu '{name}'. Choix : {list(TIME_SCHEMES)}")
    return key


@dataclass
class Settings:
    """Paramètres numériques (valeurs par défaut raisonnables pour débuter)."""
    # auto (couplé en 2D sauf exceptions, voir _choose_algorithm) | SIMPLE | SIMPLEC | coupled
    # (stationnaire ; sans effet en instationnaire)
    algorithm: str = "auto"
    relax_U: float | None = None          # None = auto : 0.9 (maillage ~orthogonal) / 0.7 ;
                                          # couplé : 1 (0.9 avec flottabilité)
    relax_p: float = 1.0                  # SIMPLE : ~0.3 ; SIMPLEC : 1
    relax_turb: float | None = None       # None = 0.8 ; 0.5 avec la correction de rotation
    # relaxation locale de la turbulence (stationnaire, 2026-12-22) : la sous-relaxation
    # implicite ajoute (1 − α)/α·a_P à la diagonale, soit un pas de pseudo-temps ∝ Δy²/ν_t dans
    # les mailles minces ; le long de la coupure de sillage d'un maillage en C (4e-5 corde),
    # la turbulence mettait des dizaines de milliers d'itérations à traverser le sillage.
    # Ajout borné par V·(taux convectif / relax_turb_cfl + |rot U| / 2.5 + 5 β*·ω en k-ω) : la
    # diffusion, linéaire et implicite, n'est plus freinée. Pas en k-ε : sans gain, et une
    # borne trop faible relaminarise le canal (mesuré). 0 : sous-relaxation uniforme partout.
    # Spalart-Allmaras : s'y ajoute SOURCE_RATE·S/ν̃, S la source explicite (C38).
    # None = 20 ; 0 avec la correction de rotation : au cœur d'un canal tournant, la vorticité absolue
    # est presque nulle et la production passe de 0 à 1.25 fois sa valeur pour une faible variation de
    # la vitesse ; avec la borne, la turbulence y oscille sans fin (résidus 1e-3, Re_b = 20 000)
    relax_turb_cfl: float | None = None
    # stationnaire pseudo-transitoire : pas de pseudo-temps global (remplace relax_U/relax_T ;
    # conseillé sur maillages très fins et étirés, voir README)
    pseudo_dt: float | None = None
    pseudo_cfl: float | None = None
    # upwind | linearUpwind | linearUpwindLimited | kappa : (1 − κ)·linearUpwind + κ·centré
    convection_U: str = "kappa"
    convection_turb: str = "upwind"
    convection_T: str = "kappa"
    # auto : 1/3 entre deux quadrangles ou hexaèdres, 0 (linearUpwind) ailleurs, où κ > 0 n'apporte
    # rien ou nuit (Poiseuille, tétraèdres, Re = 1000 : erreur × 5 et plus de convergence)
    convection_kappa: float | str = "auto"
    # température. 1 converge 3 à 5 fois plus vite en convection naturelle (de Vahl Davis,
    # SIMPLEC : Ra = 10³ 452 → 153 itérations, 10⁵ 264 → 85, 10⁶ 650 → 124, même Nu) mais
    # diverge sur une stratification stable (Ra = 10⁵, test_energy) : 0.9 par défaut avec
    # flottabilité. Sans elle (beta = 0) la température est un scalaire passif : 1 (canal
    # Re_τ = 2000, 48 mailles : 2 049 → 197 itérations). None : ce choix automatique
    relax_T: float | None = None
    # scalaires passifs : sans effet sur l'écoulement, donc sans sous-relaxation (la
    # relaxation implicite converge en O(N²) itérations quand la diffusion domine)
    relax_scalar: float = 1.0
    max_iter: int = 3000
    tol: float = 1e-5                     # résidus normalisés (OpenFOAM) de tous les champs
    # critère complémentaire (comme les moniteurs de Fluent) : arrêt quand chaque composante
    # des efforts des parois a varié de moins de monitor_tol (relatif à elle-même) entre les
    # deux bouts de la fenêtre de monitor_window itérations. Mesuré (2026-10-19, 24
    # historiques, monitor_tol 1e-5 à 1e-3) : erreur restante jusqu'à 2.8 × monitor_tol
    # (dérive lente) ; peut ne jamais se déclencher si une composante est nulle (C_l d'un
    # corps symétrique : cylindre Re 20, de 1e-5 à 1e-3) : l'arrêt se fait alors sur tol
    monitor_tol: float | None = None
    monitor_window: int = 100
    # garde-fou (C25, 2026-10-17 ; par composante depuis le 2026-12-22) : un arrêt sur les
    # résidus (tol) n'est accepté que si chaque composante de l'effort de chaque paroi est
    # restée à moins de forces_check (relatif) de sa valeur actuelle sur les monitor_window
    # dernières itérations (it/5 si le calcul est long, it/2 s'il est court). Sans lui, NACA
    # 0012 SA à tol = 1e-5 : efforts encore à 0.6 à 1.3 % de leur valeur finale ; avec, chaque
    # composante à 7e-5 au plus sur 11 historiques (norme et 100 it, avant : 2e-3).
    # 0 : désactivé ; sans paroi : sans effet.
    forces_check: float = 1e-4
    # solveurs linéaires (voir microrans.linalg) : auto | direct | amg | bicgstab | pyamg
    solver_p: str = "auto"                # auto : LU si < 20 000 cellules, sinon AMG + CG
    solver_U: str = "auto"                # auto : BiCGStab + Jacobi
    solver_turb: str = "auto"
    # instationnaire (voir TIME_SCHEMES)
    time_scheme: str = "auto"             # auto | euler | backward | crankNicolson | rk1..4 | ab2
    adjust_dt: bool = False               # pas de temps adaptatif (comme adjustTimeStep)
    max_co: float = 1.0                   # Courant visé si adjust_dt
    max_dt: float = float("inf")
    cn_theta: float | str = "auto"         # Crank-Nicolson : 0.5 (ordre 2) ; auto : plus là où
    #                                       0.5 est instable (_cn_weight, C61)
    # facteur χ de la dissipation de Rhie-Chow, c = χ·D(V/a_P) à l'état stationnaire (C55).
    # "auto" : 0.25 dans les quadrangles et hexaèdres, 1 dans les triangles, prismes, tétraèdres
    rhie_chow: float | str = "auto"
    # frottement (et flux) aux parois résolues : 2 = parabole, 1 = (φ_P − φ_paroi)/d (C55)
    wall_order: int = 2
    ddt_phi_coeff: float | None = 1.0     # correction ddtCorr (None = coefficient OpenFOAM)
    # traitement pariétal : resolved (y⁺ ≲ 1, défaut) | wall_function (loi de Spalding,
    # y⁺ ≈ 1 à 300 ; SA, k-ω, SST — pas le k-ε Launder-Sharma bas-Reynolds)
    wall_treatment: str = "resolved"
    # matériel : cpu (NumPy/SciPy) | cuda | rocm | intel (expérimental : microrans/backend.py)
    backend: str = "cpu"
    # CPU : noyaux Numba fusionnés (facultatifs, gain mesuré ~10 % : voir fv2d/kernels.py) ;
    # threads = fils de calcul (0 = tous les cœurs), mesurés plus lents que 1 ici
    numba: bool = False
    threads: int = 1
    n_outer: int = 2
    n_corr: int = 2
    # ν_t résolu à chaque itération externe : sinon en retard d'un pas, ordre 1 en temps (C54)
    turbulence_every_outer: bool = True
    # maillages non orthogonaux
    n_nonorth: int = 1                    # boucles de correction non orthogonale (pression)
    # limiteur ψ de la correction (1 = aucun, défaut depuis le 2026-10-16) ; ψ = 0.5 bloquait
    # les résidus sur maillage non orthogonal (NACA de l'exemple : p vers 1e-4 ; borne
    # ψ/(1−ψ)·|partie orthogonale| = 1 : correction différée aussi forte que la partie
    # implicite) ; sans limiteur : résidus à 1e-12, stable sur les 5 cas de
    # tools/validation/nonorth_limiteur.py (jusqu'à 78°).
    nonorth_limit: float = 1.0
    # gradient : auto | gauss | corrected ; auto : Green-Gauss, corrigé de l'asymétrie du
    # maillage (fv2d/gradient.py) là où il se trompe de plus de 1 à 3 % sur un champ linéaire
    # (triangles, hybride, tétraèdres, bord de fuite des profils en O…)
    gradient: str = "auto"


# équations dont l'inconnue doit rester positive (FVM.assemble, monotone). La correction non
# orthogonale explicite rendait ω et ε négatifs près des parois (ils y varient en 1/d²), donc
# ramenés à leur plancher, et ν_t s'emballait : k-ω et k-ε divergeaient autour du NACA de
# l'exemple, k-ε sur tétraèdres (C40) ; bornée comme dans FVM.assemble (C56)
POSITIVE = ("k", "eps", "omega")


def _solved(name, v):
    """Grandeur transportée par Step2D pour la variable `name` : g = 1/√ω pour ω, sinon elle-même.

    Près d'une paroi résolue, ω = 6ν/(βy²) : un schéma centré ne le suit pas (l'erreur, d'ordre 1, était de
    7 % sur le débit et 6 % sur la chaleur à y⁺ = 1.4, C66), alors que g y est linéaire, donc exact, avec
    g = 0 à la paroi (Kalitzin, Gould et Benton, 1996). L'état garde ω : modèles, reprise et sorties inchangés."""
    return 1.0 / array_module(v).sqrt(v) if name == "omega" else v


# relaxation locale, Spalart-Allmaras : part du taux S/ν̃ de la source explicite dans la borne.
# Une itération ne peut alors multiplier ν̃ que par 1 + 1/0.2 = 6 au plus. Sans elle, c_b2|∇ν̃|²
# (quadratique, explicite) emballait ν̃ derrière le bord de fuite : maillage en C, couplé,
# divergence à la 28e itération (R = 100 cordes) ou la 20e (α = 14°). Pas en k-ω ni en SST : k et
# ω, freinés différemment, faisaient diverger k-ω sur le NACA de l'exemple
SOURCE_RATE = 0.2
# k-ε stationnaire : itérations de SST au départ (× 4 avec SIMPLEC), start_from_sst
SST_START = 100
# stationnaire, sous-relaxations automatiques : baisse quand le calcul tourne en rond (_watch_cycle) : fenêtre
# (itérations), |U_n − U_début| / Σ|ΔU| au plus, baisse minimale du plus petit résidu, nombre de baisses.
# Mesuré sur 50 itérations : 0.13 à 0.15 dans un cycle (trou tournant 3D, 145 536 mailles, relax_p = 0.7), 0.98 à 1
# quand la convergence est lente mais régulière (canal périodique 3D, résidu × 0.8 en 50 itérations)
CYCLE_WINDOW, CYCLE_DRIFT, CYCLE_DROP, CYCLE_CUTS = 50, 0.3, 0.8, 3
# algorithm = "auto" : au-delà, SIMPLEC (factorisation LU : ~1 Go à 100 000 cellules)
AUTO_COUPLED_MAX = 100_000


def _copy_fields(v):
    """Copie d'un champ, d'un dictionnaire de champs ou d'une liste ; None : autre chose."""
    if isinstance(v, np.ndarray):
        return v.copy()
    if isinstance(v, dict) and all(isinstance(x, np.ndarray) for x in v.values()):
        return {k: x.copy() for k, x in v.items()}
    return list(v) if isinstance(v, list) else None


def _forces_settled(hist, thr: float, window: int, total: int = 0, full: bool = False,
                    floor: float = 0.0) -> bool:
    """Garde-fou de l'arrêt sur les résidus (C25) : chaque composante de l'effort de chaque
    paroi (hist : tableaux (parois, dim), un par itération) est restée à moins de thr de sa
    valeur actuelle, relativement à elle-même (au moins 3 % de l'effort de la paroi et 1e-3 ×
    le plus grand, pour une composante ou une paroi sans effort ; 1 % : cylindre sur
    triangles jamais arrêté, sa portance nulle attendue à 2e-6 près). Fenêtre : window itérations,
    ou n/5 si le calcul est long, au plus n/2. Écart maximal sur toute la fenêtre, pas entre
    ses deux bouts : au passage d'un extremum, les deux bouts se rejoignent (polaire NACA,
    12° : 8e-5 entre les bouts, efforts encore à 1.3e-3 du final).

    Avant le 2026-12-22 : norme de l'effort, 100 itérations. Sur un profil, C_l ≈ 35 C_d
    cachait la dérive de C_d (maillage en C, SIMPLEC, convergence lente : C_d annoncé à
    0.8 %, 12 288 cellules).

    Calcul repris (C31) : total = nombre d'itérations depuis le début, hist = historique
    relu ; full : départ de champs déjà calculés (balayage, multigrille, reprise sans
    historique) : fenêtre entière exigée, n/2 ne vaut rien quand les résidus sont bas dès
    la 1re itération.

    floor : effort sous lequel une variation est du bruit (1e-3 × frottement cumulé sans signe).
    Sans lui, un cylindre tournant centré, d'effort nul sur toutes les parois, n'était jamais
    déclaré convergé (résidus à 1e-16)."""
    n = max(total, len(hist))
    w = max(window, n // 5) if full else min(max(window, n // 5), n // 2)
    if w < 1 or len(hist) <= w:
        return False
    F = hist[-1]
    norm = np.linalg.norm(F, axis=1, keepdims=True)
    if not norm.max() > 0:
        return True
    scale = np.maximum(np.maximum(np.abs(F), 0.03 * norm), max(1e-3 * norm.max(), floor))
    dev = np.abs(np.stack(hist[-1 - w:]) - F).max(axis=0)
    return bool(np.max(dev / scale) < thr)


OSCILLATIONS = (
    "la vitesse change de sens à chaque pas de temps : calcul instable, ou Δt beaucoup trop grand ; "
    "efforts et champs ne sont pas fiables. Pistes : time_scheme = \"backward\", ou "
    "cn_theta = \"auto\" (défaut) ; Δt plus petit (Courant < 1)")


def _diverged(when: str, steady: bool = True) -> str:
    """Message de divergence avec des pistes (stationnaire : dans l'ordre d'efficacité
    observé, ex. mesh_naca_multi : upwind stable, relax_U = 0.5 et pseudo_cfl divergent)."""
    tips = ('démarrer en convection_U = "upwind", puis repasser en kappa et poursuivre '
            "(--continue, ou « Continuer le calcul précédent ») ; qualité du maillage (ligne "
            "« Maillage » en tête du calcul) ; conditions aux limites ; sous-relaxations plus "
            "faibles" if steady else
            "pas de temps plus petit ou adjust_dt = true ; qualité du maillage ; conditions aux "
            "limites")
    return (f"Le calcul a divergé {when} (vitesses infinies, non définies ou démesurées). "
            f"Pistes : {tips}.")


def _eval_expr(expr, x, y, z=None):
    """Formule en x, y (et z en 3D) du fichier de cas, évaluée sans risque : safe_expr.py."""
    from ..safe_expr import evaluate
    val = evaluate(expr, {"x": x, "y": y} if z is None else {"x": x, "y": y, "z": z})
    return np.broadcast_to(np.asarray(val, dtype=float), x.shape).copy()


def _xyz(points):
    """Coordonnées (x, y) ou (x, y, z) d'un tableau de points, pour _eval_expr."""
    return tuple(points[:, k] for k in range(points.shape[1]))


def choose_reference_velocity(given, mesh, boundaries, axisymmetric=False):
    """Vitesse de référence U_ref, une seule pour tout le cas : ν = U_ref L / Re,
    coefficients d'efforts (½ U_ref² A_ref), γ̇_ref des lois non newtoniennes, C_T des
    disques. Retourne (U_ref, origine, avertissement ou None).

    1. [physics] reference_velocity si elle est donnée ;
    2. sinon la vitesse d'entrée : moyenne (débitante) sur chaque frontière inlet (U ou
       débit) ou farfield, la plus grande s'il y en a plusieurs (avertissement) ;
    3. sinon la vitesse d'une paroi mobile (couvercle de cavité, Couette) ;
    4. sinon 1 (écoulement entraîné par une force ou une pression).
    Jamais la vitesse initiale (valeur de départ arbitraire). Avant (C15) : 1 pour
    ν = U L / Re, la plus grande vitesse imposée ou initiale pour les coefficients, 1 écrit
    par l'interface : C_d × 9 entre interface et ligne de commande sur la conduite carrée,
    reynolds = 100 avec une entrée à U = 2 calculé à Re = 200."""
    if given is not None:
        return float(given), "[physics] reference_velocity", None
    inflow, walls = {}, {}
    for p in mesh.patches:
        spec = boundaries.get(p.name)
        if not isinstance(spec, dict) or spec.get("type") not in ("inlet", "farfield", "wall"):
            continue
        sl = slice(p.start, p.start + p.size)
        w = np.asarray(mesh.magSf[sl], dtype=float)
        fc = mesh.face_centers[sl]
        if axisymmetric:
            w = w * np.maximum(fc[:, 1], 0.0)
        if w.sum() <= 0.0:
            continue
        if spec["type"] == "inlet" and "flow_rate" in spec:
            q = abs(float(spec["flow_rate"])) / (2.0 * np.pi if axisymmetric else 1.0)
            speed = q / w.sum()
        else:
            U = spec.get("U")
            if U is None or isinstance(U, str) or len(U) != fc.shape[1]:
                continue                        # erreur expliquée plus tard (_setup_bc)
            xyz = _xyz(fc)
            comps = [_eval_expr(c, *xyz) if isinstance(c, str) else np.full(len(fc), float(c))
                     for c in U]
            speed = float(np.sum(np.linalg.norm(np.column_stack(comps), axis=1) * w) / w.sum())
        if speed > 0.0:
            (walls if spec["type"] == "wall" else inflow)[p.name] = speed
    found = inflow or walls
    if not found:
        return 1.0, "défaut : aucune vitesse imposée", None
    name = max(found, key=found.get)
    uref = found[name]
    what = "vitesse de paroi" if found is walls else "vitesse d'entrée"
    others = {k: v for k, v in found.items() if abs(v - uref) > 1e-6 * uref}
    warn = None
    if others:
        listed = ", ".join(f"« {k} » {v:.4g}" for k, v in found.items())
        warn = (f"Plusieurs vitesses imposées ({listed}) : U_ref = {uref:.4g} (la plus "
                "grande) pour Re et les coefficients ; donner [physics] reference_velocity "
                "pour un autre choix.")
    return uref, f"{what} sur « {name} »", warn


def _vector(v, dim, what):
    """Vecteur à `dim` composantes ; un vecteur nul plus court est complété (valeurs par
    défaut (0, 0) du 2D)."""
    a = np.asarray(v, dtype=float).ravel()
    if len(a) == dim:
        return a
    if len(a) < dim and not np.any(a):
        return np.zeros(dim)
    raise ValueError(f"{what} = {list(a)} : {dim} composantes attendues (maillage "
                     f"{dim}D).")


def _active(a0) -> bool:
    """Terme temporel (ou pseudo-temporel) présent : scalaire non nul ou tableau par cellule."""
    return a0 is not None and (not isinstance(a0, (int, float)) or a0 != 0.0)


class FlowField2D:
    """Grandeurs du champ moyen utilisées par les modèles de turbulence."""

    def __init__(self, solver: "Solver2D", U, gradU):
        self.solver = solver
        self.U = U
        self.gradU = gradU               # gradU[:, i, j] = ∂u_i/∂x_j
        self._d2 = None
        self.W, self.radius = None, getattr(solver.fvm, "radius", None)

    def _wall_override(self, val):
        """Lois de paroi : dans les cellules pariétales, le gradient de Green-Gauss (vitesse
        nulle à la paroi, sous-couche non résolue) surestime fortement le cisaillement ; on
        le remplace par celui de la loi de paroi, u_τ²/(ν + κ u_τ y) (comme la production
        modifiée des cellules pariétales d'OpenFOAM)."""
        s = self.solver
        if not s.wall_function:
            return val
        mask, sw = s._wall_cell_shear()
        return s.xp.where(mask, sw, val)

    @property
    def strain(self):
        xp = self.solver.xp
        g = self.gradU
        if g.shape[1] == 2:
            s2 = 2 * g[:, 0, 0] ** 2 + 2 * g[:, 1, 1] ** 2 + (g[:, 0, 1] + g[:, 1, 0]) ** 2
        else:                                     # 2 S_ij S_ij = ½ Σ (g_ij + g_ji)²
            s2 = 0.5 * xp.sum((g + xp.swapaxes(g, 1, 2)) ** 2, axis=(1, 2))
        fvm, W, r = self.solver.fvm, self.W, self.radius
        if fvm.axisymmetric:
            s2 = s2 + 2 * (self.U[:, 1] / r) ** 2      # S_θθ = u_r / r
        gw = self._swirl_grad()
        if gw is not None:
            # 2 S_xθ² + 2 S_rθ² (× 2) : S_xθ = ½ ∂u_θ/∂x, S_rθ = ½ (∂u_θ/∂r − u_θ/r)
            W = self.solver.scalars["U_theta"] if W is None else W
            s2 = s2 + gw[:, 0] ** 2 + (gw[:, 1] - W / r) ** 2
        return self._wall_override(xp.sqrt(s2))

    def _swirl_grad(self):
        s = self.solver
        if not getattr(s, "swirl", False):
            return None
        if getattr(self, "_gw", None) is None:
            W = s.scalars["U_theta"]
            self._gw = s.fvm.grad(W, s.boundary_scalar("U_theta"))
        return self._gw

    @property
    def vorticity(self):
        xp = self.solver.xp
        g = self.gradU
        if g.shape[1] == 3:                       # |ω| = √(½ Σ (g_ij − g_ji)²)
            return self._wall_override(xp.sqrt(0.5 * xp.sum((g - xp.swapaxes(g, 1, 2)) ** 2,
                                                            axis=(1, 2))))
        wz = g[:, 1, 0] - g[:, 0, 1]
        gw = self._swirl_grad()
        if gw is not None:
            # |ω| complet : ω_x = ∂u_θ/∂r + u_θ/r, ω_r = −∂u_θ/∂x
            W = self.solver.scalars["U_theta"]
            return self._wall_override(xp.sqrt(wz ** 2 + (gw[:, 1] + W / self.solver.fvm.radius)
                                               ** 2 + gw[:, 0] ** 2))
        return self._wall_override(xp.abs(wz))

    @property
    def absolute_vorticity(self):
        """|rot U| dans le repère fixe : |rot U + 2Ω|. Les modèles doivent voir celle-ci : au repos
        dans le repère fixe, un fluide a une vorticité relative −2Ω, qui ne produit rien."""
        rot = self.solver.rot
        if rot is None:
            return self.vorticity
        g = self.gradU + rot.spin()
        w = g - self.solver.xp.swapaxes(g, 1, 2)
        return self._wall_override(self.solver.xp.sqrt(0.5 * self.solver.xp.sum(w ** 2, axis=(1, 2))))

    def rotation_factor(self, scale, c_r2, c_r1=1.0, c_r3=1.0):
        """Fonction f_rotation de Spalart et Shur (1997) : multiplie la production de turbulence, > 1 si
        la rotation (du repère ou des lignes de courant) la déstabilise, < 1 si elle la stabilise.

        f = (1 + c_r1) · 2r*/(1 + r*) · [1 − c_r3 atan(c_r2 r̃)] − c_r1 ;  r* = S/W ;
        r̃ = 2 W_ik S_jk (DS_ij/Dt) / `scale(S², W²)`, W_ij et DS_ij/Dt vus du repère fixe :
        DS/Dt = U·∇S + [Ω×]S − S[Ω×]. Terme ∂S/∂t négligé en instationnaire."""
        s, xp = self.solver, self.solver.xp
        g = self.gradU
        S = 0.5 * (g + xp.swapaxes(g, 1, 2))
        fvm, n = s.fvm, (s.fvm.nc, -1)
        flat = S.reshape(n)
        fi = fvm.interp(flat)
        E = xp.stack([fvm.sum_faces(s.F_i * fi[:, k], s.F_b * flat[fvm.Pb, k])
                      for k in range(flat.shape[1])], axis=1)
        E = E - fvm.sum_faces(s.F_i, s.F_b)[:, None] * flat           # U·∇S, ∇·U = 0 à l'itération près
        E = (E / fvm.V[:, None]).reshape(S.shape)
        if s.rot is not None:
            A = s.rot.spin()
            g = g + A
            AS = xp.einsum("ij,njk->nik", A, S)
            E = E + AS + xp.swapaxes(AS, 1, 2)
        W = 0.5 * (g - xp.swapaxes(g, 1, 2))
        S2, W2 = 2.0 * xp.sum(S * S, axis=(1, 2)), 2.0 * xp.sum(W * W, axis=(1, 2))
        num = 2.0 * xp.sum(xp.einsum("nik,njk->nij", W, S) * E, axis=(1, 2))
        sm, wm = xp.sqrt(S2), xp.sqrt(W2)
        r = num / xp.maximum(scale(S2, W2), 1e-300)
        f = (1.0 + c_r1) * 2.0 * sm / xp.maximum(sm + wm, 1e-300) * (
            1.0 - c_r3 * xp.arctan(c_r2 * r)) - c_r1
        if s.wall_function:                       # mailles de paroi : loi de paroi, sans correction
            f = xp.where(s._wall_cell_shear()[0], 1.0, f)
        return f

    def buoyancy_production(self, k, w, nut, beta_star, c_theta):
        """G_k = −β g_i u_i'T', travail de la flottabilité turbulente ; g : pesanteur, ou centrifuge et pesanteur
        dans un repère tournant. Flux de chaleur turbulent : gradient généralisé (Daly et Harlow),
        u_i'T' = −C_θ k/ε u_i'u_j' ∂T/∂x_j, u_i'u_j' = ⅔ k δ_ij − 2 ν_t S_ij, ε = β* k ω. Le gradient simple
        (ν_t/Pr_t ∇T) donnerait 0 le long d'une paroi parallèle à g. None sans flottabilité."""
        s, xp = self.solver, self.solver.xp
        e = s.energy
        if e is None or not e.get("beta"):
            return None
        g = (s._potential_gradient()[1] if s.rot is not None
             else xp.asarray(np.asarray(e["gravity"], dtype=float))[None, :])
        dT = s.fvm.grad(s.T, s.boundary_T(s.T))
        G = self.gradU
        shear = xp.sum(g * (xp.einsum("nij,nj->ni", G, dT) + xp.einsum("nji,nj->ni", G, dT)), axis=1)
        out = float(e["beta"]) * c_theta / beta_star / w * (
            (2.0 / 3.0) * k * xp.sum(g * dT, axis=1) - nut * shear)
        if s.wall_function:                       # ∇T des mailles de paroi : faux avec les lois de paroi
            out = xp.where(s._wall_cell_shear()[0], 0.0, out)
        return out

    @property
    def second_derivative_sq(self):
        """Σ (∂²uᵢ/∂xⱼ∂xₖ)² (terme E du k-ε). Le gradient des gradients de maille H enjambe la maille elle-même :
        trop faible au coude du profil, y⁺ ≈ 10, c'était la plus forte erreur du modèle près d'une paroi (C69).
        Dans la direction d̂ de chaque face, son carré est remplacé par celui de la pente entre les deux
        centres : Σ_f a_f (|ΔG/d|² − |H·d̂|²), a_f = S_f·r_f/V (Σ a_f d̂d̂ = 1 sur maillage orthogonal)."""
        if self._d2 is None:
            s, xp = self.solver, self.solver.xp
            fvm, P, N, Pb, n = s.fvm, s.fvm.P, s.fvm.N, s.fvm.Pb, s.fvm.nb_hat
            if not getattr(s.model, "compact_terms", True):               # avant C69
                self._d2 = sum(xp.sum(fvm.grad(G, G[Pb]) ** 2, axis=1)
                               for G in (self.gradU[:, i, j] for i in range(s.dim) for j in range(s.dim)))
                return self._d2
            d, size, aP, aN, ab = fvm.slope_shares()
            # frontière, valeur imposée : parabole passant par u_b et u_P, de pente ∇u_P·n en P ; symétrie :
            # pente (u_b − u_P)/d ; gradient nul (sortie) : H gardé
            ab = xp.where(s.kindU == 1, 0.0, ab)
            twice = (xp.where(s.kindU == 0, 2.0, 1.0) / fvm.dperp ** 2)[:, None]
            slope = twice * (s.boundary_U(self.U) - self.U[Pb]
                             - xp.einsum("nij,nj->ni", self.gradU[Pb], fvm.rb))
            tot = xp.zeros(fvm.nc)
            for i in range(s.dim):
                for j in range(s.dim):
                    G = self.gradU[:, i, j]
                    H = fvm.grad(G, G[Pb])
                    D2 = ((G[N] - G[P]) / size) ** 2
                    tot = (tot + xp.sum(H ** 2, axis=1)
                           + fvm._sum(P, aP * (D2 - xp.sum(H[P] * d, axis=1) ** 2))
                           + fvm._sum(N, aN * (D2 - xp.sum(H[N] * d, axis=1) ** 2))
                           + fvm._sum_b(ab * ((slope[:, i] * n[:, j]) ** 2 - xp.sum(H[Pb] * n, axis=1) ** 2)))
            self._d2 = xp.maximum(tot, 0.0)
        return self._d2


class Ops2D:
    """Gradients pour les modèles (valeur pariétale imposée, gradient nul ailleurs)."""

    def __init__(self, solver: "Solver2D"):
        self.s = solver

    def _grad(self, f, name):
        xp = self.s.xp
        s = self.s
        if name == "omega":                       # ∇ω = −2 g⁻³ ∇g, g = 1/√ω (voir _solved)
            g = _solved(name, f)
            return (-2.0 * f / g)[:, None] * s.fvm.grad(g, s.boundary_g(g))
        fb = f[s.fvm.Pb].copy()
        if name is not None and xp.any(s.is_wall) and not (
                s.wall_function and name in ("k", "sqrt_k")):
            base = "k" if name == "sqrt_k" else name
            wv = s.model.wall_value(base, s.fvm.dperp[s.is_wall])
            fb[s.is_wall] = xp.sqrt(xp.maximum(wv, 0.0)) if name == "sqrt_k" else wv
            return s.fvm.grad(f, s.fvm.face_values(f, fb, ~s.is_wall))
        return s.fvm.grad(f, s.fvm.face_values(f, fb, xp.ones(len(fb), dtype=bool)))

    def grad_sq(self, f, name=None):
        xp = self.s.xp
        return xp.sum(self._grad(f, name) ** 2, axis=1)

    def grad_dot(self, f, g, fname=None, gname=None):
        xp = self.s.xp
        return xp.sum(self._grad(f, fname) * self._grad(g, gname), axis=1)


class Step2D:
    """Résolution implicite d'une équation de transport de turbulence en 2D."""

    def __init__(self, solver: "Solver2D", a0: float, hist: dict, relax: float, flow=None):
        self.s, self.a0, self.hist, self.relax = solver, a0, hist, relax
        self.nu = solver.model.nu
        self._bound = None
        cfl = solver.settings.relax_turb_cfl
        if relax < 1.0 and cfl and "eps" not in solver.state:
            _, _, conv, _ = solver.courant(1.0)
            omega = (solver.flow() if flow is None else flow).vorticity
            rate = conv / cfl + solver.xp.abs(omega) / 2.5
            if "omega" in solver.state:                # échelle de temps ε/k = β*·ω
                rate = rate + 0.45 * solver.state["omega"]
            self._bound = solver.fvm.V * rate

    def _g_sources(self, w, g, g_b, grad, gamma, source, sink):
        """Équation de ω multipliée par −g³/2 : ∂g/∂t + U·∇g = ∇·(Γ∇g) − 3Γ|∇g|²/g − (g³/2)(S − Dω),
        S − Dω : sources du modèle (βω² y devient β/(2g)). Renvoie source et puits de g (Newton, ≥ 0), puis
        3Γ|∇g|²/g, à répartir sur les faces (FVM.downhill) : calculé avec les voisines de l'itération
        précédente, il faisait osciller ω sans fin au bord d'attaque d'une plaque (SST, y⁺ < 0.3).

        À un minimum de g, ∇g calculé par les faces n'est pas nul, et 1/g vidait la maille sans frein (ω infini
        dans le sillage d'un profil, k-ω) : |∇g| est borné par 2 fois la plus forte pente descendante."""
        xp = self.s.xp
        q = source - sink * w
        newton = xp.maximum(sink + 1.5 * g ** 2 * q, 0.0)
        src = newton * g - 0.5 * g * g * g * q      # pas g ** 3 : arrondi différent selon le processeur
        slope2 = xp.minimum(xp.sum(grad ** 2, axis=1), 4.0 * self.s.fvm.descent(g, g_b, grad) ** 2)
        return xp.maximum(src, 0.0), newton + xp.maximum(-src, 0.0) / g, 3.0 * gamma * slope2 / g

    def solve(self, name, gamma, source, sink, model=None, root=None):
        """root = (Γ₀, φ connu) : part de Γ (ν, k du k-ε) qui diffuse comme 2√φ∇·(Γ₀∇√φ), FVM.root_diffusion."""
        xp = self.s.xp
        s = self.s
        fvm = s.fvm
        phi = _solved(name, s.state[name])        # ω : g = 1/√ω
        bc = s.solved_bc(name)
        # ν_t aux faces : voir nut_faces (SA diffuse ν̃, linéaire près de la paroi)
        gam_i = fvm.interp(gamma) if name == "nu_tilde" else self.nu + s.nut_faces(gamma - self.nu)
        gam_b = gamma[fvm.Pb]
        if root is not None:
            gam_i, gam_b = gam_i - root[0], gam_b - root[0]
        # gradient : correction non orthogonale et/ou convection linearUpwind(Limited)
        # (auparavant ignoré sur maillage orthogonal : linearUpwind y retombait sur upwind)
        scheme = s.settings.convection_turb
        near_b = bc[0] * phi[fvm.Pb] + bc[1]      # sans extrapolation : φ_P si gradient nul
        phib = fvm.face_values(phi, near_b, bc[0] != 0.0)
        grad = None if fvm.orthogonal and scheme == "upwind" and name != "omega" \
            else fvm.grad(phi, phib)
        if name == "omega":
            source, sink, stretch = self._g_sources(s.state[name], phi, near_b, grad, gamma, source, sink)
        gconv = fvm.limit_grad(phi, grad, phib) if scheme == "linearUpwindLimited" else None
        diag, up, lo, rhs = fvm.assemble(s.F_i, s.F_b, gam_i, gam_b, bc, grad_phi=grad,
                                         scheme=scheme, bounded=s.steady, phi=phi,
                                         nonorth_limit=s.settings.nonorth_limit,
                                         grad_conv=gconv, monotone=name in POSITIVE,
                                         tangent=True, walls=s.is_wall)
        if root is not None:
            grad_s = None if fvm.orthogonal else s.model.ops._grad(xp.sqrt(root[1]), "sqrt_" + name)
            add = fvm.root_diffusion(*root, bc, grad_s, s.settings.nonorth_limit, s.is_wall)
            diag, up, lo, rhs = diag + add[0], up + add[1], lo + add[2], rhs + add[3]
        V = fvm.V
        rhs += xp.asarray(source) * V
        diag += xp.asarray(sink) * V
        if name == "omega":
            add = fvm.downhill(stretch * V, phi, near_b)
            diag, up, lo, rhs = diag + add[0], up + add[1], lo + add[2], rhs + add[3]
        if _active(self.a0):
            diag += self.a0 * V
            rhs -= self.hist[name] * V
        if self.relax < 1.0:
            extra = (1.0 - self.relax) / self.relax * diag
            if self._bound is not None:
                bound = self._bound
                if name == "nu_tilde" and _active(source):
                    bound = bound + SOURCE_RATE * V * xp.asarray(source) / xp.maximum(phi, 1e-300)
                extra = xp.minimum(extra, bound)
            rhs += extra * phi
            diag = diag + extra
        if s.wall_function and name == "omega":
            # valeur imposée dans les cellules pariétales (ligne de matrice remplacée)
            mask, val = s._omega_wall_cells()
            up = xp.where(mask[fvm.P], 0.0, up)
            lo = xp.where(mask[fvm.N], 0.0, lo)
            rhs = xp.where(mask, diag * _solved(name, val), rhs)
        A = fvm.matrix(diag, up, lo)
        ref = s.freestream.get(name, 0.0)
        s.residuals_now[name] = normalized_residual(A, phi, rhs, _solved(name, ref) if ref else 0.0)
        rtol = 0.1 if s.steady else 1e-4
        if name in POSITIVE:
            # φ = taille·y, équation de chaque maille divisée par diag·taille : la tolérance porte
            # sur l'erreur relative de chaque maille. Sur A·φ = b, elle porte sur la norme de b, donc
            # sur les mailles de paroi (ω : 1e7, contre 1 au bord de la couche limite) : ω y tombait
            # à son plancher, ν_t montait à 1e6 ν et k-ω ou k-ε divergeaient (C58). Tolérance 0.01 :
            # temps + 2 % par itération, 8 % d'itérations en moins qu'à 0.1 (NACA, k-ω, 128 mailles)
            size = xp.maximum(phi, (rhs - fvm._sum(fvm.P, up * phi[fvm.N])
                                    - fvm._sum(fvm.N, lo * phi[fvm.P])) / diag)
            size = xp.maximum(size, 1e-300)
            row = 1.0 / (diag * size)
            A = fvm.matrix(xp.ones_like(diag), up * size[fvm.N] * row[fvm.P],
                           lo * size[fvm.P] * row[fvm.N])
            new = size * fvm.lin.solve(A, rhs * row, phi / size, s.settings.solver_turb,
                                       rtol=min(rtol, 0.01), tag=name)
        else:
            new = fvm.lin.solve(A, rhs, phi, s.settings.solver_turb, rtol=rtol, tag=name)
        if name == "omega":
            new = 1.0 / xp.maximum(new, 0.01 * phi) ** 2     # jamais 0 (système résolu à une tolérance près)
        floor = s.model.floors.get(name)
        if floor is not None:
            new = xp.maximum(new, floor)
        return new


class Solver2D:
    """Écoulement incompressible 2D (ρ = 1, grandeurs cinématiques)."""

    def __init__(self, mesh: Mesh2D, nu: float, boundaries: dict, model: str = "laminar",
                 model_options: dict | None = None, body_force=(0.0, 0.0),
                 initial_U=(0.0, 0.0), turbulence_inflow: dict | None = None,
                 settings: Settings | None = None, reference_velocity: float | None = None,
                 energy: dict | None = None, axisymmetric: bool = False,
                 viscosity: dict | None = None, scalars: dict | None = None,
                 porous: list | None = None, swirl=False, actuator_disks: list | None = None,
                 rotation: dict | None = None):
        self.mesh = mesh
        self.dim = dim = int(getattr(mesh, "dim", 2))
        self.axisymmetric = bool(axisymmetric)
        if dim == 3:
            unavailable = [lab for lab, on in (
                ("axisymétrique", axisymmetric), ("rotation propre (swirl)", swirl),
                ("zones poreuses", porous), ("disques actuateurs", actuator_disks),
                ("solveur couplé (algorithm = \"coupled\")",
                 (settings or Settings()).algorithm.upper() == "COUPLED")) if on]
            if unavailable:
                raise ValueError("Maillage 3D : " + ", ".join(unavailable) + " disponible(s) "
                                 "en 2D seulement.")
        # thermique (optionnelle) : Pr, Pr_t (nombre ou formule), beta (Boussinesq), T_ref, gravity, T0, source
        self.energy = None if energy is None else {
            "Pr": 0.71, "Pr_t": None, "beta": 0.0, "T_ref": 0.0,
            "gravity": (0.0, -9.81) if dim == 2 else (0.0, -9.81, 0.0), **energy}
        if self.energy is not None:
            pr_t = self.energy["Pr_t"]              # formule ou nombre ; défaut selon le modèle
            self.energy["Pr_t"] = (default_pr_t(canonical_name(model)) if pr_t is None
                                   else parse_pr_t(pr_t, "[energy] Pr_t"))
            self.energy["gravity"] = tuple(_vector(self.energy["gravity"], dim,
                                                   "[energy] gravity"))
            if rotation:
                self.energy["gravity"] = check_gravity(energy, rotation, dim)
        self.nu = float(nu)
        self._near_wall = None                # faces proches des parois (nut_faces)
        self.nu_lam = self.nu                 # viscosité moléculaire (champ si non newtonien)
        self.nu_relax, self.nu_started = {}, False      # _relax_viscosity, _update_viscosity
        self.rheology = None
        self.settings = replace(settings) if settings else Settings()      # copie : complétés
        self.scalar_specs = self._scalar_specs(scalars or {})
        # rotation propre : u_θ transportée comme un scalaire particulier (même stockage :
        # reprise, historique, sondes, moyennes et animations sans code supplémentaire)
        self.swirl = bool(swirl)
        if self.swirl:
            if not self.axisymmetric:
                raise ValueError("swirl (rotation propre) : uniquement en axisymétrique.")
            init = swirl.get("initial", 0.0) if isinstance(swirl, dict) else 0.0
            self.scalar_specs["U_theta"] = {"swirl": True, "initial": init, "source": 0.0,
                                            "diffusivity": 0.0, "Sc_t": 1.0,
                                            "scheme": self.settings.convection_U}
        # force volumique : constante (fx, fy) ou fonction du temps t -> (fx, fy)
        self.body_force = (body_force if callable(body_force)
                           else _vector(body_force, dim, "[physics] body_force"))
        U_init = None                       # champ initial par cellule (formules en x, y, z)
        if not np.isscalar(initial_U) and any(isinstance(c, str) for c in initial_U):
            if len(initial_U) != dim:
                raise ValueError(f"[initial] U = {list(initial_U)} : {dim} composantes "
                                 f"attendues (maillage {dim}D).")
            xyz = _xyz(mesh.cell_centers)
            U_init = np.column_stack([_eval_expr(c, *xyz) if isinstance(c, str)
                                      else np.full(len(xyz[0]), float(c)) for c in initial_U])
            initial_U = np.zeros(dim)
        initial_U = _vector(initial_U, dim, "[initial] U")
        self._t_eval = 0.0
        names = [p.name for p in mesh.patches]
        periodic = {q for pair in getattr(mesh, "periodic_pairs", []) for q in pair[:2]}
        extra = [k for k in boundaries if k not in names and k not in periodic]
        missing = [n for n in names if n not in boundaries]
        if missing:
            from .validate import _suggest, missing_bc_message
            hint = "".join(f" ; [boundary.{e}] ne correspond à aucune frontière"
                           f"{_suggest(e, missing)}" for e in extra)
            raise ValueError(missing_bc_message(missing, BC_TYPES, hint))
        if extra:
            import warnings

            from .validate import CaseWarning, _suggest
            for e in extra:
                warnings.warn(f"[boundary.{e}] : aucune frontière « {e} » dans le maillage "
                              f"(frontières : {', '.join(names)}), condition ignorée"
                              f"{_suggest(e, names)}", CaseWarning, stacklevel=2)
        types = {}
        for name, spec in boundaries.items():
            if spec["type"] not in BC_TYPES:
                raise ValueError(f"Type de condition inconnu '{spec['type']}' ({name}). "
                                 f"Choix : {BC_TYPES}")
            types[name] = {"wall": "wall", "symmetry": "symmetry",
                           "axis": "symmetry"}.get(spec["type"], "patch")
        mesh.set_patch_types({k: v for k, v in types.items() if k in mesh.patch_types})
        self.boundaries = boundaries
        if self.axisymmetric:
            radial = [abs(float(np.asarray(body_force, float)[1]))
                      if not callable(body_force) else 0.0]
            if self.energy is not None and self.energy.get("beta"):
                radial.append(abs(float(self.energy["gravity"][1])))
            if max(radial) > 0.0:
                raise ValueError("Axisymétrique : la force volumique et la gravité doivent être "
                                 "portées par l'axe x (composante radiale y nulle).")
        if rotation and self.axisymmetric:
            raise ValueError("[rotation] : pas en axisymétrique ; pour un écoulement tournant autour de "
                             "l'axe, utiliser [physics] swirl = true (repère fixe).")
        self.fvm = FVM(mesh, self.settings.backend, self.axisymmetric,
                       numba=self.settings.numba, threads=self.settings.threads,
                       gradient=self.settings.gradient)
        fvm = self.fvm
        self.backend, self.xp = fvm.backend, fvm.xp
        xp = self.xp
        self.rot = RotatingFrame(rotation, mesh, self.backend) if rotation else None
        if self.rot is not None:
            boundaries = self.boundaries = relative_boundaries(rotation, boundaries, dim)
            self._buoyancy = (self.rot.buoyancy_potential(self.energy["gravity"], fvm.skew is not None)
                              if self.energy is not None and self.energy["beta"] else None)
            self._grad_phi = self._coriolis_now = None
        self.algorithm_choice = None              # choix automatique : raison, repli
        self._it_now = 0
        if self.settings.algorithm.lower() == "auto":
            self.settings.algorithm, self.algorithm_choice = self._choose_algorithm(
                canonical_name(model))
        if self.settings.algorithm.upper() == "COUPLED" and self.backend.is_gpu:
            raise ValueError("[solver] algorithm = \"coupled\" : CPU seulement (backend = "
                             "\"cpu\") ; sur carte graphique, utiliser SIMPLEC.")
        self._auto_relax_U = self.settings.relax_U is None
        self._auto_pseudo_dt = False
        if self.algorithm_choice and self.settings.algorithm == "coupled":
            self._choose_pseudo_dt(canonical_name(model), boundaries)
        if self._auto_relax_U:
            if self.settings.algorithm.upper() == "COUPLED":
                # couplé : la solution ne dépend pas de relax_U (voir coupled.py) ; 1
                # converge le plus vite sur les cas d'exemple, sauf avec la flottabilité
                # (température résolue à part) : cycle sans convergence à 1, 0.9 converge
                # (convection naturelle Ra = 10⁵ : 54 itérations)
                buoyant = self.energy is not None and bool(self.energy.get("beta"))
                self.settings.relax_U = 0.9 if buoyant else 1.0
            else:
                self.settings.relax_U = self._segregated_relax_U()
        kindU_h, U_fixed_h, kindP_h = self._setup_bc()
        self.far = self._far_field_setup(porous, actuator_disks)
        self.U_ref, self.U_ref_source, self.U_ref_warning = choose_reference_velocity(
            reference_velocity, mesh, boundaries, self.axisymmetric)
        self.model_name = canonical_name(model)
        options = dict(model_options or {})
        if rotation and self.model_name in ("sa", "sst"):
            options.setdefault("rotation_correction", True)
        if options.get("rotation_correction") and self.axisymmetric:
            raise ValueError("[physics.model_options] rotation_correction : pas en axisymétrique (2D plan "
                             "et 3D seulement).")
        self.model = get_model(self.model_name, mesh, self.nu, **options)
        self.model.ops = Ops2D(self)
        self.model.d = self.backend.asarray(self.model.d)
        self.model.wall_nodes = self.backend.asarray(self.model.wall_nodes)
        self.wall_function = self.settings.wall_treatment == "wall_function"
        self._setup_accuracy()
        if self.settings.wall_treatment not in ("resolved", "wall_function"):
            raise ValueError("wall_treatment : 'resolved' ou 'wall_function'.")
        if self.wall_function and self.model_name == "ke":
            raise ValueError("Lois de paroi incompatibles avec le k-ε Launder-Sharma "
                             "(modèle bas-Reynolds, y⁺ ≈ 1 obligatoire) : utiliser SST, k-ω "
                             "ou SA, ou wall_treatment = 'resolved'.")
        if self.wall_function and self.model_name == "sst_gamma":
            raise ValueError("Lois de paroi incompatibles avec la transition γ (la couche "
                             "limite laminaire doit être résolue, y⁺ ≈ 1).")
        self.nu_wall = xp.full(fvm.nb, self.nu)     # viscosité effective aux faces de paroi
        self.u_tau_wall = xp.zeros(fvm.nb)
        ti = self.turbulence_inflow = {"intensity": 0.001, "viscosity_ratio": 0.1,
                                       **(turbulence_inflow or {})}
        self.freestream = self.model.freestream_values(self.U_ref, ti["intensity"],
                                                       ti["viscosity_ratio"])
        self.model.floors = self.model.scaled_floors(self.U_ref)
        # champs
        nc = fvm.nc
        self.U = (xp.tile(xp.asarray(np.asarray(initial_U, dtype=float)), (nc, 1))
                  if U_init is None else xp.asarray(U_init))
        self.p = xp.zeros(nc)
        self.state = {k: xp.full(nc, float(v)) for k, v in self.freestream.items()}
        Ub = self.boundary_U(self.U)
        self.F_i = self.face_flux(self.U)
        self.F_b = xp.sum(Ub * fvm.Sb, axis=1)
        self.nut = xp.zeros(nc)
        if self.energy is not None:
            self.T = xp.full(nc, float(self.energy.get("T0", self.energy["T_ref"])))
        C = mesh.cell_centers
        self.scalars = {k: xp.asarray(_eval_expr(sp["initial"], *_xyz(C)))
                        for k, sp in self.scalar_specs.items()}
        self.scalar_source = {k: xp.asarray(_eval_expr(sp["source"], *_xyz(C)))
                              for k, sp in self.scalar_specs.items()}
        self.porous = self._porous_setup(porous) if porous else None
        self.disks = self._disk_setup(actuator_disks) if actuator_disks else None
        if viscosity and str(viscosity.get("model", "newtonian")).lower() != "newtonian":
            from .rheology import Rheology
            if self.model.variables:
                raise ValueError("Fluide non newtonien : uniquement en laminaire (les modèles "
                                 "de turbulence RANS supposent un fluide newtonien).")
            spec = dict(viscosity)
            gref = spec.pop("gamma_ref", None)
            if gref is None:
                bb = mesh.bbox()
                gref = self.U_ref / max(max(bb[dim + k] - bb[k] for k in range(dim)), 1e-300)
            self.rheology = Rheology(spec, float(gref))
            self.nu_lam = xp.full(nc, self.rheology.nu_ref)
            self.nu_face = xp.full(self.fvm.ni, self.rheology.nu_ref)
            self.nu_wall = xp.where(self.backend.asarray(self.is_wall), self.rheology.nu_ref,
                                    self.nu_wall)
        self.steady = True
        self.time = 0.0
        self.dt = 0.0
        self.history: list[dict] = []
        self.residuals_now: dict = {}
        self.start_solver = None                 # départ de k-ε (start_from_sst)
        self.force_history: list = []             # efforts des parois (garde-fou forces_check)
        self.warm_start = False                   # départ de champs déjà calculés (C31)
        # reprise (fv2d/restart.py) : compteur global d'itérations, niveaux de temps
        # précédents, historique d'efforts du calcul repris
        self.iterations_total = 0
        self._restart_hist = None
        self.series_restart: list[dict] = []
        self.series: list[dict] = []
        self.averager = None               # moyennes temporelles (sampling.TimeAverage)
        self.has_fixed_p = bool(np.any(kindP_h == 0))
        self.p = self.p + self._pressure_level()
        rc = self.rot is not None and getattr(self.model, "rotation_correction", False)
        self._auto_relax_turb = self.settings.relax_turb is None
        self.relax_cuts = 0                       # baisses automatiques (_watch_cycle)
        if self.settings.relax_turb is None:
            self.settings.relax_turb = 0.5 if rc else 0.8
        if self.settings.relax_turb_cfl is None:
            self.settings.relax_turb_cfl = 0.0 if rc else 20.0

    def _pressure_level(self):
        """Pression de départ : celle des sorties, sinon des entrées à pression totale. Parti de 0 (avant
        C64), le calcul s'arrêtait sur une erreur dès que p = 10 en sortie en SIMPLEC, 1 000 en couplé, pour
        U = 1 ; en repère tournant, la pression réduite d'une sortie éloignée de l'axe vaut −½|Ω×r|²."""
        for types in (("outlet", "farfield"), ("pressure_inlet",)):
            s = [self.patch_slices[p.name] for p in self.mesh.patches
                 if self.boundaries[p.name]["type"] in types and p.size]
            f = np.concatenate([np.arange(x.start, x.stop) for x in s]) if s else np.zeros(0, int)
            f = f[self.backend.to_host(self.kindP)[f] == 0] if len(f) else f
            if len(f):
                A = self.mesh.magSf[self.mesh.n_internal:][f]
                return float(np.sum(self.backend.to_host(self.p_fixed)[f] * A) / np.sum(A))
        return 0.0

    # ------------------------------------------------------------------ conditions limites
    def _far_field_setup(self, porous, disks):
        """Correction du champ lointain (farfield.py), corps isolé dans un écoulement plan."""
        spec = next((b["vortex"] for b in self.boundaries.values()
                     if b["type"] == "farfield" and "vortex" in b), None)
        forced = callable(self.body_force) or np.any(np.asarray(self.body_force)) or self.rot
        if (self.axisymmetric or porous or disks or forced
                or (self.energy is not None and self.energy.get("beta"))):
            return None
        c = body_center(self.mesh, self.boundaries, spec)
        return None if c is None else FarField(self, c)

    def static_p(self):
        """Pression statique des mailles (repère tournant : pression réduite + ½|Ω×r|²)."""
        return self.p if self.rot is None else self.p + self.rot.phi

    def static_p_b(self):
        """Pression statique aux faces frontières."""
        pb = self.boundary_p(self.p)
        return pb if self.rot is None else pb + self.rot.phi_b

    def _setup_bc(self):
        """Types et valeurs de conditions aux limites par face (préparés sur CPU, puis
        transférés sur le matériel de calcul). Retourne les copies CPU utiles."""
        m, fvm = self.mesh, self.fvm
        nb = fvm.nb
        Cb = m.face_centers[m.n_internal:]
        nhat = m.nf[m.n_internal:]
        dim = self.dim
        self.kindU = np.ones(nb, dtype=int)          # 0 fixe, 1 gradient nul, 2 glissement
        self.U_fixed = np.zeros((nb, dim))
        self.kindP = np.ones(nb, dtype=int)          # 0 fixe, 1 gradient nul
        self.p_fixed = np.zeros(nb)
        self.kindT = np.ones(nb, dtype=int)          # 0 amont, 1 gradient nul, 2 paroi
        self.is_wall = np.zeros(nb, dtype=bool)
        self.wall_grad_T = np.zeros((nb, dim))       # (∇U)ᵀ·n, paroi à vitesse variable (C45)
        self.p0_mask = np.zeros(nb, dtype=bool)      # pression totale imposée
        self.p0 = np.zeros(nb)
        self.mean_p = []                             # sorties à pression moyenne imposée
        self.patch_slices = {}
        for p in m.patches:
            spec = self.boundaries[p.name]
            sl = slice(p.start - m.n_internal, p.start - m.n_internal + p.size)
            self.patch_slices[p.name] = sl
            xyz = _xyz(Cb[sl])

            def vec(u, what):
                if isinstance(u, str) or len(u) != dim:
                    raise ValueError(f"[boundary.{p.name}] {what} = {u} : {dim} composantes "
                                     f"attendues (maillage {dim}D).")
                return np.column_stack([_eval_expr(c, *xyz) for c in u])
            kind = spec["type"]
            if kind == "wall":
                self.kindU[sl] = 0
                self.U_fixed[sl] = vec(spec.get("U", [0.0] * dim), "U")
                if p.size and np.ptp(self.U_fixed[sl], axis=0).max() > 0.0:
                    self.wall_grad_T[sl] = self._wall_velocity_gradient(p, spec["U"], sl)
                self.kindT[sl] = 2
                self.is_wall[sl] = True
            elif kind == "inlet":
                self.kindU[sl] = 0
                if "flow_rate" in spec:
                    self.U_fixed[sl] = self._flow_rate_velocity(p, spec, sl)
                else:
                    self.U_fixed[sl] = vec(spec["U"], "U")
                self.kindT[sl] = 0
            elif kind == "pressure_inlet":
                self.kindP[sl] = 0
                self.p0_mask[sl] = True
                self.p0[sl] = self.p_fixed[sl] = float(spec.get("p0", spec.get("p", 0.0)))
                self.kindT[sl] = 0
            elif kind == "outlet":
                self.kindP[sl] = 0
                self.p_fixed[sl] = spec.get("p_mean", spec.get("p", 0.0))
                if "p_mean" in spec:
                    self.mean_p.append((sl, float(spec["p_mean"])))
            elif kind in ("symmetry", "axis"):
                self.kindU[sl] = 2
            elif kind == "farfield":
                uinf = vec(spec["U"], "U")[0] if len(xyz[0]) else np.zeros(dim)
                inflow = nhat[sl] @ uinf < 0.0
                self.kindU[sl] = np.where(inflow, 0, 1)
                self.U_fixed[sl] = uinf
                self.kindP[sl] = np.where(inflow, 1, 0)
                self.p_fixed[sl] = spec.get("p", 0.0)
                self.kindT[sl] = np.where(inflow, 0, 1)
        if self.rot is not None:                    # pressions imposées : statiques, totales relatives
            phi_b = self.rot.potential(Cb)
            self.p_fixed, self.p0 = self.p_fixed - phi_b, self.p0 - phi_b
        # température : 0 valeur imposée, 1 gradient (flux) imposé
        self.kindTemp = np.ones(nb, dtype=int)
        self.T_fixed = np.zeros(nb)
        self.T_grad = np.zeros(nb)
        if self.energy is not None:
            Tref = float(self.energy["T_ref"])
            alpha = self.nu / float(self.energy["Pr"])
            for p in m.patches:
                spec, sl = self.boundaries[p.name], self.patch_slices[p.name]
                kind, xyz = spec["type"], _xyz(Cb[sl])      # T et q : valeurs ou formules
                if kind == "wall" and "T" in spec:
                    self.kindTemp[sl] = 0
                    self.T_fixed[sl] = _eval_expr(spec["T"], *xyz)
                elif kind == "wall" and "q" in spec:
                    # flux q entrant dans le fluide (unités cinématiques q/(ρ c_p)) :
                    # q = −(−α∇T)·n_sortante = α ∂T/∂n  ⇒  ∂T/∂n = q/α
                    self.T_grad[sl] = _eval_expr(spec["q"], *xyz) / alpha
                elif kind in ("inlet", "pressure_inlet"):
                    self.kindTemp[sl] = 0
                    self.T_fixed[sl] = _eval_expr(spec.get("T", Tref), *xyz)
                elif kind == "farfield":
                    inflow = nhat[sl] @ np.asarray(spec["U"], dtype=float) < 0.0
                    self.kindTemp[sl] = np.where(inflow, 0, 1)
                    self.T_fixed[sl] = _eval_expr(spec.get("T", Tref), *xyz)
        # scalaires passifs : 0 valeur imposée, 1 gradient imposé (flux / D)
        self.scalar_bcs = {}
        for name, sp in self.scalar_specs.items():
            kind, fixed, grad = np.ones(nb, dtype=int), np.zeros(nb), np.zeros(nb)
            if sp.get("swirl"):
                self.scalar_bcs[name] = self._swirl_bc(Cb, nhat)
                continue
            for p in m.patches:
                spec, sl = self.boundaries[p.name], self.patch_slices[p.name]
                xyz = _xyz(Cb[sl])
                vals, flux = spec.get("scalars", {}), spec.get("scalar_flux", {})
                kind_p = spec["type"]
                if name in vals or kind_p in ("inlet", "pressure_inlet", "farfield"):
                    v = _eval_expr(vals.get(name, 0.0), *xyz)
                    inflow = (nhat[sl] @ np.asarray(spec["U"], dtype=float) < 0.0
                              if kind_p == "farfield" else np.ones(len(xyz[0]), dtype=bool))
                    kind[sl] = np.where(inflow, 0, 1)
                    fixed[sl] = v
                elif name in flux:
                    # flux entrant q = D ∂c/∂n (n sortante)
                    grad[sl] = _eval_expr(flux[name], *xyz) / sp["diffusivity"]
            self.scalar_bcs[name] = (kind, fixed, grad)
        host = (self.kindU.copy(), self.U_fixed.copy(), self.kindP.copy())
        A = self.backend.asarray
        self.scalar_bcs = {k: tuple(A(a) for a in v) for k, v in self.scalar_bcs.items()}
        self.kindTemp, self.T_fixed = A(self.kindTemp), A(self.T_fixed)
        self.T_grad = A(self.T_grad)
        self.kindU, self.U_fixed, self.kindP = A(self.kindU), A(self.U_fixed), A(self.kindP)
        self.p_fixed, self.kindT, self.is_wall = A(self.p_fixed), A(self.kindT), A(self.is_wall)
        self.variable_p = bool(self.p0_mask.any() or self.mean_p)   # p imposée qui suit le calcul
        self.p0_mask, self.p0 = A(self.p0_mask), A(self.p0)
        self.wall_grad_T = A(self.wall_grad_T) if self.wall_grad_T.any() else None
        return host

    def _wall_velocity_gradient(self, patch, U, sl):
        """(∇U)ᵀ·n sur une paroi dont la vitesse varie (cylindre tournant) : partie du frottement
        ν(∇U + ∇Uᵀ)·n absente de ν ∂U/∂n (C45). Tirée de la vitesse imposée, donc sans erreur
        de maillage pour une rotation : t (dU/ds · n), et −div_s U selon n (∇·U = 0)."""
        m, ni = self.mesh, self.mesh.n_internal
        n, xf = m.nf[ni:][sl], m.face_centers[ni:][sl]
        nodes = np.asarray(m.face_nodes[patch.start:patch.start + patch.size])
        X = m.points[np.maximum(nodes, 0)]                             # (faces, sommets, dim)
        u = np.stack([np.broadcast_to(_eval_expr(c, *_xyz(X.reshape(-1, X.shape[-1]))),
                                      X.shape[0] * X.shape[1]) for c in U], axis=1)
        u = u.reshape(X.shape[0], X.shape[1], -1).astype(float)
        if self.dim == 2:
            e = X[:, 1] - X[:, 0]
            G = np.einsum("fi,fj->fij", e, u[:, 1] - u[:, 0]) / np.sum(e * e, axis=1)[:, None, None]
        else:                                                          # Green sur le polygone
            G, count = np.zeros((len(X), 3, 3)), np.sum(nodes >= 0, axis=1)
            for k in range(X.shape[1]):
                on = k < count
                j = np.where(k + 1 < count, k + 1, 0)
                f = np.arange(len(X))
                edge = np.cross(X[f, j] - X[:, k], n)
                G += np.where(on, 1.0, 0.0)[:, None, None] * np.einsum(
                    "fi,fj->fij", edge, 0.5 * (u[:, k] + u[f, j]))
            G /= m.magSf[ni:][sl][:, None, None]
        div = np.trace(G, axis1=1, axis2=2)
        if self.axisymmetric:
            r = xf[:, 1]
            div = div + np.where(r > 0.0, self.U_fixed[sl][:, 1] / np.where(r > 0.0, r, 1.0), 0.0)
        return np.einsum("fij,fj->fi", G, n) - div[:, None] * n

    RESERVED = ("U", "Ux", "Uy", "U_mag", "p", "T", "k", "omega", "epsilon", "nu_tilde",
                "continuity", "iteration", "time", "dt", "Co", "Dn", "vorticity",
                "viscosity", "shear_rate", "nut_over_nu", "wall_distance", "U_theta",
                "p_reduced", "U_absolute")

    def _scalar_specs(self, scalars: dict) -> dict:
        """Paramètres des scalaires passifs, valeurs par défaut complétées."""
        import re
        out = {}
        for name, sp in scalars.items():
            if not re.fullmatch(r"[A-Za-z_][A-Za-z0-9_]*", name) or name in self.RESERVED:
                raise ValueError(f"Nom de scalaire invalide ou réservé : '{name}' (lettres, "
                                 f"chiffres, _ ; pas {', '.join(self.RESERVED)}).")
            sp = dict(sp or {})
            if "diffusivity" in sp:
                D = float(sp["diffusivity"])
            elif "schmidt" in sp:
                D = self.nu / float(sp["schmidt"])
            else:
                raise ValueError(f"Scalaire '{name}' : donner diffusivity (D, m²/s) ou "
                                 f"schmidt (Sc = ν/D).")
            if D < 0.0:
                raise ValueError(f"Scalaire '{name}' : diffusivité négative.")
            scheme = sp.get("scheme", "linearUpwindLimited")
            if scheme not in ("upwind", "linearUpwind", "linearUpwindLimited", "kappa"):
                raise ValueError(f"Scalaire '{name}' : scheme = upwind | linearUpwind | "
                                 f"linearUpwindLimited | kappa (reçu {scheme}).")
            out[name] = {"diffusivity": D, "Sc_t": parse_pr_t(sp.get("Sc_t", 0.7), f"Scalaire '{name}' : Sc_t"),
                         "source": sp.get("source", 0.0), "initial": sp.get("initial", 0.0),
                         "scheme": scheme}
        return out

    def _porous_setup(self, zones: list) -> dict:
        """Tenseurs de résistance D (1/m²) et F (1/m) par cellule ; zones : rectangle
        (x0, x1, y0, y1), circle (center, radius) ou expression (condition en x, y)."""
        from ..safe_expr import evaluate
        m = self.mesh
        C = m.cell_centers
        nc = m.n_cells
        D, F = np.zeros((nc, 2, 2)), np.zeros((nc, 2, 2))
        owner = -np.ones(nc, dtype=int)
        info = []

        def pair(z, key, inverse=False):
            v = z.get(key)
            if v is None:
                return None
            v = np.broadcast_to(np.asarray(v, dtype=float), (2,)).copy()
            if inverse:
                if np.any(v <= 0):
                    raise ValueError(f"Zone poreuse : {key} doit être > 0.")
                v = 1.0 / v
            return v
        for i, z in enumerate(zones):
            name = z.get("name", f"poreux{i + 1}")
            region = z.get("region", "rectangle")
            x, y = C[:, 0], C[:, 1]
            if region == "rectangle":
                mask = (x >= z["x0"]) & (x <= z["x1"]) & (y >= z["y0"]) & (y <= z["y1"])
            elif region == "circle":
                cx, cy = z["center"]
                mask = np.hypot(x - cx, y - cy) <= z["radius"]
            elif region == "expression":
                mask = np.broadcast_to(np.asarray(evaluate(z["expression"], {"x": x, "y": y}))
                                       != 0, x.shape)
            else:
                raise ValueError(f"Zone poreuse '{name}' : region = rectangle | circle | "
                                 f"expression (reçu {region}).")
            if not mask.any():
                raise ValueError(f"Zone poreuse '{name}' : aucune cellule dans la zone.")
            if np.any(owner[mask] >= 0):
                raise ValueError(f"Zone poreuse '{name}' : recouvre une autre zone.")
            d = pair(z, "darcy")
            if d is None:
                d = pair(z, "permeability", inverse=True)
            f = pair(z, "forchheimer")
            if f is None:
                f = pair(z, "inertial")
            if d is None and f is None:
                raise ValueError(f"Zone poreuse '{name}' : donner darcy (1/m²) ou permeability "
                                 f"(m²), et/ou forchheimer (1/m).")
            d = np.zeros(2) if d is None else d
            f = np.zeros(2) if f is None else f
            if np.any(d < 0) or np.any(f < 0):
                raise ValueError(f"Zone poreuse '{name}' : coefficients négatifs.")
            a = np.radians(float(z.get("angle", 0.0)))
            R = np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])
            D[mask] = R @ np.diag(d) @ R.T
            F[mask] = R @ np.diag(f) @ R.T
            owner[mask] = i
            info.append({"name": name, "cells": int(mask.sum()),
                         "volume": float(np.sum(self.backend.to_host(self.fvm.V)[mask]))})
        A = self.backend.asarray
        return {"D": A(D), "F": A(F), "zone": A(owner), "info": info}

    def _swirl_bc(self, Cb, nhat):
        """u_θ aux frontières : paroi Ω r (omega, rad/s) ou U_theta ; entrée U_theta
        (défaut 0) ; champ lointain : idem en entrée, gradient nul en sortie ; axe : 0 ;
        symétrie, sortie : gradient nul."""
        m = self.mesh
        nb = m.n_faces - m.n_internal
        kind, fixed = np.ones(nb, dtype=int), np.zeros(nb)
        for p in m.patches:
            spec, sl = self.boundaries[p.name], self.patch_slices[p.name]
            x, y = Cb[sl, 0], Cb[sl, 1]
            t = spec["type"]
            if t == "wall":
                kind[sl] = 0
                fixed[sl] = (float(spec["omega"]) * y if "omega" in spec
                             else _eval_expr(spec.get("U_theta", 0.0), x, y))
            elif t in ("inlet", "pressure_inlet"):
                kind[sl] = 0
                fixed[sl] = _eval_expr(spec.get("U_theta", 0.0), x, y)
            elif t == "farfield":
                inflow = nhat[sl] @ np.asarray(spec["U"], dtype=float) < 0.0
                kind[sl] = np.where(inflow, 0, 1)
                fixed[sl] = _eval_expr(spec.get("U_theta", 0.0), x, y)
            elif t == "axis":
                kind[sl] = 0
        return kind, fixed, np.zeros(nb)

    def _disk_setup(self, disks: list) -> dict:
        """Disques actuateurs : forces volumiques (par unité de masse) f_x (et f_θ) dans
        x0 ≤ x ≤ x1, r_moyeu ≤ r ≤ R (plan : |y − center| ≤ R). Poussée T et couple Q totaux
        (sur 360° en axisymétrique, par unité de profondeur en plan), en grandeurs
        cinématiques (N / (kg/m³)). thrust > 0 : le disque pousse le fluide vers +x
        (hélice) ; < 0 : le fluide cède de la quantité de mouvement (éolienne). Ou
        thrust_coefficient C_T = |T| / (½ U_ref² A) avec mode = "propeller" | "turbine"."""
        m = self.mesh
        C = m.cell_centers
        V = np.asarray(self.backend.to_host(self.fvm.V))
        k = 2.0 * np.pi if self.axisymmetric else 1.0
        fx, ft = np.zeros(m.n_cells), np.zeros(m.n_cells)
        info, masks = [], []
        for i, d in enumerate(disks):
            name = d.get("name", f"disque{i + 1}")
            R, rh = float(d["radius"]), float(d.get("hub_radius", 0.0))
            yc = 0.0 if self.axisymmetric else float(d.get("center", 0.0))
            r = C[:, 1] if self.axisymmetric else np.abs(C[:, 1] - yc)
            mask = (C[:, 0] >= d["x0"]) & (C[:, 0] <= d["x1"]) & (r >= rh) & (r <= R)
            if not mask.any():
                raise ValueError(f"Disque actuateur '{name}' : aucune cellule dans la zone "
                                 f"(épaisseur x1 − x0 à mailler par au moins une cellule).")
            area = np.pi * (R ** 2 - rh ** 2) if self.axisymmetric else 2.0 * (R - rh)
            if "thrust" in d:
                T = float(d["thrust"])
            elif "thrust_coefficient" in d:
                T = float(d["thrust_coefficient"]) * 0.5 * self.U_ref ** 2 * area
                T = -T if d.get("mode", "turbine") == "turbine" else T
            else:
                raise ValueError(f"Disque actuateur '{name}' : donner thrust ou "
                                 f"thrust_coefficient.")
            rs = np.clip((r - rh) / max(R - rh, 1e-300), 0.0, 1.0)
            dist = d.get("distribution", "uniform")
            if dist == "uniform":
                w = np.ones_like(rs)
            elif dist == "optimal":
                w = rs * np.sqrt(np.maximum(1.0 - rs, 0.0))        # Hough & Ordway
            else:
                raise ValueError(f"Disque '{name}' : distribution = uniform | optimal.")
            w = np.where(mask, w, 0.0)
            fx += T * w / (k * np.sum(w * V))
            Q = float(d.get("torque", 0.0))
            if Q:
                if not self.swirl:
                    raise ValueError(f"Disque '{name}' : un couple (torque) exige la rotation "
                                     f"propre ([physics] swirl = true, axisymétrique).")
                ft += Q * w / (k * np.sum(w * C[:, 1] * V))
            info.append({"name": name, "cells": int(mask.sum()), "thrust": T, "torque": Q,
                         "area": area})
            masks.append(mask)
        A = self.backend.asarray
        return {"fx": A(fx), "ftheta": A(ft), "info": info, "masks": [A(q) for q in masks]}

    def disk_report(self) -> list:
        """Par disque : vitesse axiale moyenne dans le disque (pondérée par le volume),
        puissance P = −∫ f·U dV reçue par le disque (éolienne > 0)."""
        xp = self.xp
        k = 2.0 * np.pi if self.axisymmetric else 1.0
        out = []
        V = self.fvm.V
        fu = self.disks["fx"] * self.U[:, 0]
        if self.swirl:
            fu = fu + self.disks["ftheta"] * self.scalars["U_theta"]
        for d, sel in zip(self.disks["info"], self.disks["masks"]):
            vol = xp.sum(xp.where(sel, V, 0.0))
            ud = float(xp.sum(xp.where(sel, self.U[:, 0] * V, 0.0)) / vol)
            out.append({**d, "U_disk": ud, "power": -k * float(xp.sum(xp.where(sel, fu * V,
                                                                             0.0)))})
        return out

    def porous_coefficients(self, U=None):
        """K = ν D + ½|U| F par cellule (nc, 2, 2), |U| figé (linéarisation de Picard)."""
        xp = self.xp
        U = self.U if U is None else U
        nu = self.nu_lam if isinstance(self.nu_lam, float) else self.nu_lam[:, None, None]
        mag = xp.sqrt(xp.sum(U * U, axis=1))
        return nu * self.porous["D"] + 0.5 * mag[:, None, None] * self.porous["F"]

    def porous_report(self) -> list:
        """Par zone : cellules, volume, vitesse moyenne et puissance dissipée ∫ U·K·U dV
        (axisymétrique : sur 360°)."""
        xp = self.xp
        K = self.porous_coefficients()
        diss = xp.einsum("ci,cij,cj->c", self.U, K, self.U) * self.fvm.V
        k = 2.0 * np.pi if self.axisymmetric else 1.0
        out = []
        for i, zi in enumerate(self.porous["info"]):
            sel = self.porous["zone"] == i
            vol = xp.sum(xp.where(sel, self.fvm.V, 0.0))
            um = xp.sum(xp.where(sel[:, None], self.U * self.fvm.V[:, None], 0.0), axis=0) / vol
            out.append({**zi, "U_mean": [float(v) for v in self.backend.to_host(um)],
                        "dissipation": k * float(xp.sum(xp.where(sel, diss, 0.0)))})
        return out

    def _flow_rate_velocity(self, patch, spec, sl):
        """Vitesse normale entrante donnant le débit `flow_rate` (profil uniforme ou
        parabolique ; en axisymétrique, profil de Poiseuille 2(1 − r²/R²) si la frontière
        touche l'axe)."""
        m = self.mesh
        ni = m.n_internal
        n = m.nf[ni:][sl]
        area = m.magSf[ni:][sl].copy()
        fc = m.face_centers[ni:][sl]
        if self.axisymmetric:
            area = area * np.maximum(fc[:, 1], 0.0)
        shape = spec.get("profile", "uniform")
        if shape == "parabolic" and self.dim == 3:
            raise ValueError(f"[boundary.{patch.name}] profile = \"parabolic\" : en 2D "
                             "seulement ; en 3D, profile = \"uniform\" ou une vitesse U "
                             "donnée par une formule en x, y, z.")
        nodes = m.points[np.unique(m.face_nodes[patch.start:patch.start + patch.size])]
        if shape == "parabolic":
            if self.axisymmetric and nodes[:, 1].min() <= 1e-9 * max(nodes[:, 1].max(), 1e-300):
                w = 1.0 - (fc[:, 1] / nodes[:, 1].max()) ** 2
            else:
                t = np.array([-n.mean(axis=0)[1], n.mean(axis=0)[0]])
                t /= max(np.linalg.norm(t), 1e-300)
                sn, sf = nodes @ t, fc @ t
                xi = (sf - sn.min()) / max(np.ptp(sn), 1e-300)
                w = xi * (1.0 - xi)
        elif shape == "uniform":
            w = np.ones(len(area))
        else:
            raise ValueError(f"profile = '{shape}' : 'uniform' ou 'parabolic'.")
        q = float(spec["flow_rate"]) / (2.0 * np.pi if self.axisymmetric else 1.0)
        un = q * w / max(float(np.sum(w * area)), 1e-300)
        return -n * un[:, None]

    def _update_open_pressure(self):
        """Pression totale : p_b = p0 − ½|U_b|² où le fluide entre, p0 où il sort. Pression moyenne :
        profil de gradient normal f·n (comme une paroi), décalé pour que la moyenne vaille p_mean."""
        xp, fvm = self.xp, self.fvm
        if not self.variable_p:
            return
        if self.mean_p:
            G = self._boundary_force_normal() if self._has_force() else xp.zeros(fvm.nb)
            free = self.p[fvm.Pb] + fvm.dperp * G
            self.p_fixed = self.p_fixed.copy()
            for sl, p in self.mean_p:
                q = free[sl] if self.rot is None else free[sl] + self.rot.phi_b[sl]
                A = fvm.magSb[sl]
                self.p_fixed[sl] = free[sl] + p - xp.sum(q * A) / xp.sum(A)
        if not bool(self.p0_mask.any()):
            return
        Ub = self.U[self.fvm.Pb]
        un = xp.sum(Ub * self.fvm.nb_hat, axis=1)
        p_in = self.p0 - 0.5 * xp.sum(Ub * Ub, axis=1)
        self.p_fixed = xp.where(self.p0_mask, xp.where(un < 0.0, p_in, self.p0), self.p_fixed)

    def vector_bc(self, c: int, U):
        """Coefficients (α, β, γ, δ) de la composante c de la vitesse."""
        xp = self.xp
        fvm = self.fvm
        nb, dp = fvm.nb, fvm.dperp
        a, b, g, d = xp.zeros(nb), xp.zeros(nb), xp.zeros(nb), xp.zeros(nb)
        fx = self.kindU == 0
        b[fx] = self.U_fixed[fx, c]
        g[fx] = -1.0 / dp[fx]
        d[fx] = self.U_fixed[fx, c] / dp[fx]
        zg = self.kindU == 1
        a[zg] = 1.0
        sl = self.kindU == 2
        if xp.any(sl):
            # U_b = U_P − (U_P·n) n : composante c implicite, les autres explicites
            n = fvm.nb_hat[sl]
            UP = U[fvm.Pb[sl]]
            t = sum(-n[:, c] * n[:, o] * UP[:, o] for o in range(self.dim) if o != c)
            a[sl] = 1.0 - n[:, c] ** 2
            b[sl] = t
            g[sl] = -n[:, c] ** 2 / dp[sl]
            d[sl] = t / dp[sl]
        return a, b, g, d

    def start_from_sst(self, callback=None, verbose=False):
        """k-ε stationnaire : départ depuis quelques itérations de SST (start_solver, donné par
        case.build_solver) : k identique, ε = 0.09 k ω.

        Launder-Sharma a plusieurs solutions stationnaires autour d'un profil, selon le champ de
        départ : départ uniforme, NACA 0012 de l'exemple, 64 mailles : C_d de 0.0107 à 0.0154, ou
        pas de convergence du tout, sans ordre selon le niveau choisi. Depuis SST, la même
        solution (couche limite turbulente) pour 80 à 200 itérations de départ (C58)."""
        build, self.start_solver = self.start_solver, None
        t0 = time.perf_counter()
        n = SST_START if self.settings.algorithm.upper() == "COUPLED" else 4 * SST_START
        try:
            s = build()
            s.settings.algorithm = self.settings.algorithm
            s.run_steady(max_iter=n, tol=1e-6, callback=callback)
        except (FloatingPointError, RuntimeError, MemoryError) as e:
            self.turbulent_start()
            what = f"SST a échoué ({e}) : départ d'un champ uniforme fortement turbulent"
        else:
            for k in ("U", "p", "F_i", "F_b", "T"):
                if getattr(s, k, None) is not None:
                    setattr(self, k, getattr(s, k).copy())
            for k, v in s.scalars.items():
                self.scalars[k] = v.copy()
            k, omega = s.state["k"], s.state["omega"]
            self.state = {"k": k.copy(), "eps": 0.09 * k * omega}
            what = f"{s.iterations} itérations de SST"
        if verbose:
            print(f"  départ k-ε : {what} ({time.perf_counter() - t0:.1f} s)")

    def turbulent_start(self, intensity=0.2, viscosity_ratio=1000.0):
        """k-ε stationnaire : départ d'un champ fortement turbulent (l'entrée garde ses valeurs).

        Launder-Sharma a deux solutions stationnaires sur une couche limite, turbulente et
        laminaire, et la seconde est trouvée sans bruit quand le champ de départ est peu
        turbulent : plaque plane, Re = 5e6, 960 mailles, turbulence de l'exemple : C_d = 0.0008
        au lieu de 0.0066, « convergé » (C39). Repli de start_from_sst."""
        ti = self.turbulence_inflow
        for k, v in self.model.freestream_values(self.U_ref, max(ti["intensity"], intensity), max(
                ti["viscosity_ratio"], viscosity_ratio)).items():
            self.state[k][:] = v

    def boundary_U(self, U, smooth=None):
        """Vitesse aux faces frontières. smooth : champ dont le gradient sert à passer du pied
        de la perpendiculaire au centre de la face (défaut : U ; maillage asymétrique)."""
        xp = self.xp
        Pb = self.fvm.Pb
        out = xp.empty((self.fvm.nb, self.dim))
        for c in range(self.dim):
            a, b, _, _ = self.vector_bc(c, U)
            out[:, c] = a * U[Pb, c] + b
        if self.fvm.skew is not None:
            # valeurs aux centres des faces (gradient.py) ; glissement : la vitesse reste
            # tangente à la face (débit nul à travers un plan de symétrie)
            foot = self.kindU != 0
            V, Vb = (U, out) if smooth is None else (smooth, xp.stack([
                a * smooth[Pb, c] + b for c, (a, b, _, _) in enumerate(
                    self.vector_bc(c, smooth) for c in range(self.dim))], axis=1))
            dU = xp.stack([self.fvm.face_values(V[:, c], Vb[:, c], foot) - Vb[:, c]
                           for c in range(self.dim)], axis=1)
            n = self.fvm.nb_hat
            un = xp.where(self.kindU == 2, xp.sum(dU * n, axis=1), 0.0)
            out = out + dU - un[:, None] * n
        return out

    def pressure_bc(self):
        """Pression imposée (sorties) ou gradient normal imposé ailleurs. Avec une force
        volumique, ce gradient vaut f·n (« fixedFluxPressure » d'OpenFOAM) : l'équilibre
        hydrostatique est respecté jusqu'à la paroi, sinon des courants parasites
        apparaissent dans les cellules pariétales."""
        xp = self.xp
        dp = self.fvm.dperp
        fx = self.kindP == 0
        G = self._boundary_force_normal() if self._has_force() else 0.0
        a = xp.where(fx, 0.0, 1.0)
        b = xp.where(fx, self.p_fixed, dp * G)
        g = xp.where(fx, -1.0 / dp, 0.0)
        d = xp.where(fx, self.p_fixed / dp, G)
        return a, b, g, d

    def _boundary_force(self):
        """Force volumique aux faces frontières (flottabilité avec la température de paroi ;
        résistance poreuse −K·U_b : sans elle, la pression à gradient normal nul le long
        d'une paroi de symétrie traversant une zone anisotrope tournée crée une vitesse
        normale parasite dans les cellules pariétales ; paroi courbe qui défile : −(U_b·∇U_b)·n n,
        accélération centripète de la paroi, tirée de la vitesse imposée)."""
        xp = self.xp
        f = xp.zeros((self.fvm.nb, self.dim)) + self.body_force_at(self._t_eval)[None, :]
        e = self.energy
        if e is not None and e["beta"]:
            Tb = self.boundary_T(self.T)
            if self.rot is None:
                g = xp.asarray(np.asarray(e["gravity"], dtype=float))
                f = f - float(e["beta"]) * (Tb - float(e["T_ref"]))[:, None] * g[None, :]
            else:                                 # −β ∫(T − T_ref) dφ de la maille à la face
                T = 0.5 * (Tb + self.T[self.fvm.Pb]) - float(e["T_ref"])
                f = f - (float(e["beta"]) * T * self._buoyancy[1] / self.fvm.dperp)[:, None] * self.fvm.nb_hat
        if self.rot is not None:
            f = f + self.rot.coriolis(self._flux_velocity())[self.fvm.Pb]
        if self.porous is not None:
            Kb = self.porous_coefficients()[self.fvm.Pb]
            f = f - xp.einsum("bij,bj->bi", Kb, self.boundary_U(self.U))
        if self.swirl:
            # équilibre radial : ∂p/∂r = u_θ²/r à la paroi (glissement, paroi tournante)
            rb = self.xp.asarray(self.mesh.face_centers[self.mesh.n_internal:, 1])
            Wb = self.boundary_scalar("U_theta")
            fr = xp.where(rb > 0.0, Wb * Wb / xp.where(rb > 0.0, rb, 1.0), 0.0)
            f = f + xp.stack([xp.zeros_like(fr), fr], axis=1)
        if self.wall_grad_T is not None:
            f = f - xp.sum(self.U_fixed * self.wall_grad_T, axis=1)[:, None] * self.fvm.nb_hat
        return f

    def _boundary_force_normal(self):
        return self.xp.sum(self._boundary_force() * self.fvm.nb_hat, axis=1)

    def boundary_p(self, p):
        a, b, _, _ = self.pressure_bc()
        return self.fvm.face_values(p, a * p[self.fvm.Pb] + b, self.kindP == 1)

    def scalar_bc(self, name):
        xp = self.xp
        nb, dp = self.fvm.nb, self.fvm.dperp
        a, b, g, d = xp.zeros(nb), xp.zeros(nb), xp.zeros(nb), xp.zeros(nb)
        fx = self.kindT == 0
        val = self.freestream.get(name, 0.0)
        b[fx] = val
        g[fx] = -1.0 / dp[fx]
        d[fx] = val / dp[fx]
        a[self.kindT == 1] = 1.0
        w = self.kindT == 2
        if (self.wall_function and name == "k") or name in self.model.wall_zero_gradient:
            a[w] = 1.0                        # kqRWallFunction, intermittence γ : gradient nul
            w = xp.zeros_like(w)
        if xp.any(w):
            wv = self.model.wall_value(name, dp[w])
            b[w] = wv
            g[w] = -1.0 / dp[w]
            d[w] = wv / dp[w]
        return a, b, g, d

    def solved_bc(self, name):
        """scalar_bc pour la grandeur transportée (_solved) : g = 1/√ω, nul aux parois."""
        a, b, g, d = self.scalar_bc(name)
        if name == "omega":
            xp, imposed = self.xp, a == 0.0
            b = xp.where(imposed & ~self.is_wall, _solved(name, xp.maximum(b, 1e-300)), 0.0)
            d = xp.where(imposed, b / self.fvm.dperp, d)
        return a, b, g, d

    def boundary_g(self, g):
        """g = 1/√ω aux faces frontières."""
        a, b, _, _ = self.solved_bc("omega")
        return self.fvm.face_values(g, a * g[self.fvm.Pb] + b, a != 0.0)

    # ------------------------------------------------------------------ outils
    @property
    def u_scale(self) -> float:
        xp = self.xp
        return max(float(xp.abs(self.U).max()), self.U_ref)

    def face_flux(self, U):
        """Débits de la vitesse des cellules à travers les faces internes."""
        fvm = self.fvm
        F = fvm.flux(U)
        return F if fvm.skew is None else F + fvm.skew.flux(U, self.boundary_U(U), fvm.Si)

    def grad_U(self, U):
        xp = self.xp
        Ub = self.boundary_U(U)
        return xp.stack([self.fvm.grad(U[:, c], Ub[:, c]) for c in range(self.dim)], axis=1)

    def flow(self):
        return FlowField2D(self, self.U, self.grad_U(self.U))

    def update_nut(self):
        xp = self.xp
        self.nut = self.model.eddy_viscosity(self.state, self.flow()) if self.model.variables \
            else xp.zeros(self.fvm.nc)

    def _blown_up(self) -> bool:
        """Vitesse non définie, infinie ou absurde (> 10⁶ max(U_ref, 1) : divergence en
        cours, avant que la matrice de pression ne devienne singulière ; U_ref peut valoir
        1e-12 en convection naturelle, d'où le plancher 1)."""
        umax = float(self.xp.max(self.xp.abs(self.U)))
        return not np.isfinite(umax) or umax > 1e6 * max(float(self.U_ref), 1.0)

    def _offdiag_mult(self, up, lo, x):
        fvm = self.fvm
        return (fvm._sum(fvm.P, up * x[fvm.N]) + fvm._sum(fvm.N, lo * x[fvm.P]))

    # ------------------------------------------------------------------ quantité de mouvement
    def _has_force(self):
        e = self.energy
        if ((e is not None and e["beta"]) or self.porous is not None or self.swirl
                or self.disks is not None or self.rot is not None or self.wall_grad_T is not None):
            return True
        return callable(self.body_force) or bool(np.any(np.asarray(self.body_force) != 0))

    def body_force_at(self, t):
        xp = self.xp
        bf = self.body_force
        return xp.asarray(bf(t) if callable(bf) else bf, dtype=float)

    # ------------------------------------------------------------------ lois de paroi
    KAPPA, B_LOG = 0.41, 5.2

    def _spalding_u_tau(self, Ut, y):
        """u_τ tel que (y⁺, u⁺) vérifie la loi de Spalding (1961), valable de la sous-couche
        visqueuse à la zone logarithmique (Newton vectorisé)."""
        xp = self.xp
        k, E = self.KAPPA, np.exp(-self.KAPPA * self.B_LOG)
        nu = self.nu
        ut = xp.maximum(xp.sqrt(nu * Ut / y), 1e-12 * self.U_ref)       # sous-couche
        for _ in range(30):
            up = Ut / ut
            ku = xp.minimum(k * up, 50.0)
            ex = xp.exp(ku)
            g = up + E * (ex - 1 - ku - ku ** 2 / 2 - ku ** 3 / 6)
            dg = 1 + E * k * (ex - 1 - ku - ku ** 2 / 2)
            f = y * ut / nu - g
            df = y / nu + dg * Ut / ut ** 2
            ut = xp.maximum(ut - f / df, 0.5 * ut)
        return ut

    def _update_wall_function(self):
        if not self.wall_function:
            return
        xp, fvm = self.xp, self.fvm
        w = self.is_wall
        n = fvm.nb_hat
        du = self.U[fvm.Pb] - self.U_fixed
        ut = self._tangential(du, n)                                    # |U_t| relative
        if self.swirl:                                                  # u_θ ignorée avant C45
            W = self.scalars["U_theta"]
            ut = xp.sqrt(ut ** 2 + (W[fvm.Pb] - self.boundary_scalar("U_theta")) ** 2)
        y = fvm.dperp
        u_tau = self._spalding_u_tau(xp.maximum(ut, 1e-30), y)
        nu_w = xp.where(ut > 1e-12 * self.U_ref, u_tau ** 2 * y / xp.maximum(ut, 1e-30),
                        self.nu)
        self.nu_wall = xp.where(w, xp.maximum(nu_w, self.nu), self.nu)
        self.u_tau_wall = xp.where(w, u_tau, 0.0)

    def _tangential(self, du, n):
        """|du − (du·n) n| (2D : |du × n|)."""
        xp = self.xp
        if self.dim == 2:
            return xp.abs(du[:, 0] * n[:, 1] - du[:, 1] * n[:, 0])
        return xp.linalg.norm(du - xp.sum(du * n, axis=1)[:, None] * n, axis=1)

    def _wall_cell_shear(self):
        xp, fvm = self.xp, self.fvm
        w = self.is_wall
        ut = self.u_tau_wall
        sw = ut ** 2 / (self.nu + self.KAPPA * ut * fvm.dperp)
        cnt = xp.bincount(fvm.Pb, weights=xp.where(w, 1.0, 0.0), minlength=fvm.nc)
        val = xp.bincount(fvm.Pb, weights=xp.where(w, sw, 0.0), minlength=fvm.nc)
        return cnt > 0, val / xp.maximum(cnt, 1.0)

    def _omega_wall_cells(self):
        """ω imposé dans les cellules pariétales (omegaWallFunction d'OpenFOAM) :
        ω = √(ω_vis² + ω_log²), ω_vis = 6ν/(β₁y²), ω_log = u_τ/(√β* κ y)."""
        xp, fvm = self.xp, self.fvm
        w = self.is_wall
        y = fvm.dperp
        beta1 = getattr(self.model, "beta1", getattr(self.model, "beta", 0.075))
        bstar = getattr(self.model, "beta_star", 0.09)
        om = xp.sqrt((6 * self.nu / (beta1 * y ** 2)) ** 2
                     + (self.u_tau_wall / (np.sqrt(bstar) * self.KAPPA * y)) ** 2)
        cnt = xp.bincount(fvm.Pb, weights=xp.where(w, 1.0, 0.0), minlength=fvm.nc)
        val = xp.bincount(fvm.Pb, weights=xp.where(w, om, 0.0), minlength=fvm.nc)
        mask = cnt > 0
        return mask, val / xp.maximum(cnt, 1.0)

    def cell_force(self, face=False):
        """Force volumique par unité de masse aux cellules (ou aux faces internes) :
        force imposée + flottabilité de Boussinesq −β(T − T_ref) g (repère tournant : −β(T − T_ref)∇φ,
        centrifuge comprise) + Coriolis."""
        f = self._external_force(face)
        if self.rot is None:
            return f
        if self._buoyancy is not None:
            f = f + self._centrifugal_buoyancy(face)
        return f + self._coriolis(face)

    def _centrifugal_buoyancy(self, face=False):
        """−β(T − T_ref)∇φ : entre deux mailles, −β(T_f − T_ref)(φ_N − φ_P), φ exact ; dans une maille,
        gradient discret de φ. À température uniforme, la pression l'équilibre exactement."""
        e, dphi, fvm = self.energy, self._buoyancy[0], self.fvm
        b, T0 = float(e["beta"]), float(e["T_ref"])
        f = -b * (self.T - T0)[:, None] * self._potential_gradient()[0 if face else 1]
        return self._face_force(f, -b * (fvm.interp(self.T) - T0) * dphi) if face else f

    def _potential_gradient(self):
        """∇φ (centrifuge et pesanteur) aux faces internes et dans les mailles."""
        if self._grad_phi is None:
            self._grad_phi = self._from_steps(*self._buoyancy)
        return self._grad_phi

    def _force_without_coriolis(self):
        """Forces du second membre de l'équation de U, où −2Ω×U est implicite : le reste de Coriolis
        (`_coriolis`) est repris de l'itération précédente."""
        return self.cell_force() - self.rot.coriolis(self.U)

    def _coriolis(self, face=False):
        """Coriolis dans les mailles, ou aux faces internes, de façon que la pression puisse
        l'équilibrer exactement.

        Vitesse : moyenne de la maille tirée des débits, Σ F_f (x_f − x_P) / V. De P à N, la force est
        intégrée le long du trajet P → face → N : f_P·(x_f − x_P) + f_N·(x_N − x_f). En 2D, c'est
        exactement 2Ω(ψ_N − ψ_P) : la pression −2Ωψ l'annule et la vitesse ne dépend plus de Ω. Dans la
        maille : gradient du même potentiel (`_from_steps`). Avec −2Ω×U_P (première version), l'écart
        d'ordre 2 entre ∇p et Coriolis créait une vitesse normale aux parois et, par elle, une force
        le long du canal (6.6 % de la force motrice, Re_b = 20 000, 2Ωh/U = 0.45, 64 mailles)."""
        xp, fvm = self.xp, self.fvm
        old = self._coriolis_now                 # débits inchangés : déjà calculé
        if old is None or old[0] is not self.F_i or old[1] is not self.F_b:
            f = self.rot.coriolis(self._flux_velocity())
            jump = xp.sum(f[fvm.P] * fvm.rP - f[fvm.N] * fvm.rN, axis=1)
            g, gp = self._from_steps(jump, xp.sum(f[fvm.Pb] * fvm.nb_hat, axis=1) * fvm.dperp)
            old = self._coriolis_now = (self.F_i, self.F_b, gp, self._face_force(g, jump))
        return old[3 if face else 2]

    def _from_steps(self, jump, edge):
        """Gradient (tel que fvm.grad, puis tel que fvm.grad_p) d'un potentiel connu par ses écarts : `jump`
        d'une maille à l'autre, `edge` de la maille au pied de la perpendiculaire à la frontière. Mêmes
        opérateurs que pour la pression, qui peut donc l'équilibrer exactement, sur tout maillage."""
        fvm = self.fvm
        a, b = (1.0 - fvm.w) * jump, fvm.w * jump
        if fvm.skew is not None:
            return fvm.skew.grad_from_steps(a, b, edge, fvm)
        g = self.xp.stack([fvm._sum(fvm.P, a * fvm.Si[:, k]) + fvm._sum(fvm.N, b * fvm.Si[:, k])
                           + fvm._sum_b(edge * fvm.Sb[:, k]) for k in range(self.dim)], axis=1) / fvm.V[:, None]
        return g, g

    def _face_force(self, g, jump):
        """Force aux faces internes : g interpolé, sauf d'une maille à l'autre, où elle vaut `jump`."""
        xp, fvm = self.xp, self.fvm
        fi = fvm.interp(g)
        d2 = fvm.g / xp.sum(fvm.Si ** 2, axis=1)
        return fi + (d2 * (jump - xp.sum(fi * (fvm.rP - fvm.rN), axis=1)))[:, None] * fvm.Si

    def _flux_velocity(self):
        """Vitesse moyenne de chaque maille tirée des débits de ses faces : Σ F_f (x_f − x_P) / V."""
        xp, fvm = self.xp, self.fvm
        return xp.stack([fvm._sum(fvm.P, self.F_i * fvm.rP[:, k]) - fvm._sum(fvm.N, self.F_i * fvm.rN[:, k])
                         + fvm._sum_b(self.F_b * fvm.rb[:, k]) for k in range(self.dim)],
                        axis=1) / fvm.V[:, None]

    def _external_force(self, face=False):
        xp = self.xp
        n = self.fvm.ni if face else self.fvm.nc
        f = xp.zeros((n, self.dim)) + self.body_force_at(self._t_eval)[None, :]
        e = self.energy
        if e is not None and e["beta"] and self.rot is None:
            T = self.fvm.interp(self.T) if face else self.T
            g = xp.asarray(np.asarray(e["gravity"], dtype=float))
            f = f - float(e["beta"]) * (T - float(e["T_ref"]))[:, None] * g[None, :]
        if self.disks is not None:
            fx = self.fvm.interp(self.disks["fx"]) if face else self.disks["fx"]
            f = f + xp.stack([fx, xp.zeros_like(fx)], axis=1)
        return f

    def temperature_bc(self):
        xp = self.xp
        dp = self.fvm.dperp
        fx = self.kindTemp == 0
        a = xp.where(fx, 0.0, 1.0)
        grad = self._wall_gradient(self.T_grad, self.nu / float(self.energy["Pr"]))
        b = xp.where(fx, self.T_fixed, dp * grad)
        g = xp.where(fx, -1.0 / dp, 0.0)
        d = xp.where(fx, self.T_fixed / dp, grad)
        return a, b, g, d

    def _wall_diffusivity(self, D: float):
        """Diffusivité effective aux parois (T, scalaires) : D, ou avec les lois de paroi celle qui
        donne le flux u_τ ΔT / T⁺, T⁺ de Kader (1981) : Pr y⁺ dans la sous-couche, 2.12 ln(1 + y⁺)
        + β(Pr) au-delà (Pr = ν/D ; β de Kader). Avant C47 : D, flux 3.5 fois trop faible sur la
        plaque plane à y⁺ ≈ 95."""
        if not self.wall_function or D <= 0.0:
            return D
        xp, Pr = self.xp, self.nu / D
        yp = self.u_tau_wall * self.fvm.dperp / self.nu
        G = 0.01 * (Pr * yp) ** 4 / (1.0 + 5.0 * Pr ** 3 * yp)
        beta = (3.85 * Pr ** (1.0 / 3.0) - 1.3) ** 2 + 2.12 * np.log(Pr)
        Tp = Pr * yp * xp.exp(-G) + (2.12 * xp.log(1.0 + yp) + beta) * xp.exp(
            -1.0 / xp.maximum(G, 1e-30))
        return xp.where(yp > 1e-6, xp.maximum(self.nu * yp / xp.maximum(Tp, 1e-300), D), D)

    def _wall_gradient(self, grad, D: float):
        """Gradient normal pour un flux imposé D·grad : même flux avec la diffusivité de paroi
        effective (température de paroi donnée par la loi de paroi)."""
        return grad if not self.wall_function else grad * D / self._wall_diffusivity(D)

    def boundary_T(self, T):
        a, b, _, _ = self.temperature_bc()
        return self.fvm.face_values(T, a * T[self.fvm.Pb] + b, a != 0.0)

    def _energy_eq(self, a0=0.0, hist=None, relax=1.0):
        """Équation de la température : ∂T/∂t + ∇·(UT) = ∇·((ν/Pr + ν_t/Pr_t)∇T) + Q (Pr_t : turbulent_prandtl.py)."""
        if self.energy is None:
            return
        xp = self.xp
        fvm, s, e = self.fvm, self.settings, self.energy
        alpha = self.nu / float(e["Pr"])
        a_eff = alpha + eddy_diffusivity(self.nut, e["Pr_t"], alpha, xp)
        gam_i = alpha + eddy_diffusivity(self._nut_faces(), e["Pr_t"], alpha, xp)
        gam_b = xp.where(self.is_wall, self._wall_diffusivity(alpha), a_eff[fvm.Pb])
        bc = self.temperature_bc()
        Tb = fvm.face_values(self.T, bc[0] * self.T[fvm.Pb] + bc[1], bc[0] != 0.0)
        grad = fvm.grad(self.T, Tb)
        gconv = (fvm.limit_grad(self.T, grad, Tb) if s.convection_T == "linearUpwindLimited"
                 else None)
        diag, up, lo, rhs = fvm.assemble(self.F_i, self.F_b, gam_i, gam_b, bc, grad_phi=grad,
                                         scheme=s.convection_T, bounded=self.steady,
                                         phi=self.T, nonorth_limit=s.nonorth_limit,
                                         grad_conv=gconv, tangent=True)
        if e.get("source"):
            rhs = rhs + float(e["source"]) * fvm.V
        if self.rot is not None and e.get("cp"):      # c_p T − ½|Ω×r|² se conserve (rothalpie)
            rhs = rhs + self.rot.compression(self.F_i, self.F_b, fvm) / float(e["cp"])
        if _active(a0):
            diag = diag + a0 * fvm.V
            rhs = rhs - hist * fvm.V
        if relax < 1.0:
            rhs = rhs + (1.0 - relax) / relax * diag * self.T
            diag = diag / relax
        A = fvm.matrix(diag, up, lo)
        dT = max(float(xp.max(xp.abs(self.T_fixed))) if bool(xp.any(self.kindTemp == 0))
                 else 0.0, 1.0)
        self.residuals_now["T"] = normalized_residual(A, self.T, rhs, dT)
        self.T = fvm.lin.solve(A, rhs, self.T, s.solver_U, rtol=0.1 if self.steady else 1e-6,
                               tag="T")

    # ------------------------------------------------------------------ scalaires passifs
    def scalar_bc_coeffs(self, name):
        xp = self.xp
        dp = self.fvm.dperp
        kind, fixed, grad = self.scalar_bcs[name]
        fx = kind == 0
        a = xp.where(fx, 0.0, 1.0)
        if self.wall_function and name != "U_theta":
            grad = self._wall_gradient(grad, self.scalar_specs[name]["diffusivity"])
        b = xp.where(fx, fixed, dp * grad)
        g = xp.where(fx, -1.0 / dp, 0.0)
        d = xp.where(fx, fixed / dp, grad)
        return a, b, g, d

    def boundary_scalar(self, name, phi=None):
        a, b, _, _ = self.scalar_bc_coeffs(name)
        phi = self.scalars[name] if phi is None else phi
        return self.fvm.face_values(phi, a * phi[self.fvm.Pb] + b, a != 0.0)

    def _scalar_eqs(self, a0=0.0, hist=None, relax=1.0):
        """∂c/∂t + ∇·(Uc) = ∇·((D + ν_t/Sc_t)∇c) + S pour chaque scalaire passif."""
        xp = self.xp
        fvm, s = self.fvm, self.settings
        for name, sp in self.scalar_specs.items():
            if sp.get("swirl"):
                self._swirl_eq(a0, hist, relax)
                continue
            phi = self.scalars[name]
            D = sp["diffusivity"]
            gam = (D + eddy_diffusivity(self.nut, sp["Sc_t"], D, xp) if self.model.variables
                   else xp.full(fvm.nc, D))
            gam_i = D + eddy_diffusivity(self._nut_faces(), sp["Sc_t"], D, xp)
            gam_b = xp.where(self.is_wall, self._wall_diffusivity(D), gam[fvm.Pb])
            bc = self.scalar_bc_coeffs(name)
            phib = fvm.face_values(phi, bc[0] * phi[fvm.Pb] + bc[1], bc[0] != 0.0)
            grad = fvm.grad(phi, phib)
            gconv = (fvm.limit_grad(phi, grad, phib) if sp["scheme"] == "linearUpwindLimited"
                     else None)
            diag, up, lo, rhs = fvm.assemble(self.F_i, self.F_b, gam_i, gam_b, bc,
                                             grad_phi=grad, scheme=sp["scheme"],
                                             bounded=self.steady, phi=phi,
                                             nonorth_limit=s.nonorth_limit, grad_conv=gconv,
                                             tangent=True)
            rhs = rhs + self.scalar_source[name] * fvm.V
            if _active(a0):
                diag = diag + a0 * fvm.V
                rhs = rhs - hist[name] * fvm.V
            if relax < 1.0:
                rhs = rhs + (1.0 - relax) / relax * diag * phi
                diag = diag / relax
            A = fvm.matrix(diag, up, lo)
            kind, fixed, _ = self.scalar_bcs[name]
            scale = max(float(xp.max(xp.abs(xp.where(kind == 0, fixed, 0.0)))), 1.0)
            self.residuals_now[name] = normalized_residual(A, phi, rhs, scale)
            self.scalars[name] = fvm.lin.solve(A, rhs, phi, s.solver_U,
                                               rtol=0.1 if self.steady else 1e-6, tag=name)

    def _swirl_eq(self, a0=0.0, hist=None, relax=1.0):
        """Composante u_θ (rotation propre, axisymétrique) :
        ∂u_θ/∂t + ∇·(U u_θ) = ∇·(ν_eff∇u_θ) − c u_θ + f_θ,
        c = ν_eff/r² + (∂ν_eff/∂r)/r + u_r/r (partie positive implicite, le reste explicite)."""
        xp = self.xp
        fvm, s = self.fvm, self.settings
        W = self.scalars["U_theta"]
        nu_eff = self.nu_lam + self.nut
        gam_i = self._nu_faces()
        gam_b = xp.where(self.is_wall, self.nu_wall, nu_eff[fvm.Pb])
        bc = self.scalar_bc_coeffs("U_theta")
        Wb = fvm.face_values(W, bc[0] * W[fvm.Pb] + bc[1], bc[0] != 0.0)
        grad = fvm.grad(W, Wb)
        gconv = (fvm.limit_grad(W, grad, Wb) if s.convection_U == "linearUpwindLimited"
                 else None)
        diag, up, lo, rhs = fvm.assemble(self.F_i, self.F_b, gam_i, gam_b, bc, grad_phi=grad,
                                         scheme=s.convection_U, bounded=self.steady, phi=W,
                                         nonorth_limit=s.nonorth_limit, grad_conv=gconv,
                                         tangent=True)
        r = fvm.radius
        # ∂ν_eff/∂r : aussi pour un fluide non newtonien (oublié avant C46), avec ν de paroi
        dnu = 0.0
        if self.model.variables or self.rheology is not None:
            dnu = fvm.grad(nu_eff, nu_eff[fvm.Pb] if self.wall_function else gam_b)[:, 1]
        c = nu_eff / r ** 2 + dnu / r + self.U[:, 1] / r
        V = fvm.V
        diag = diag + xp.maximum(c, 0.0) * V
        rhs = rhs - xp.minimum(c, 0.0) * W * V
        if self.disks is not None:
            rhs = rhs + self.disks["ftheta"] * V
        if _active(a0):
            diag = diag + a0 * V
            rhs = rhs - hist["U_theta"] * V
        rel = s.relax_U if (self.steady and not _active(a0)) else 1.0
        if rel < 1.0:
            rhs = rhs + (1.0 - rel) / rel * diag * W
            diag = diag / rel
        A = fvm.matrix(diag, up, lo)
        self.residuals_now["U_theta"] = normalized_residual(A, W, rhs, self.u_scale)
        self.scalars["U_theta"] = fvm.lin.solve(A, rhs, W, s.solver_U,
                                                rtol=0.1 if self.steady else 1e-6,
                                                tag="U_theta")

    def _swirl_wall_shear(self):
        """γ̇_θn = ∂u_θ/∂n − (u_θ/r) n_r aux frontières, n vers le fluide (τ_rθ = ν r ∂(u_θ/r)/∂r)."""
        xp, fvm = self.xp, self.fvm
        W, Wb = self.scalars["U_theta"], self.boundary_scalar("U_theta")
        rb = xp.asarray(self.mesh.face_centers[self.mesh.n_internal:, 1])
        g = (W[fvm.Pb] - Wb) / fvm.dperp + Wb / xp.maximum(rb, 1e-300) * fvm.nb_hat[:, 1]
        dn = self._foot_dn(self.scalar_bc_coeffs("U_theta"), W, Wb)
        return g if dn is None else g - dn

    def torque(self, patch):
        """Couple (autour de l'axe x, sur 360°) exercé par le fluide sur une paroi."""
        xp, fvm = self.xp, self.fvm
        sl = self.patch_slices[patch]
        rb = xp.asarray(self.mesh.face_centers[self.mesh.n_internal:][sl][:, 1])
        tau = self.nu_wall[sl] * self._swirl_wall_shear()[sl]
        return 2.0 * np.pi * float(xp.sum(rb * tau * fvm.magSb[sl]))

    def scalar_fluxes(self, name):
        """Flux sortant total (convection + diffusion) de `name` à travers chaque frontière ;
        sur les frontières traversées par l'écoulement, moyenne et écart-type pondérés par
        le débit (écart-type / moyenne : défaut de mélange). Axisymétrique : sur 360°."""
        xp, fvm = self.xp, self.fvm
        sp = self.scalar_specs[name]
        a, b, g, d = self.scalar_bc_coeffs(name)
        phi = self.scalars[name]
        phib = self.boundary_scalar(name)
        D = sp["diffusivity"]
        gam_b = xp.where(self.is_wall, self._wall_diffusivity(D),
                         D + eddy_diffusivity(self.nut[fvm.Pb], sp["Sc_t"], D, xp))
        if fvm.skew is not None:                      # mêmes flux que dans l'équation
            G = fvm.grad(phi, phib)
            phib = xp.where(a != 0.0, a * phi[fvm.Pb] + b
                            + xp.sum(G[fvm.Pb] * fvm.skew.tb, axis=1), phib)
        flux = self.F_b * phib - gam_b * fvm.magSb * (g * phi[fvm.Pb] + d)
        dn = self._foot_dn((a, b, g, d), phi, self.boundary_scalar(name))
        if dn is not None:
            flux = flux - gam_b * fvm.magSb * dn
        k = 2.0 * np.pi if self.axisymmetric else 1.0
        out = {}
        for p in self.mesh.patches:
            sl = self.patch_slices[p.name]
            q = float(xp.sum(xp.abs(self.F_b[sl])))
            out[p.name] = {"flux": k * float(xp.sum(flux[sl]))}
            if q > 1e-12 * self.U_ref * float(xp.sum(fvm.magSb[sl]) + 1e-300):
                w = xp.abs(self.F_b[sl])
                mean = float(xp.sum(w * phib[sl])) / q
                out[p.name]["mean"] = mean
                out[p.name]["std"] = float(xp.sqrt(xp.sum(w * (phib[sl] - mean) ** 2) / q))
        out["source_total"] = k * float(xp.sum(self.scalar_source[name] * fvm.V))
        return out

    # ------------------------------------------------------------------ non newtonien
    def shear_rate(self):
        return self.flow().strain

    def _face_shear_rate(self):
        """γ̇ aux faces internes : gradient interpolé, dérivée entre les deux centres remplacée par
        la différence compacte."""
        xp, fvm = self.xp, self.fvm
        d = fvm.rP - fvm.rN
        d2 = xp.sum(d * d, axis=1)

        def compact(phi, grad):
            g = fvm.interp(grad)
            jump = phi[fvm.N] - phi[fvm.P] - xp.sum(g * d, axis=1)
            return g + (jump / d2)[:, None] * d
        G = self.grad_U(self.U)
        f = FlowField2D(self, fvm.interp(self.U), xp.stack(
            [compact(self.U[:, c], G[:, c, :]) for c in range(self.dim)], axis=1))
        if fvm.axisymmetric:
            f.radius = xp.maximum(xp.asarray(self.mesh.face_centers[:fvm.ni, 1]), 1e-300)
        if self.swirl:
            W = self.scalars["U_theta"]
            f._gw = compact(W, fvm.grad(W, self.boundary_scalar("U_theta")))
            f.W = fvm.interp(W)
        return f.strain

    def nut_faces(self, nut):
        """ν_t aux faces internes. Près d'une paroi, ν_t ∝ y⁴ à y⁵ : l'interpolée linéaire entre deux centres
        éloignés est trop forte. Interpolée en puissance de la distance à la paroi (log ν_t linéaire en log y)
        là où l'écart Δy des centres est grand devant y, linéaire ailleurs (poids 4(Δy/y)², au plus 1)."""
        xp, fvm = self.xp, self.fvm
        if self._near_wall is None:
            y = np.maximum(np.asarray(self.mesh.wall_distance, dtype=float), 1e-300)
            P, N = self.mesh.owner[:self.mesh.n_internal], self.mesh.neighbour
            w = np.asarray(self.backend.to_host(fvm.w), dtype=float)
            yf = w * y[P] + (1.0 - w) * y[N]
            blend = np.minimum(4.0 * ((y[N] - y[P]) / yf) ** 2, 1.0) if np.any(self.is_wall) else 0.0 * yf
            f = np.flatnonzero(blend > 1e-4)
            r = np.log(yf[f] / y[P][f]) / np.log(y[N][f] / y[P][f])
            self._near_wall = tuple(self.backend.asarray(q) for q in (f, P[f], N[f], blend[f], r))
        out = fvm.interp(nut)
        f, P, N, blend, r = self._near_wall
        a, b = (xp.maximum(nut[q], 1e-30 * self.nu) for q in (P, N))
        out[f] += blend * (a * (b / a) ** r - out[f])
        return out

    def _nu_faces(self):
        """ν + ν_t aux faces internes. Fluide non newtonien : ν(γ̇) évaluée à la face. L'interpolée
        de ν(γ̇) des cellules (avant C55) est trop forte : canal, n = 0.5, 64 mailles, débit
        −0.14 % ; à la face : −0.03 %."""
        if self.rheology is None:
            return self.nu_lam + self._nut_faces()
        return self.nu_face + self._nut_faces()

    def _nut_faces(self):
        return self.nut_faces(self.nut) if self.model.variables else self.fvm.interp(self.nut)

    def _update_viscosity(self):
        """ν = ν(γ̇) au champ de vitesse courant (sous-relaxé en stationnaire : relax) ;
        aux parois, ν au taux de cisaillement pariétal |ΔU_t/d − ((∇U)ᵀ·n)_t|, u_θ comprise."""
        if self.rheology is None:
            return
        xp, fvm = self.xp, self.fvm
        rh = self.rheology
        first, self.nu_started = not self.nu_started, True
        if first and self.steady and not bool(xp.any(self.U != self.U[0])):
            return                      # départ uniforme : aucun cisaillement à lire, ν = ν(γ̇_ref)
        new = rh(self.shear_rate(), xp)
        self.nu_lam = self._relax_viscosity("cells", self.nu_lam, new)
        self.nu_face = self._relax_viscosity("faces", self.nu_face,
                                             rh(self._face_shear_rate(), xp))
        n = fvm.nb_hat
        du = self.U[fvm.Pb] - self.U_fixed
        dn = self._foot_dn_U()
        if self.wall_grad_T is None and dn is None:
            gw = self._tangential(du, n) / fvm.dperp
        else:
            gw = du / fvm.dperp[:, None]
            gw = gw if self.wall_grad_T is None else gw - self.wall_grad_T
            gw = self._tangential(gw if dn is None else gw - dn, n)
        if self.swirl:
            gw = xp.sqrt(gw ** 2 + self._swirl_wall_shear() ** 2)
        nw = self._relax_viscosity("walls", self.nu_wall, rh(gw, xp))
        self.nu_wall = xp.where(self.is_wall, nw, self.nu_wall)

    def _relax_viscosity(self, key, old, new):
        """Sous-relaxation locale (stationnaire) : facteur `relax` au départ et au plus, divisé par
        deux là où la variation de ν change de signe (cycle), augmenté de 20 % ailleurs. Avec un
        facteur uniforme de 0.5, une cavité rhéofluidifiante (n = 0.5, Re = 100) tournait sans fin
        entre quatre états."""
        if not self.steady:
            return new
        xp, rmax = self.xp, min(self.rheology.relax, 1.0)
        d = new - old
        if key in self.nu_relax:
            w, prev = self.nu_relax[key]
            w = xp.where(d * prev < 0.0, xp.maximum(0.5 * w, 0.02 * rmax),
                         xp.minimum(1.2 * w, rmax))
        else:
            w = xp.full(d.shape, rmax)
        self.nu_relax[key] = (w, d)
        return old + w * d

    def _momentum(self, a0=0.0, hist=None, relax=1.0, theta=1.0, explicit=None):
        """Équations de U (composantes x, y[, z]) : (diag, upper, lower, rhs) sans ∇p.

        theta < 1 (Crank-Nicolson) : opérateur spatial pondéré par θ, plus la partie
        explicite `explicit` (= (1−θ)·R(Uⁿ)·V, tableau (nc, 2)). Repère tournant : le terme de
        Coriolis implicite n'y est pas (_predictor, _pressure_correction, _residual_of, coupled).
        """
        xp = self.xp
        fvm, U = self.fvm, self.U
        force = self.cell_force() if self.rot is None else self._force_without_coriolis()
        self._update_wall_function()
        self._update_open_pressure()
        self._update_viscosity()
        nu_eff = self.nu_lam + self.nut
        gam_i = self._nu_faces()
        gam_b = xp.where(self.is_wall, self.nu_wall, nu_eff[fvm.Pb])
        gradU = self.grad_U(U)
        gUf = fvm.interp(gradU)
        V = fvm.V
        Kp = self.porous_coefficients() if self.porous is not None else None
        eqs = []
        self._point_sink = 0.0        # freinage local (milieu poreux) par unité de volume
        self._slip_diag = []          # part du glissement dans chaque diagonale (3D, voir
        limited = self.settings.convection_U == "linearUpwindLimited"    # _common_diagonal)
        slip = self.kindU == 2
        # SIMPLE(C) en rotation : pseudo-pas de temps ≤ 1 / 2Ω (à convergence, rien ne change). La
        # correction de pression oublie Coriolis : au-delà, chaque itération n'avançait que de
        # 1 / (1 + (2Ω Δt)²) (canal turbulent, 2Ωh/U = 0.45 : jamais convergé)
        rate = (0.0 if self.rot is None or self.settings.algorithm.upper() == "COUPLED"
                else 2.0 * self.rot.speed)
        self._relax_local = []        # sous-relaxation effective de chaque maille, par composante
        for c in range(self.dim):
            bc = self.vector_bc(c, U)
            # gradient limité transmis (avant : linearUpwindLimited = linearUpwind en silence)
            gconv = (fvm.limit_grad(U[:, c], gradU[:, c, :], self.boundary_U(U)[:, c])
                     if limited else None)
            diag, up, lo, rhs = fvm.assemble(self.F_i, self.F_b, gam_i, gam_b, bc,
                                             grad_phi=gradU[:, c, :],
                                             scheme=self.settings.convection_U,
                                             bounded=self.steady, phi=U[:, c],
                                             nonorth_limit=self.settings.nonorth_limit,
                                             grad_conv=gconv, tangent=True)
            sd = (fvm._sum_b(xp.where(slip, -gam_b * fvm.magSb * bc[2], 0.0))
                  if self.dim == 3 else None)
            # terme ∇·(ν_eff (∇U)ᵀ) explicite
            tf_i = gam_i * xp.sum(gUf[:, :, c] * fvm.Si, axis=1)
            gb = gradU[fvm.Pb]
            tf_b = gam_b * xp.sum(gb[:, :, c] * fvm.Sb, axis=1)
            rhs += fvm.sum_faces(tf_i, tf_b)
            rhs += force[:, c] * V
            if c == 1 and fvm.axisymmetric:
                # −τ_θθ/r = −2 ν_eff u_r/r² (les autres termes de ∇·τ sont donnés exactement
                # par la divergence pondérée par r des deux termes ci-dessus)
                diag = diag + 2.0 * nu_eff * V / fvm.radius ** 2
            if c == 1 and self.swirl:
                W = self.scalars["U_theta"]
                rhs = rhs + W * W / fvm.radius * V              # force centrifuge u_θ²/r
            if Kp is not None:
                # milieu poreux : terme diagonal implicite, couplage entre composantes
                # (zone tournée, anisotrope) explicite
                diag = diag + Kp[:, c, c] * V
                rhs = rhs - sum(Kp[:, c, o] * U[:, o] for o in range(self.dim) if o != c) * V
                self._point_sink = self._point_sink + theta * Kp[:, c, c] / self.dim
            if theta != 1.0:
                diag, up, lo, rhs = theta * diag, theta * up, theta * lo, theta * rhs
                sd = None if sd is None else theta * sd
            if explicit is not None:
                rhs = rhs + explicit[:, c]
            if _active(a0):
                diag = diag + a0 * V
                rhs -= hist[:, c] * V
            if rate and relax < 1.0:
                add = xp.maximum((1.0 - relax) / relax * diag, rate * V)
                rhs += add * U[:, c]
                sd = None if sd is None else sd * (1.0 + add / diag)
                self._relax_local.append(diag / (diag + add))
                diag = diag + add
            elif relax < 1.0:
                rhs += (1.0 - relax) / relax * diag * U[:, c]
                diag = diag / relax
                sd = None if sd is None else sd / relax
            eqs.append((diag, up, lo, rhs))
            self._slip_diag.append(sd)
        return eqs

    def _predictor(self, eqs, gp, theta=1.0, rtol=0.1, solve=True):
        """Repère tournant : résidus et, si `solve`, vitesse prédite, composantes ensemble. Tolérance
        10 fois plus serrée que sans rotation : la norme est celle des trois composantes, et la plus
        petite restait bruitée (couche d'Ekman, 48 mailles : plus de 3 000 itérations au lieu de 1 600)."""
        fvm, V = self.fvm, self.fvm.V[:, None]
        b = self.xp.column_stack([e[3] for e in eqs]) - gp * V
        cor = theta * self.rot.coriolis(self.U) * V
        parts = [residual_parts(fvm.matrix(diag, up, lo), self.U[:, c], b[:, c] + cor[:, c],
                                self.u_scale) for c, (diag, up, lo, _) in enumerate(eqs)]
        norm = max(n for _, n in parts)      # commune : sinon bruit / bruit où Coriolis équilibre ∇p
        for name, (r, _) in zip(("Ux", "Uy", "Uz"), parts):
            self.residuals_now[name] = r / norm
        if solve:
            self.U = self.rot.solve_momentum(eqs, b, self.U, fvm, theta, rtol)

    def _common_diagonal(self, eqs):
        """Diagonale commune a_P des composantes de U (moyenne, cmptAv d'OpenFOAM). En 3D,
        sans la diffusion normale des faces de glissement : elle ne porte que sur la
        composante normale à la face et, pour des cellules minces contre un plan de
        symétrie, dominait la moyenne (cylindre extrudé sur une épaisseur 0.1 : divergence à
        la 4e itération) ; elle reste dans H (explicite, sur une vitesse normale ≈ 0)."""
        sd = getattr(self, "_slip_diag", None)
        if self.dim == 2 or not sd or sd[0] is None or len(sd) != len(eqs):
            return sum(e[0] for e in eqs) / len(eqs)
        return sum(e[0] - d for e, d in zip(eqs, sd)) / len(eqs)

    # ------------------------------------------------------------------ pression
    def _pressure_correction(self, eqs, ddt_corr=None, relax_p=1.0, rtol=1e-6,
                             steady_ref=None, a0t=None, transient=None):
        """steady_ref (stationnaire, voir C24 ci-dessous) : ("relax", relax_U, D_i, D_b) ou
        ("pseudo", a0) : flux de Rhie-Chow indépendant de la sous-relaxation et du
        pseudo-temps ; None : inchangé (instationnaire). transient : (coefficient du terme en temps,
        1/Δt en Euler ; poids implicite θ), voir C61."""
        xp = self.xp
        fvm, s = self.fvm, self.settings
        V = fvm.V
        H = xp.column_stack([rhs - self._offdiag_mult(up, lo, self.U[:, c])
                             for c, (diag, up, lo, rhs) in enumerate(eqs)])
        if self.rot is not None:
            th = 1.0 if transient is None else transient[1]
            H = H + self.rot.coriolis(self.U) * (th * V)[:, None]
        aP = self._common_diagonal(eqs)
        rAU = V / aP
        # diagonale commune a_P (moyenne des composantes, cmptAv d'OpenFOAM) ; l'écart propre
        # à chaque composante (symétrie, terme circonférentiel) passe dans H, pour que
        # U = HbyA − rAU ∇p vérifie exactement l'équation de quantité de mouvement
        HbyA = xp.column_stack([(H[:, c] - (eqs[c][0] - aP) * self.U[:, c]) / aP
                                for c in range(len(eqs))])
        pb = self.boundary_p(self.p)
        gradp = fvm.grad(self.p, pb)
        gp_cell = gradp if fvm.skew is None else fvm.grad_p(self.p, pb, gradp)
        HbyA_b = self.boundary_U(HbyA, self.U)
        phiHbyA_i = xp.sum(fvm.interp(HbyA) * fvm.Si, axis=1)
        phiHbyA_b = xp.sum(HbyA_b * fvm.Sb, axis=1)
        if fvm.skew is not None:
            # asymétrie du maillage : vitesse au centre de la face, avec le gradient de U
            # (champ lisse ; celui de HbyA contient les sauts de rAU d'une cellule à l'autre)
            phiHbyA_i = phiHbyA_i + fvm.skew.flux(
                self.U, self.boundary_U(self.U), fvm.Si)
        if self._has_force():
            # force évaluée AUX FACES (comme le gradient de pression) au lieu de
            # l'interpolation de la force des cellules : l'équilibre hydrostatique
            # (flottabilité ⇄ ∇p) est représenté sans courants parasites.
            fc, ff = self.cell_force(), self.cell_force(face=True)
            phiHbyA_i = phiHbyA_i + xp.sum(
                (fvm.interp(rAU)[:, None] * ff - fvm.interp(rAU[:, None] * fc)) * fvm.Si, axis=1)
            # faces à gradient de p imposé (= f·n) : flux de force compensé → débit inchangé
            fb = xp.sum(self._boundary_force() * fvm.Sb, axis=1)
            phiHbyA_b = phiHbyA_b + xp.where(self.kindP == 1, rAU[fvm.Pb] * fb, 0.0)

        def rhie_chow(r):
            """⟨r(∇p − f)⟩·S − r_f (∇_f p − f_f)·S, avec la dernière pression."""
            rf = fvm.interp(r)
            D = xp.sum(fvm.interp(r[:, None] * gp_cell) * fvm.Si, axis=1) \
                - rf * fvm.g * (self.p[fvm.N] - self.p[fvm.P])
            if not fvm.orthogonal:
                D = D - fvm.nonorth_flux(rf, gradp, self.p, s.nonorth_limit)
            if self._has_force():
                D = D + xp.sum((rf[:, None] * ff - fvm.interp(r[:, None] * fc)) * fvm.Si, axis=1)
            return D

        def rhie_chow_b(r):
            """Le même écart aux faces à pression imposée (vitesse à gradient nul)."""
            _, _, pg0, pd0 = self.pressure_bc()
            return xp.where(self.kindP == 0, r[fvm.Pb] * (
                xp.sum(gp_cell[fvm.Pb] * fvm.Sb, axis=1)
                - fvm.magSb * (pg0 * self.p[fvm.Pb] + pd0)), 0.0)

        if steady_ref is not None and steady_ref[0] == "relax":
            # C24 : à convergence, D = φ − interp(U)·S est le terme de Rhie-Chow de
            # coefficient rAU = relax_U·V/a_P(physique) : la solution convergée dépendait
            # de relax_U (NACA C_d −0.6 % de 0.7 à 0.5). Correction de Majumdar (1988) :
            # + (1 − α)·D de l'itération précédente ⇒ à convergence D = D(rAU)/α, le terme
            # de V/a_P physique (le flux du solveur couplé), partie non orthogonale et
            # forces comprises. Sans gradient de pression explicite : la correction non
            # orthogonale différée n'est pas amplifiée (substitution explicite essayée :
            # résidus du NACA bloqués 30 fois plus haut).
            _, rel, D_i, D_b = steady_ref
            if self._relax_local:
                # α propre à chaque maille (rotation) : à convergence, D = D(χ V/a_P) exactement
                local = sum(self._relax_local) / len(self._relax_local)
                rel, rel_b = fvm.interp(rAU) / fvm.interp(rAU / local), local[fvm.Pb]
                r0 = self.chi * rAU / local
                phiHbyA_i = phiHbyA_i + (1.0 - rel) * D_i + rel * rhie_chow(r0) - rhie_chow(rAU)
                phiHbyA_b = phiHbyA_b + xp.where(self.kindP == 0, (1.0 - rel_b) * D_b, 0.0) \
                    + rel_b * rhie_chow_b(r0) - rhie_chow_b(rAU)
            elif rel < 1.0:
                phiHbyA_i = phiHbyA_i + (1.0 - rel) * D_i
                phiHbyA_b = phiHbyA_b + xp.where(self.kindP == 0, (1.0 - rel) * D_b, 0.0)
            if not self._relax_local and _active(self.chi - 1.0):
                phiHbyA_i = phiHbyA_i + rhie_chow((self.chi - 1.0) * rAU)
                phiHbyA_b = phiHbyA_b + rhie_chow_b((self.chi - 1.0) * rAU)
        elif steady_ref is not None:
            # pseudo-temps a0 par cellule (pseudo_cfl) : le coefficient varie d'une cellule
            # à l'autre, la forme de Majumdar ne serait pas exacte ; terme explicite qui
            # substitue rAU_ref = V/a_P sans pseudo-temps (amplification de la correction
            # non orthogonale différée : 1 + a0·V/a_P, faible aux pseudo_cfl usuels).
            a0 = steady_ref[1]
            aP0 = aP - (a0 * V if _active(a0) else 0.0)
            c = self.chi * V / aP0 - rAU
            phiHbyA_i = phiHbyA_i + rhie_chow(c)
            phiHbyA_b = phiHbyA_b + rhie_chow_b(c)     # faces à pression imposée
        rAtU = rAU
        if s.algorithm.upper() == "SIMPLEC" and self.steady:
            acc = 0.0
            for e in eqs:
                acc = acc + fvm._sum(fvm.P, e[1]) + fvm._sum(fvm.N, e[2])
            H1 = -acc / len(eqs)
            rAtU = V / xp.maximum(aP - H1, 1e-3 * aP)
        elif transient is not None:
            # C61 : une correction de pression p' lisse change U de Δt ∇p', pas de V/a_P ∇p' : la
            # diffusion entre voisines n'y résiste pas. Avec V/a_P (PISO), p' est trop grande d'un
            # facteur ≈ 1 + 2 ν Δt/h² et le pas est instable dès ν Δt/h² ≈ 10 sur des mailles
            # allongées. Avec Δt (projection incrémentale) : stable quel que soit Δt (analyse de
            # von Neumann), d'ordre 2. Le milieu poreux, lui, résiste (_point_sink).
            rAtU = 1.0 / (transient[0] + self._point_sink) * xp.ones_like(aP)
        if rAtU is not rAU:
            # (rAtU − rAU) ∂p/∂n |S| avec le MÊME gradient normal (partie non orthogonale
            # comprise) que l'équation de pression, faces internes et frontières.
            drA = rAtU - rAU
            gam_d = fvm.interp(drA)
            sn = gam_d * fvm.g * (self.p[fvm.N] - self.p[fvm.P])
            if not fvm.orthogonal:
                sn = sn + fvm.nonorth_flux(gam_d, gradp, self.p, s.nonorth_limit)
            phiHbyA_i = phiHbyA_i + sn
            pa, pbb, pg, pd = self.pressure_bc()
            phiHbyA_b = phiHbyA_b + drA[fvm.Pb] * fvm.magSb * (pg * self.p[fvm.Pb] + pd)
            HbyA = HbyA - (rAU - rAtU)[:, None] * gp_cell
        if ddt_corr is not None and a0t is None:
            phiHbyA_i = phiHbyA_i + fvm.interp(rAU) * ddt_corr
        elif ddt_corr is not None:
            # c = F − U_f·S suit sa propre équation, r₀ dc/dt + c = D(χ r₀), r₀ = V/a_P sans le
            # terme en temps : c (1 + r₀ a_c) = D(χ r₀) + r₀·ddt. Avec r_AU (terme en temps
            # compris) interpolé, le point fixe et l'ordre dépendaient de Δt dès que a_P varie
            # d'une cellule à l'autre, et aux sorties (C54)
            a0, theta, ac = a0t
            r0 = theta * V / xp.maximum(aP - a0 * V, 1e-9 * aP)
            r0f, r0b = fvm.interp(r0), r0[fvm.Pb]
            phiHbyA_i = phiHbyA_i - rhie_chow(rAU) + (
                rhie_chow(self.chi * r0) + r0f * ddt_corr[0]) / (1.0 + ac * r0f)
            phiHbyA_b = phiHbyA_b - rhie_chow_b(rAU) + (
                rhie_chow_b(self.chi * r0) + r0b * ddt_corr[1]) / (1.0 + ac * r0b)
        gam_i = fvm.interp(rAtU)
        gam_b = rAtU[fvm.Pb]
        bc = self.pressure_bc()
        a_, b_, g_, d_ = bc
        rot = None
        if transient is not None:
            # forme rotationnelle (Guermond et Shen, 2004) : p ← p + p' − θν ∇·u*, u* : vitesse avant
            # correction. Sans elle, ∂p/∂n reste figé à la paroi : pression mise en place en
            # ≈ ν Δt/h² pas (convection naturelle, 50 pas : force de pression à +18 %)
            f_i = phiHbyA_i - gam_i * fvm.g * (self.p[fvm.N] - self.p[fvm.P])
            if not fvm.orthogonal:
                f_i = f_i - fvm.nonorth_flux(gam_i, gradp, self.p, s.nonorth_limit)
            f_b = phiHbyA_b - gam_b * fvm.magSb * (g_ * self.p[fvm.Pb] + d_)
            rot = transient[1] * (self.nu_lam + self.nut) * fvm.sum_faces(f_i, f_b) / V
        div_hbya = fvm.sum_faces(phiHbyA_i, phiHbyA_b)
        p_new = self.p
        n_loops = 1 if fvm.orthogonal else 1 + max(int(s.n_nonorth), 0)
        nf_used = 0.0
        for k in range(n_loops):
            # correction non orthogonale explicite, recalculée avec la dernière pression
            gp_k = gradp if k == 0 else fvm.grad(p_new, fvm.face_values(
                p_new, a_ * p_new[fvm.Pb] + b_, self.kindP == 1))
            if not fvm.orthogonal:
                nf_used = fvm.nonorth_flux(gam_i, gp_k, p_new, s.nonorth_limit)
            diag, up, lo, rhs = fvm.assemble(xp.zeros(fvm.ni), xp.zeros(fvm.nb), gam_i, gam_b,
                                             bc, grad_phi=gp_k, phi=p_new,
                                             nonorth_limit=s.nonorth_limit)
            rhs -= div_hbya
            if not self.has_fixed_p:
                diag[0] += diag[0]
            A = fvm.matrix(diag, up, lo)
            if k == 0:
                self.residuals_now["p"] = normalized_residual(A, self.p, rhs, self.u_scale ** 2)
            p_new = fvm.lin.solve(A, rhs, p_new, s.solver_p, rtol=rtol, symmetric=True,
                                  tag="p")
        # flux conservatifs (cohérents avec la dernière équation résolue)
        self.F_i = phiHbyA_i - gam_i * fvm.g * (p_new[fvm.N] - p_new[fvm.P]) - nf_used
        self.F_b = phiHbyA_b - gam_b * fvm.magSb * (g_ * p_new[fvm.Pb] + d_)
        dp = p_new - self.p
        if steady_ref is not None and _active(self.chi - 1.0):
            dp = dp + self._damp_oscillations(dp, p_new, rAtU, gam_i)
        self.p = self.p + relax_p * dp
        gradp = fvm.grad_p(self.p, self.boundary_p(self.p))
        self.U = HbyA - rAtU[:, None] * gradp
        if rot is not None:
            self.p = self.p - rot

    def _damp_oscillations(self, dp, p_new, r, r_f):
        """Stationnaire, χ < 1 : complément de la correction de pression dp. Les oscillations
        d'une maille à l'autre ne s'amortissent que par la dissipation de Rhie-Chow, d'un
        facteur 1 − ε par itération, ε = χ r_AU/r_AtU ≈ 0.025 (SIMPLEC, relax_U = 0.9). Le terme
        H(dp) = Σ_f[⟨r∇dp⟩·S − r_f ∇_f dp·S] / 2Σ_f g r_f vaut dp pour un damier et 0 pour un
        champ lisse : + 6 H(dp) les amortit 7 fois plus vite (cavité cubique : 262 → 88
        itérations). Stable jusqu'à un facteur 11 (von Neumann ; divergence mesurée à 16). La
        solution convergée ne change pas (dp = 0)."""
        xp, fvm = self.xp, self.fvm
        g = fvm.grad(dp, self.boundary_p(p_new) - self.boundary_p(self.p))
        w = r_f * fvm.g
        D = xp.sum(fvm.interp(r[:, None] * g) * fvm.Si, axis=1) - w * (dp[fvm.N] - dp[fvm.P])
        H = fvm.sum_faces(D, xp.zeros(fvm.nb)) / (
            2.0 * (fvm._sum(fvm.P, w) + fvm._sum(fvm.N, w)))
        return xp.where(self.chi < 1.0, 6.0, 0.0) * H

    # ------------------------------------------------------------------ turbulence
    def _turbulence(self, a0=0.0, hist=None, relax=1.0):
        if not self.model.variables:
            return
        flow = self.flow()
        step = Step2D(self, a0, hist or {}, relax, flow)
        new = self.model.update(self.state, flow, step)
        self.state.update(new)
        self.update_nut()

    # ------------------------------------------------------------------ stationnaire
    def _relax_T(self) -> float:
        if self.settings.relax_T is not None:
            return self.settings.relax_T
        return 0.9 if self.energy is not None and self.energy["beta"] else 1.0

    def _segregated_relax_U(self) -> float:
        """SIMPLEC à 0.9 peut diverger sur maillage très non orthogonal (triangles, hybride)."""
        return 0.9 if self.mesh.quality()["non_orthogonality_max_deg"] < 30.0 else 0.7

    def _choose_algorithm(self, model: str) -> tuple[str, str]:
        """[solver] algorithm = "auto" : (algorithme, raison). Couplé en 2D : même solution
        que SIMPLEC, 2 à 16 fois plus rapide sur 14 des 17 cas comparés (README, § 5.5) ;
        SIMPLEC là où il n'apporte rien (flottabilité, transition) ou n'existe pas."""
        for reason, on in (
                ("3D", self.dim == 3), ("carte graphique", self.backend.is_gpu),
                ("transition", model == "sst_gamma"),
                ("flottabilité", self.energy is not None and bool(self.energy.get("beta"))),
                ("relax_p imposé", self.settings.relax_p != Settings.relax_p),
                (f"plus de {AUTO_COUPLED_MAX} mailles", self.fvm.nc > AUTO_COUPLED_MAX)):
            if on:
                return "SIMPLEC", f"automatique : {reason}"
        return "coupled", "automatique"

    def _choose_pseudo_dt(self, model: str, boundaries: dict) -> None:
        """Canal ou tuyau poussé par une force de volume f, Spalart-Allmaras : à ν_t figée, le
        couplé donne d'un coup la vitesse d'équilibre, ν_t la suit avec retard, et le calcul
        tourne en rond dès Re_τ = 1000 (résidu 6e-3 après 1 500 itérations ; SIMPLEC : pas
        convergé en 800). Un pas de pseudo-temps d'une demi-hauteur h / u_τ (h = V / A_paroi,
        u_τ² = f h) converge en 165 à 337 itérations de Re_τ = 180 à 5 000, quelle que soit la
        maille en x. Autres modèles : convergent sans (150 à 760 itérations)."""
        s = self.settings
        if (model != "sa" or callable(self.body_force) or s.pseudo_dt or s.pseudo_cfl
                or s.relax_U is not None):
            return
        f = float(np.linalg.norm(np.asarray(self.body_force, float)))
        wall = [p for p in self.mesh.patches
                if str(boundaries.get(p.name, {}).get("type", p.type)).lower() == "wall"]
        area = sum(float(self.fvm.magSb[p.start - self.fvm.ni:][:p.size].sum()) for p in wall)
        if f > 0 and area > 0:
            s.pseudo_dt = float(np.sqrt(self.fvm.V.sum() / (area * f)))
            self._auto_pseudo_dt = True
            self.algorithm_choice += (" ; pseudo-temps de pas h/u_τ = "
                                      f"{s.pseudo_dt:.3g} : écoulement poussé par une force")

    def _watch_cycle(self, w: dict, tol: float) -> str | None:
        """Le calcul stationnaire tourne-t-il en rond ? Oui si, sur CYCLE_WINDOW itérations, le plus petit résidu
        n'a presque pas baissé et si le champ de vitesse est revenu près de son point de départ (chemin parcouru bien plus
        long que le déplacement). Une convergence lente mais régulière avance tout droit : elle n'est pas touchée,
        une sous-relaxation plus forte l'allongerait. Alors (1 − α)/α est doublé pour les sous-relaxations automatiques
        (0.9 → 0.82 → 0.69 → 0.53), CYCLE_CUTS fois au plus ; la solution convergée n'en dépend pas. w : état de la
        surveillance, vide au départ. Renvoie un message, ou None."""
        norm, r = self.xp.linalg.norm, max(float(v) for v in self.residuals_now.values())
        if w:
            w["path"] += float(norm(self.U - w["last"]))
            w["low"], w["n"] = min(w["low"], r), w["n"] + 1
            w["last"] = self.U.copy()
            if w["n"] < CYCLE_WINDOW:
                return None
            turning = (w["low"] > max(tol, 1e-6, CYCLE_DROP * w["best"])
                       and float(norm(self.U - w["start"])) < CYCLE_DRIFT * w["path"])
            best = r if turning else min(w["best"], w["low"])
        else:
            turning, best = False, r
        w.update(start=self.U.copy(), last=self.U.copy(), path=0.0, low=r, best=best, n=0)
        s, text = self.settings, []
        if not turning or self.relax_cuts >= CYCLE_CUTS:
            return None
        for key, auto in (("relax_U", self._auto_relax_U and not (s.pseudo_dt or s.pseudo_cfl)),
                          ("relax_turb", self._auto_relax_turb and bool(self.model.variables))):
            a = getattr(s, key)
            if auto:
                new = 0.9 if a >= 1.0 else a / (2.0 - a)
                setattr(s, key, new)
                text.append(f"{key} {a:.2g} → {new:.2g}")
        if not text:
            return None
        self.relax_cuts += 1
        return f"le calcul tourne en rond (résidu {r:.1e}) : " + ", ".join(text)

    def run_steady(self, max_iter=None, tol=None, verbose=False, log_every=50, callback=None,
                   probes=None):
        """Calcul stationnaire. Couplé choisi par algorithm = "auto" : s'il diverge, reprise
        depuis l'état initial avec SIMPLEC (cylindre hybride, SST, Re = 10⁵ : le couplé diverge
        à la 3e itération, SIMPLEC tient). Couplé demandé explicitement : divergence signalée."""
        args = dict(max_iter=max_iter, tol=tol, verbose=verbose, log_every=log_every,
                    callback=callback, probes=probes)
        if self.start_solver is not None:
            self.start_from_sst(callback, verbose)
        if self.algorithm_choice is None or self.settings.algorithm != "coupled":
            return self._run_steady(**args)
        start = {k: c for k, v in self.__dict__.items() if (c := _copy_fields(v)) is not None}
        relax_turb, t0 = self.settings.relax_turb, time.perf_counter()
        try:
            return self._run_steady(**args)
        except (FloatingPointError, RuntimeError, MemoryError) as e:    # LU : singulière, mémoire
            n = self._it_now
            what = "divergé" if isinstance(e, FloatingPointError) else f"échoué ({e})"
        for k, v in start.items():
            setattr(self, k, v)
        self._coupled_lin = None
        self.settings.algorithm, self.relax_cuts = "SIMPLEC", 0
        if self._auto_relax_U:
            self.settings.relax_U = self._segregated_relax_U()
        self.settings.relax_turb = relax_turb
        if self._auto_pseudo_dt:
            self.settings.pseudo_dt = None
        self.algorithm_choice = f"automatique : le couplé a {what} à l'itération {n}"
        if verbose:
            print(f"  le solveur couplé a {what} à l'itération {n} : reprise depuis l'état initial "
                  f"avec SIMPLEC ([solver] algorithm = \"auto\")")
        lost = time.perf_counter() - t0
        try:
            return self._run_steady(**args)
        finally:
            self.wall_time = getattr(self, "wall_time", 0.0) + lost

    def _run_steady(self, max_iter=None, tol=None, verbose=False, log_every=50, callback=None,
                    probes=None):
        xp = self.xp
        s = self.settings
        max_iter = max_iter or s.max_iter
        tol = tol or s.tol
        self.steady = True
        relax_p = s.relax_p if s.algorithm.upper() == "SIMPLEC" else min(s.relax_p, 0.3)
        self.update_nut()
        t0 = time.perf_counter()
        converged = False
        forces = []
        guard = s.forces_check if s.forces_check and self.forces() else None
        # efforts par paroi (garde-fou), poursuivis d'un appel à l'autre et par une reprise
        wall_forces = self.force_history
        n_walls = len(self.forces()) if guard else 0
        if wall_forces and len(wall_forces[-1]) != n_walls:
            wall_forces.clear()
        # sans l'historique depuis le début : fenêtre entière exigée. Le couplé converge en
        # 10 à 100 itérations : 20 suffisent (NACA repris à 1.4e-4 : 1e-7)
        full = len(wall_forces) < self.iterations_total or self.warm_start
        coupled = s.algorithm.upper() == "COUPLED"
        window = min(s.monitor_window, 20) if coupled and full else s.monitor_window
        held = False                                  # arrêt sur les résidus retenu (message)
        cycle = {}                                    # surveillance (_watch_cycle)
        for it in range(1, max_iter + 1):
            self.residuals_now = {}
            self._it_now = self.iterations_total + it
            if self.far is not None:
                self.far.update(self)
            if s.pseudo_dt or s.pseudo_cfl:
                # Pseudo-transitoire. La sous-relaxation implicite équivaut à un pas de
                # pseudo-temps local ∝ V/a_P, donc ∝ Δy²/ν près des parois : convergence en
                # O(N²) itérations sur les maillages fins et étirés. pseudo_cfl : pas local
                # fondé sur le seul Courant CONVECTIF (pas local de SU2 / pseudo-transient
                # de Fluent) ; pseudo_dt : pas global.
                if s.pseudo_cfl:
                    _, _, conv, _ = self.courant(1.0)
                    a0 = conv / s.pseudo_cfl + 1e-6 * self.U_ref / max(
                        float(np.sqrt(np.mean(self.mesh.cell_volumes))), 1e-300)
                    a0v = a0[:, None]
                else:
                    a0 = a0v = 1.0 / s.pseudo_dt
                eqs = self._momentum(a0=a0, hist=-a0v * self.U)
                a0T = {k: -a0 * _solved(k, v) for k, v in self.state.items()}
            else:
                # C24 : écart flux − vitesse interpolée de l'itération précédente (correction
                # de Majumdar dans _pressure_correction)
                D_i = self.F_i - self.face_flux(self.U)
                D_b = self.F_b - xp.sum(self.boundary_U(self.U) * self.fvm.Sb, axis=1)
                eqs = self._momentum(relax=s.relax_U)
            gp3 = (None if self.fvm.skew is None         # une fois : opérateurs plus coûteux
                   else self.fvm.grad_p(self.p, self.boundary_p(self.p)))
            if self.rot is not None:
                self._predictor(eqs, gp3 if gp3 is not None else self.fvm.grad(
                    self.p, self.boundary_p(self.p)), rtol=0.01, solve=not coupled)
            for c, (diag, up, lo, rhs) in enumerate(eqs if self.rot is None else ()):
                A = self.fvm.matrix(diag, up, lo)
                gp = (self.fvm.grad(self.p, self.boundary_p(self.p)) if gp3 is None
                      else gp3)[:, c] * self.fvm.V
                b = rhs - gp
                self.residuals_now[("Ux", "Uy", "Uz")[c]] = normalized_residual(
                    A, self.U[:, c], b, self.u_scale)
                if not coupled:
                    self.U[:, c] = self.fvm.lin.solve(A, b, self.U[:, c], s.solver_U,
                                                      rtol=0.1, tag="U")
            if not coupled and self._blown_up():               # avant la pression
                raise FloatingPointError(_diverged(f"à l'itération {it}"))
            if coupled:
                # vitesse et pression résolues ensemble (voir coupled.py)
                from .coupled import coupled_step
                if s.pseudo_dt or s.pseudo_cfl:
                    coupled_step(self, eqs, a0=a0)
                else:
                    coupled_step(self, eqs, relax=s.relax_U)
                if self._blown_up():         # avant la turbulence (matrice de NaN : erreur brute)
                    raise FloatingPointError(_diverged(f"à l'itération {it}"))
            else:
                pseudo = bool(s.pseudo_dt or s.pseudo_cfl)
                self._pressure_correction(
                    eqs, relax_p=relax_p, rtol=0.01,
                    steady_ref=("pseudo", a0) if pseudo else ("relax", s.relax_U, D_i, D_b))
            if s.pseudo_dt or s.pseudo_cfl:
                self._turbulence(a0=a0, hist=a0T, relax=s.relax_turb)
                if self.energy is not None:
                    self._energy_eq(a0=a0, hist=-a0 * self.T)
            else:
                self._turbulence(relax=s.relax_turb)
                self._energy_eq(relax=self._relax_T())
            self._scalar_eqs(relax=s.relax_scalar)
            cont = float(xp.sum(xp.abs(self.fvm.div(self.F_i, self.F_b))) /
                         (self.u_scale * self.fvm.total_area + 1e-300))
            rec = {"iteration": self.iterations_total + it, **self.residuals_now,
                   "continuity": cont}
            self.history.append(rec)
            if not all(np.isfinite(float(v)) for v in rec.values()) or self._blown_up():
                raise FloatingPointError(_diverged(f"à l'itération {it}"))
            if probes:
                rec.update(probes(self))            # sondes (NaN possible hors domaine)
            if verbose and (it % log_every == 0 or it == 1):
                # L8 : valeurs des sondes à part, après les résidus (avant : mêlées)
                pr = "  ".join(f"{k}={v:.4g}" for k, v in rec.items()
                               if k.startswith("probe"))
                print("  it %5d  " % it + "  ".join(
                    f"{k}={v:.2e}" for k, v in rec.items()
                    if k != "iteration" and not k.startswith("probe"))
                    + (f"  | sondes : {pr}" if pr else ""))
            if s.monitor_tol or guard:
                walls = self.forces().values()
                if s.monitor_tol:
                    forces.append(xp.concatenate([f["total"] for f in walls]))
                if guard:
                    wall_forces.append(np.stack([np.asarray(
                        f["total"].get() if hasattr(f["total"], "get") else f["total"],
                        dtype=float) for f in walls]))
            if s.monitor_tol:
                w = s.monitor_window
                if len(forces) > w:
                    ref = xp.maximum(xp.abs(forces[-1]), 1e-12 * self.u_scale ** 2)
                    if xp.max(xp.abs(forces[-1] - forces[-1 - w]) / ref) < s.monitor_tol:
                        converged = "forces"
            if callback and callback(self, it):
                break                                  # arrêt demandé (interface graphique)
            if max(v for k, v in self.residuals_now.items()) < tol:
                if guard is None or _forces_settled(wall_forces, guard, window, full=full,
                                                    total=self.iterations_total + it,
                                                    floor=1e-3 * self._friction_sum()):
                    converged = True
                elif verbose and not held:
                    held = True
                    print(f"  it {it} : résidus < tol, mais efforts encore en variation "
                          f"(> {guard:g} relatif) : poursuite ([solver] forces_check)")
            if converged:
                break
            note = self._watch_cycle(cycle, tol)
            if note and verbose:
                print(f"  it {it} : {note}")
        self.converged = converged
        self.iterations = it
        self.iterations_total += it
        self.wall_time = time.perf_counter() - t0
        if verbose:
            how = " (efforts stabilisés)" if converged == "forces" else ""
            print(f"  {'convergé' if converged else 'NON convergé'}{how} en {it} itérations "
                  f"({self.wall_time:.1f} s)")
        return bool(converged)

    # ------------------------------------------------------------------ instationnaire
    def courant(self, dt: float | None = None):
        """(Co, Dn, taux_conv, taux_diff) : nombre de Courant convectif (définition
        OpenFOAM : 0.5·Σ|φ_f|/V·Δt) et nombre de diffusion Dn = Σ ν_f|S|²/(d·S)/V·Δt
        (maxima sur les cellules) ; les taux sont par unité de Δt."""
        xp = self.xp
        fvm = self.fvm
        dt = self.dt if dt is None else dt
        nu_eff = self.nu_lam + self.nut
        nu_f = self._nu_faces() * fvm.g
        nu_w = self.nu if self.rheology is None else self.nu_wall
        nu_b = xp.where(self.kindU != 1, xp.where(self.is_wall, nu_w, nu_eff[fvm.Pb])
                        * fvm.magSb / fvm.dperp, 0.0)
        diff = (fvm._sum(fvm.P, nu_f) + fvm._sum(fvm.N, nu_f)
                + fvm._sum(fvm.Pb, nu_b)) / fvm.V
        if self.porous is not None:
            # résistance poreuse : valeur propre réelle négative, comme la diffusion (Dn
            # compte les deux pour la stabilité des schémas explicites)
            K = self.porous_coefficients()
            diff = diff + xp.max(xp.diagonal(K, axis1=1, axis2=2), axis=1)
        if self.axisymmetric:
            # −ν_eff u_r/r² (diffusion : valeurs propres jusqu'à −2 Dn/Δt, d'où ½) ; oublié avant C63,
            # adjust_dt faisait diverger les schémas explicites, première maille sur l'axe
            diff = diff + 0.5 * nu_eff / fvm.radius ** 2
        aF = xp.abs(self.F_i)
        conv = 0.5 * (fvm._sum(fvm.P, aF) + fvm._sum(fvm.N, aF)
                      + fvm._sum(fvm.Pb, xp.abs(self.F_b))) / fvm.V
        return float(conv.max() * dt), float(diff.max() * dt), conv, diff

    def _stable_dt(self, info, dt_old):
        """Pas de temps respectant max_co (et la limite de diffusion des schémas explicites)."""
        xp = self.xp
        s = self.settings
        _, _, conv, diff = self.courant(1.0)
        if info["kind"] == "explicit":
            # combinaison des limites convective, de Coriolis et diffusive du schéma
            rate = xp.max((conv + self._coriolis_rate()) / min(s.max_co, info["co_max"])
                          + diff / info["dn_max"])
        else:
            rate = conv.max() / s.max_co
        dt = 0.9 / rate if rate > 0 else s.max_dt
        if dt_old is not None:
            dt = min(dt, 1.2 * dt_old)                  # croissance lissée (comme OpenFOAM)
        return min(dt, s.max_dt)

    def _coriolis_rate(self) -> float:
        """Coriolis compté comme un nombre de Courant (schémas explicites) : valeurs propres ± 2iΩ,
        stables jusqu'à 2ΩΔt = 1.73 en RK3 et 2.83 en RK4 ; 0.7 · 2ΩΔt ≤ co_max donne 1.71 et 2.0
        (RK2, AB2 : 1.2 et 0.7, faiblement instables sans viscosité)."""
        return 0.0 if self.rot is None else 1.4 * self.rot.speed

    def auto_time_scheme(self, dt: float) -> str:
        """Choix automatique (études `microrans schemes` et cylindre Re = 100, README) :
        - RK3 explicite (3 à 5× moins cher que PIMPLE à précision égale en convection
          dominante) si le Δt demandé respecte sa stabilité et que la diffusion ne limite
          pas le pas ;
        - sinon Crank-Nicolson en laminaire (au même Δt, amplitude de portance du cylindre
          0.345 contre 0.389 en BDF2 ; valeur convergée ≈ 0.31-0.32) ;
        - BDF2 (L-stable) avec un modèle de turbulence, des zones poreuses (termes sources
          raides), ou si Crank-Nicolson demande θ > 0.62 pour rester stable (_stable_cn_weight :
          Courant de plus de 12, triangles, hybride, linearUpwind). En dessous, il reste plus précis
          que BDF2 au même Δt : cylindre Re = 100, C_l 0.383 contre 0.473 à Courant 3.7, 0.463
          contre 0.612 à 7.4 (valeur convergée 0.31)."""
        xp = self.xp
        info = TIME_SCHEMES["rk3"]
        _, _, conv, diff = self.courant(1.0)
        conv = conv + self._coriolis_rate()
        dt_conv = info["co_max"] / max(conv.max(), 1e-300)
        dt_diff = info["dn_max"] / max(diff.max(), 1e-300)
        explicit_ok = xp.max(conv * dt / info["co_max"] + diff * dt / info["dn_max"]) <= 1.0
        if self.model.variables or self.porous is not None or self._stable_cn_weight(dt) > 0.62:
            return "backward"
        if dt_diff < 0.5 * dt_conv or not explicit_ok:
            return "crankNicolson"
        return "rk3"

    def run_transient(self, dt: float, t_end: float, verbose=False, log_every=50,
                      callback=None, probes=None):
        """Intégration en temps physique jusqu'à t_end.

        Schémas (Settings.time_scheme) : voir TIME_SCHEMES. Implicites (PIMPLE) : euler,
        backward (BDF2 à pas variable), crankNicolson. Explicites à projection : rk1, rk2,
        rk3 (SSP), rk4, ab2. Si Settings.adjust_dt, Δt suit max_co (et la limite de
        diffusion des schémas explicites). probes : fonction(solver) -> dict par pas.
        """
        s = self.settings
        self.steady = False
        self.update_nut()
        name = canonical_time_scheme(s.time_scheme)
        restart = self._restart_hist
        self._restart_hist = None
        if name == "auto":
            # même schéma qu'avant l'arrêt : le choix dépend du champ de départ, qui a changé
            same = restart and restart.get("scheme") and dt <= 1.01 * max(restart["dt"])
            name = restart["scheme"] if same else self.auto_time_scheme(dt)
        s.time_scheme = name
        info = TIME_SCHEMES[name]
        if restart is not None and s.adjust_dt and self.dt > 0:
            self.dt = self._stable_dt(info, self.dt)     # suite exacte d'un calcul repris
        else:
            self.dt = float(dt)
            if s.adjust_dt:
                self.dt = min(self.dt, self._stable_dt(info, None))
        if not s.adjust_dt and info["kind"] == "explicit":
            co, dn, _, _ = self.courant(self.dt)
            co += self._coriolis_rate() * self.dt
            if co / info["co_max"] + dn / info["dn_max"] > 1.0:
                import warnings
                warnings.warn(f"Δt = {self.dt:.3g} au-delà de la limite de stabilité de "
                              f"{name} (Co = {co:.2f}, Dn = {dn:.2f}, limites "
                              f"{info['co_max']:.2f} / {info['dn_max']:.2f}) : risque de "
                              f"divergence. Réduire Δt ou activer adjust_dt.")
        series = self.series = []
        t0 = time.perf_counter()
        n = 0
        step = self._pimple_step if info["kind"] == "implicit" else self._explicit_step
        self._hist = restart or {"U": [], "F": [], "Fb": [], "state": [], "dt": [], "R": [],
                                 "T": [], "scalars": []}
        eps = 1e-9 * max(abs(t_end), 1.0)
        self._oscillating, self._oscillation_told = [], False
        while self.time < t_end - eps:
            n += 1
            if s.adjust_dt and n > 1:
                self.dt = self._stable_dt(info, self.dt)
            if s.adjust_dt or n == 1:
                # dernier pas raccourci / allongé pour tomber exactement sur t_end
                remaining = t_end - self.time
                if self.dt > remaining or remaining - self.dt < 0.05 * self.dt:
                    self.dt = remaining
            if self.far is not None:
                self.far.update(self, self.dt)
            step(name, info)
            if self._blown_up():
                raise FloatingPointError(_diverged(f"à t = {self.time:.4g}", steady=False))
            if info["kind"] == "implicit":
                self._watch_oscillations(n)
            co, dn, _, _ = self.courant()
            rec = {"time": self.time, "dt": self.dt, "Co": co, **self.residuals_now}
            if info["kind"] == "explicit":
                rec["Dn"] = dn
            if probes:
                rec.update(probes(self))
            series.append(rec)
            if verbose and (n % log_every == 0 or n == 1):
                print(f"  t={self.time:.4f}  " + "  ".join(
                    f"{k}={v:.3e}" for k, v in rec.items() if k != "time"))
            if callback and callback(self, n):
                break
        self.wall_time = time.perf_counter() - t0
        self.time_steps = n
        return series

    # ---------------------------------------------------------------- PIMPLE (implicite)
    def _push_history(self):
        h = self._hist
        h["U"].insert(0, self.U.copy())
        h["F"].insert(0, self.F_i.copy())
        h["Fb"].insert(0, self.F_b.copy())
        h["state"].insert(0, {k: v.copy() for k, v in self.state.items()})
        h["T"].insert(0, self.T.copy() if self.energy is not None else None)
        h.setdefault("scalars", []).insert(0, {k: v.copy() for k, v in self.scalars.items()})
        h["dt"].insert(0, self.dt)
        h["steps"] = h.get("steps", 0) + 1
        for key in ("U", "F", "Fb", "state", "dt", "T", "scalars"):
            del h[key][3:]

    def _pimple_step(self, name, info):
        s, fvm = self.settings, self.fvm
        dt = self.dt
        if not self._hist["U"]:
            self._push_history()                      # niveau n
        h = self._hist
        U_old, st_old = h["U"][0], h["state"][0]
        theta, explicit = 1.0, None
        if name == "crankNicolson":
            # partie explicite (1−θ)·R(Uⁿ, tⁿ) évaluée avec les champs de l'instant n
            theta = self._cn_weight()
            self._t_eval = self.time
            R0 = self._spatial_operator()
            explicit = (1.0 - theta) * R0
        # Euler ou BDF2 à pas variable : a·φⁿ⁺¹ + Σ b_k φⁿ⁻ᵏ. En Crank-Nicolson, la turbulence,
        # les scalaires et l'écart c des débits suivent BDF2 (L-stable)
        a0, b = 1.0 / dt, (-1.0 / dt,)
        if name in ("backward", "crankNicolson") and len(h["U"]) >= 2:
            w = dt / h["dt"][1]
            a0 = (1.0 + 2.0 * w) / ((1.0 + w) * dt)
            b = (-(1.0 + w) / dt, w * w / ((1.0 + w) * dt))
        aT, histT = a0, {k: sum(bk * _solved(k, h["state"][n][k]) for n, bk in enumerate(b))
                         for k in st_old}
        if name == "backward":
            histU = sum(bk * h["U"][n] for n, bk in enumerate(b))
        else:
            a0, histU = 1.0 / dt, -U_old / dt
        gaps = [self._flux_gap(h["U"][n], h["F"][n], h["Fb"][n]) for n in range(len(b))]
        if s.ddt_phi_coeff == 1.0:
            corr_kw = {"a0t": (a0, theta, aT), "ddt_corr": tuple(
                -sum(bk * g[i] for bk, g in zip(b, gaps)) for i in range(2))}
        else:                                        # forme d'OpenFOAM, dépendante de Δt
            bU = b if name == "backward" else (-1.0 / dt,)
            corr_kw = {"ddt_corr": -self._ddt_coef(gaps[0][0], h["F"][0])
                       * sum(bk * g[0] for bk, g in zip(bU, gaps))}
        self.time += dt
        self._t_eval = self.time
        for outer in range(s.n_outer):
            self.residuals_now = {}
            final = outer == s.n_outer - 1
            eqs = self._momentum(a0=a0, hist=histU, relax=1.0, theta=theta, explicit=explicit)
            gp = fvm.grad_p(self.p, self.boundary_p(self.p))
            if self.rot is not None:
                self._predictor(eqs, gp, theta=theta, rtol=1e-4)
            gp = gp * fvm.V[:, None]
            for c, (diag, up, lo, rhs) in enumerate(eqs if self.rot is None else ()):
                A = fvm.matrix(diag, up, lo)
                b = rhs - gp[:, c]
                self.residuals_now[("Ux", "Uy", "Uz")[c]] = normalized_residual(
                    A, self.U[:, c], b, self.u_scale)
                self.U[:, c] = fvm.lin.solve(A, b, self.U[:, c], s.solver_U, rtol=1e-4,
                                             tag="U")
            for corr in range(s.n_corr):
                last = final and corr == s.n_corr - 1
                self._pressure_correction(eqs, rtol=1e-6 if last else 0.01,
                                          transient=(a0, theta), **corr_kw)
            if final or s.turbulence_every_outer:
                self._turbulence(a0=aT, hist=histT)
            if self.energy is not None:
                self._energy_eq(a0=aT, hist=self._T_hist(aT, name))
            if self.scalars:
                self._scalar_eqs(a0=aT, hist=self._scalar_hist(name))
        self._push_history()

    def _cn_weight(self) -> float:
        """θ de Crank-Nicolson pour ce pas. À θ = 0.5, les petites échelles gardent leur amplitude ;
        les corrections explicites (convection d'ordre 2, diffusion non orthogonale) les amplifient
        alors, sans message : cylindre à maillage hybride, C_d = 20 000 ; en O 192 × 128 à Courant 1.85,
        C_d ± 0.5 et Strouhal 2 au lieu de 0.16 (C61). Deux premiers pas en Euler (Rannacher, 1984 ;
        l'ordre 2 est gardé) si ν Σg Δt/V > 10 (mailles fines de paroi) : un départ brusque y fait,
        sinon, osciller la vitesse à chaque pas, sans s'amortir (facteur (1 − x/2) / (1 + x/2))."""
        th = self.settings.cn_theta
        if th != "auto":
            return float(th)
        if self._hist["steps"] <= 2 and self.courant(self.dt)[1] > 10.0:
            return 1.0
        return self._stable_cn_weight(self.dt)

    def _stable_cn_weight(self, dt: float) -> float:
        """Plus petit θ stable, arrondi au-dessus : enveloppe de l'analyse de von Neumann en 2D (κ de
        −1 à 0.5, 1 à 3 itérations externes, tout ν Δt/h² ; tools/audit/c25_stabilite_theta.py).
        θ = 0.5 suffit jusqu'à un Courant C de 1 ; ensuite, κ ≥ 0 : 0.565 à C = 2, 0.604 à 5, 0.63 à
        15 ; linearUpwind (κ = −1) : 1 − 0.5/C. Diffusion non orthogonale : θ > (1 + ε)/2, ε : sa
        part. À θ = 0.55, précision peu changée (cylindre Re = 100, Δt = 0.05 : C_d 1.322 au lieu de
        1.325, valeur convergée 1.310). BDF2 et Euler sont stables à tout C testé (200)
        avec les mêmes corrections explicites."""
        xp, fvm, s = self.xp, self.fvm, self.settings
        co, _, _, diff = self.courant(dt)
        th = 0.5
        if s.convection_U != "upwind" and co > 1.0:
            kappa = float(xp.min(xp.asarray(fvm.kappa))) if s.convection_U == "kappa" else -1.0
            th += (0.13 - 0.37 * min(kappa, 0.0)) * (1.0 - 1.0 / co)
            th += 0.05 * float(np.log10(max(co / 10.0, 1.0)))
        if not fvm.orthogonal:
            k = self._nu_faces() * fvm.g * xp.linalg.norm(fvm.kvec, axis=1) / xp.linalg.norm(
                fvm.Si, axis=1)
            k = (fvm._sum(fvm.P, k) + fvm._sum(fvm.N, k)) / fvm.V
            eps = float(xp.max(xp.where(k * dt > 0.1, k / (diff + 1e-300), 0.0)))
            th += 0.5 * eps + min(0.05, 2.0 * eps)
        return min(th, 1.0)

    def _watch_oscillations(self, n: int) -> None:
        """Vitesse qui repart en arrière à chaque pas : |Uⁿ⁺¹ − 2Uⁿ + Uⁿ⁻¹| > 2 |Uⁿ⁺¹ − Uⁿ⁻¹|, avec
        plus de 0.1 % de la vitesse maximale. Mesuré : au plus 0.6 sur 15 calculs sains (jusqu'à
        Δt = 1/6 de la période du lâcher), 5 à 120 sur 5 calculs instables que rien ne
        signalait (C_d de −3 800 à 20 000)."""
        h = self._hist["U"]
        if len(h) < 3:
            return
        xp = self.xp
        d1 = xp.linalg.norm(h[0] - h[2])
        bad = bool(xp.linalg.norm(h[0] - 2.0 * h[1] + h[2]) > 2.0 * d1) and bool(
            xp.max(xp.abs(h[0] - h[1])) > 1e-3 * xp.max(xp.abs(h[0])))
        self._oscillating.append(bad)
        if n % 50 == 0 and len(self._oscillating) >= 50 and all(self._oscillating[-50:]) \
                and not self._oscillation_told:
            import warnings
            self._oscillation_told = True
            warnings.warn(f"t = {self.time:.4g} : " + OSCILLATIONS)

    def oscillates(self) -> bool:
        """Oscillations d'un pas à l'autre sur plus de la moitié de la seconde moitié du calcul."""
        w = getattr(self, "_oscillating", [])
        w = w[len(w) // 2:]
        return len(w) >= 5 and sum(w) > 0.5 * len(w)

    def _flux_gap(self, U, F_i, F_b):
        """Écart entre les débits et la vitesse des cellules interpolée : faces internes, faces à
        pression imposée (0 sur les autres : vitesse imposée)."""
        gb = F_b - self.xp.sum(self.boundary_U(U) * self.fvm.Sb, axis=1)
        return F_i - self.face_flux(U), self.xp.where(self.kindP == 0, gb, 0.0)

    def _ddt_coef(self, c1, F_old):
        """Coefficient de la correction ddtCorr du flux. 1 (défaut) : formulation cohérente
        de Tuković, Perić & Jasak (2018) — les flux aux faces gardent leur propre dérivée
        temporelle, résultat indépendant de Δt, ordre du schéma conservé. None : coefficient
        adaptatif historique d'OpenFOAM (1 − |c|/|φ|), qui rend la solution dépendante de Δt."""
        xp = self.xp
        k = self.settings.ddt_phi_coeff
        if k is None:
            return 1.0 - xp.minimum(xp.abs(c1) / (xp.abs(F_old) + 1e-30), 1.0)
        return k

    def _T_hist(self, a0, name):
        """Termes d'histoire de T (Euler ou BDF2 à pas variable, comme la turbulence)."""
        h = self._hist
        T1 = h["T"][0]
        if name in ("backward", "crankNicolson") and len(h["T"]) >= 2:
            w = self.dt / h["dt"][1]
            return -(1.0 + w) / self.dt * T1 + w * w / ((1.0 + w) * self.dt) * h["T"][1]
        return -T1 / self.dt

    def _scalar_hist(self, name):
        """Termes d'histoire des scalaires (mêmes schémas que T)."""
        h = self._hist
        lv = h["scalars"]
        out = {}
        for k in self.scalars:
            if name in ("backward", "crankNicolson") and len(lv) >= 2 and k in lv[1]:
                w = self.dt / h["dt"][1]
                out[k] = (-(1.0 + w) / self.dt * lv[0][k]
                          + w * w / ((1.0 + w) * self.dt) * lv[1][k])
            else:
                out[k] = -lv[0][k] / self.dt
        return out

    def _setup_accuracy(self):
        """C55 : facteur χ de la dissipation de Rhie-Chow (par cellule), κ, parois d'ordre 2."""
        xp, fvm, s = self.xp, self.fvm, self.settings
        n = sum(xp.bincount(k, minlength=fvm.nc) for k in (fvm.P, fvm.N, fvm.Pb))
        aligned = n >= (4 if self.dim == 2 else 6)        # quadrangles, hexaèdres
        self.chi = s.rhie_chow
        if self.chi == "auto":
            # triangles, prismes, tétraèdres : pression bruitée avec χ < 1
            self.chi = xp.where(aligned, 0.25, 1.0)
            if float(xp.min(self.chi)) == float(xp.max(self.chi)):
                self.chi = float(self.chi[0])
        else:
            self.chi = float(self.chi)
        self._chi_b = self.chi if isinstance(self.chi, float) else self.chi[fvm.Pb]
        fvm.kappa = s.convection_kappa
        if fvm.kappa == "auto":
            fvm.kappa = xp.where(aligned[fvm.P] & aligned[fvm.N], 1.0 / 3.0, 0.0)
            if float(xp.min(fvm.kappa)) == float(xp.max(fvm.kappa)):
                fvm.kappa = float(fvm.kappa[0])
        fvm.wall2 = self.is_wall if s.wall_order == 2 and not self.wall_function else None

    def _spatial_operator(self):
        """R(U)·V = b − A·U : convection + diffusion + forces volumiques (sans pression),
        avec les schémas et conditions aux limites de l'équation implicite."""
        return self._residual_of(self._momentum())

    def _residual_of(self, eqs):
        R = self.xp.empty_like(self.U)
        for c, (diag, up, lo, rhs) in enumerate(eqs):
            R[:, c] = rhs - diag * self.U[:, c] - self._offdiag_mult(up, lo, self.U[:, c])
        return R if self.rot is None else R + self.rot.coriolis(self.U) * self.fvm.V[:, None]

    def _rates(self):
        """Vitesses de variation (sans pression) de X = (U, c), c = F − U_f·S écart des débits aux
        faces internes et à pression imposée ; X. Même équation que les schémas implicites,
        r₀ dc/dt + c = ⟨χr₀(∇p − f)⟩·S − (χr₀)_f(∇_f p − f_f)·S, r₀ = V/a_P ; la projection apporte
        ⟨∇p⟩ − ∇_f p. Sans elle, c ∝ Δt : l'état final dépendait de Δt (C54)."""
        xp, fvm = self.xp, self.fvm
        eqs = self._momentum()
        r0 = fvm.V / self._common_diagonal(eqs)
        ci, cb = self._flux_gap(self.U, self.F_i, self.F_b)
        gp = self._projection_grad_p()
        G, ff = gp, 0.0
        if self._has_force():
            G = gp - self.cell_force()
            ff = xp.sum(self.cell_force(face=True) * fvm.Si, axis=1)
        r0f, rc = fvm.interp(r0), self.chi * r0
        rG, gpf = fvm.flux(xp.concatenate([rc[:, None] * G, gp], axis=1))
        q = fvm.interp(rc) / r0f if _active(self.chi - 1.0) else 1.0
        Rci, Rcb = (rG - ci) / r0f + q * ff - gpf, -cb / r0[fvm.Pb]
        if _active(self.chi - 1.0):              # la projection apporte ∇_f p entier : (1 − χ) en trop
            gpc = fvm.g * (self.p[fvm.N] - self.p[fvm.P])
            if not fvm.orthogonal:
                gpc = gpc + fvm.nonorth_flux(xp.ones(fvm.ni), self._projection_grad_p(raw=True),
                                             self.p, self.settings.nonorth_limit)
            _, _, pg, pd = self.pressure_bc()
            Rci = Rci + (1.0 - q) * gpc
            Rcb = Rcb + xp.where(self.kindP == 0, (1.0 - self._chi_b) * (
                fvm.magSb * (pg * self.p[fvm.Pb] + pd)
                - xp.sum(gp[fvm.Pb] * fvm.Sb, axis=1)), 0.0)
        return ((self._residual_of(eqs) / fvm.V[:, None], Rci, Rcb),
                (self.U, ci, cb))

    def _projection_grad_p(self, raw=False):
        """Gradient de la pression de la dernière projection (gardé, sinon calculé) : celui de
        l'équation de quantité de mouvement (fvm.grad_p) ou, `raw`, fvm.grad."""
        if getattr(self, "_gp_proj", (None,))[0] is not self.p:
            g = self.fvm.grad(self.p, self.boundary_p(self.p))
            self._gp_proj = self.p, self.fvm.grad_p(self.p, self.boundary_p(self.p), g), g
        return self._gp_proj[2 if raw else 1]

    # ---------------------------------------------------------------- projection (explicite)
    def _poisson(self):
        """Laplacien géométrique de pression (Γ = 1) : constant, factorisé une seule fois."""
        xp = self.xp
        if getattr(self, "_poisson_cache", None) is None:
            fvm = self.fvm
            bc = self.pressure_bc()
            diag, up, lo, rhs_bc = fvm.assemble(xp.zeros(fvm.ni), xp.zeros(fvm.nb),
                                                xp.ones(fvm.ni), xp.ones(fvm.nb), bc)
            if not self.has_fixed_p:
                diag = diag.copy()
                diag[0] += diag[0]
            L = fvm.matrix(diag, up, lo)
            if fvm.nc < 100000 and not self.backend.is_gpu:
                from scipy.sparse.linalg import splu
                lu = splu(L.tocsc(), permc_spec="MMD_AT_PLUS_A")
                solve = lambda b, x0: lu.solve(b)                       # noqa: E731
            else:
                from ..linalg import fcg
                M = fvm.lin.amg.setup(L)
                solve = lambda b, x0: fcg(L, b, x0, M, 1e-9, 500)[0]     # noqa: E731
            self._poisson_cache = (L, rhs_bc, solve)
        return self._poisson_cache

    def _project(self, Ustar, ci, cb, tau):
        """U* → champ à divergence (des flux) nulle : −∇·(τ∇p) = −∇·φ*, φ* = U*_f·S + c*."""
        xp = self.xp
        fvm = self.fvm
        L, rhs_bc, solve = self._poisson()
        if self.variable_p:
            self._update_open_pressure()
        _, _, g_, d_ = self.pressure_bc()
        if self.variable_p or self._has_force():
            # pression totale ou moyenne, gradient imposé f·n variable (force dépendant du temps, de T
            # ou de U) : seul le second membre change
            rhs_bc = fvm._sum_b(fvm.magSb * d_)          # comme fvm.assemble (Γ = 1)
        if fvm.skew is None:
            Ub, sk = self.boundary_U(Ustar), 0.0
        else:       # asymétrie : valeurs au centre des faces de U (estimé), pas de U*
            Us = Ustar - tau * self._projection_grad_p()
            Ub = self.boundary_U(Ustar, Us)
            sk = fvm.skew.flux(Us, self.boundary_U(Us), fvm.Si)
        Fi = fvm.flux(Ustar) + sk + ci
        # paroi, entrée : le gradient imposé f·n équilibre la force ; sans elle dans φ*, un débit
        # −τ f·n |S| traversait les parois (C63 : convection naturelle en RK3, vitesse fausse de 31 %)
        Fb = xp.sum(Ub * fvm.Sb, axis=1) + cb + tau * fvm.magSb * xp.where(self.kindP == 0, 0.0, d_)
        rhs = rhs_bc - fvm.sum_faces(Fi, Fb) / tau
        nf = 0.0
        if not fvm.orthogonal:
            # correction non orthogonale explicite avec la dernière pression connue
            gp = fvm.grad(self.p, self.boundary_p(self.p))
            nf = fvm.nonorth_flux(xp.ones(fvm.ni), gp, self.p, self.settings.nonorth_limit)
            rhs = rhs + fvm._sum(fvm.P, nf) - fvm._sum(fvm.N, nf)
        p = solve(rhs, self.p)
        self.F_i = Fi - tau * (fvm.g * (p[fvm.N] - p[fvm.P]) + nf)
        self.F_b = Fb - tau * fvm.magSb * (g_ * p[fvm.Pb] + d_)
        self.p = p
        self.U = Ustar - tau * self._projection_grad_p()

    def _explicit_step(self, name, info):
        """Runge-Kutta explicite à projection à chaque étage (Sanderse & Koren 2012), ou
        Adams-Bashforth 2. La pression est le multiplicateur de Lagrange de chaque étage."""
        dt, t_n = self.dt, self.time
        st_old = {k: v.copy() for k, v in self.state.items()}
        T0 = self.T.copy() if self.energy is not None else None
        S0 = {k: v.copy() for k, v in self.scalars.items()}
        F0 = (self.F_i.copy(), self.F_b.copy())
        self._t_eval = t_n
        R, X0 = self._rates()

        def advance(coefs, rates, tau):
            self.F_i, self.F_b = F0
            self._project(*(x + dt * sum(a * R[k] for a, R in zip(coefs, rates) if a)
                            for k, x in enumerate(X0)), tau)

        if name == "ab2":
            if self._hist["R"]:
                w = dt / self._hist["dt"][0]                 # AB2 à pas variable
                coefs, rates = (1.0 + 0.5 * w, -0.5 * w), (R, self._hist["R"][0])
            else:
                coefs, rates = (1.0,), (R,)                  # 1er pas : Euler explicite
            self._hist["R"] = [R]
            self._hist["dt"] = [dt]
            advance(coefs, rates, dt)
        else:
            A, b, c = RK_TABLES[name]
            Rs = [R]
            for i in range(1, len(b)):
                advance(A[i][:i], Rs, c[i] * dt)
                self._t_eval = t_n + c[i] * dt
                Rs.append(self._rates()[0])
            advance(b, Rs, dt)
        self.time = t_n + dt
        self.residuals_now = {}
        if self.model.variables:
            # turbulence : Euler implicite (termes sources raides) après le pas de U
            self._turbulence(a0=1.0 / dt, hist={k: -_solved(k, v) / dt for k, v in st_old.items()})
        if self.energy is not None:
            self._energy_eq(a0=1.0 / dt, hist=-T0 / dt)
        if self.scalars:
            self._scalar_eqs(a0=1.0 / dt, hist={k: -v / dt for k, v in S0.items()})

    # ------------------------------------------------------------------ matériel
    def to_cpu(self):
        """Rapatrie champs et opérateurs sur CPU (post-traitement après un calcul GPU)."""
        if not self.backend.is_gpu:
            return self
        h = self.backend.to_host
        for name in ("U", "p", "F_i", "F_b", "nut", "kindU", "U_fixed", "kindP", "p_fixed",
                     "p0_mask", "p0",
                     "kindT", "is_wall", "kindTemp", "T_fixed", "T_grad", "nu_wall",
                     "wall_grad_T",
                     "u_tau_wall"):
            setattr(self, name, h(getattr(self, name)))
        self.state = {k: h(v) for k, v in self.state.items()}
        self.scalars = {k: h(v) for k, v in self.scalars.items()}
        self.scalar_source = {k: h(v) for k, v in self.scalar_source.items()}
        self.scalar_bcs = {k: tuple(h(a) for a in v) for k, v in self.scalar_bcs.items()}
        if self.porous is not None:
            self.porous = {**self.porous, **{k: h(self.porous[k]) for k in ("D", "F", "zone")}}
        if self.disks is not None:
            self.disks = {**self.disks, "fx": h(self.disks["fx"]),
                          "ftheta": h(self.disks["ftheta"]),
                          "masks": [h(q) for q in self.disks["masks"]]}
        if not isinstance(self.nu_lam, float):
            self.nu_lam, self.nu_face = h(self.nu_lam), h(self.nu_face)
        if self.energy is not None:
            self.T = h(self.T)
        self.model.d = h(self.model.d)
        self.model.wall_nodes = h(self.model.wall_nodes)
        self.settings.backend = "cpu"
        self.fvm = FVM(self.mesh, "cpu", self.axisymmetric, numba=self.settings.numba,
                       threads=self.settings.threads, gradient=self.settings.gradient)
        self.backend, self.xp = self.fvm.backend, self.fvm.xp
        if self.rot is not None:
            self.rot.xp, self.rot._asarray = self.xp, self.backend.asarray
            self.rot._set(self.mesh)
        self._setup_accuracy()
        self._poisson_cache = self._near_wall = None
        return self

    # ------------------------------------------------------------------ post-traitement
    def _nu_wall_mol(self, sl):
        """Viscosité du terme (∇U)ᵀ·n : moléculaire (ν_t = 0 à la paroi ; une loi de paroi donne
        déjà le frottement total)."""
        return self.nu_wall[sl] if self.rheology is not None else self.nu

    def wall_traction(self, sl):
        """Frottement × aire du fluide sur les faces de paroi `sl` : ν[(U_P − U_paroi)/d −
        (∇U)ᵀ·n]|S|. Second terme nul sur une paroi à vitesse uniforme ; oublié avant C45 :
        couple d'un cylindre tournant faux (−36 % en Taylor-Couette, rayons 0.5 et 1)."""
        fvm = self.fvm
        du = self.U[fvm.Pb[sl]] - self.U_fixed[sl]
        F = (self.nu_wall[sl] * fvm.magSb[sl] / fvm.dperp[sl])[:, None] * du
        dn = self._foot_dn_U()
        if dn is not None:
            F = F - (self.nu_wall[sl] * fvm.magSb[sl])[:, None] * dn[sl]
        if self.wall_grad_T is None:
            return F
        return F - (self._nu_wall_mol(sl) * fvm.magSb[sl])[:, None] * self.wall_grad_T[sl]

    def _foot_dn(self, bc, phi, phi_b):
        """Complément de ∂φ/∂n (vers l'extérieur) sur les frontières à valeur imposée variable,
        le même que dans l'équation (fvm.tangent_dn) ; None s'il est nul partout."""
        fvm = self.fvm
        if fvm.wall2 is None and not fvm.varying_patches(bc):
            return None
        return fvm.tangent_dn(bc, fvm.grad(phi, phi_b), phi)

    def _foot_dn_U(self):
        """_foot_dn des composantes de la vitesse, (faces, dim), ou None."""
        fvm = self.fvm
        if fvm.skew is None and fvm.wall2 is None:
            return None
        bcs = [self.vector_bc(c, self.U) for c in range(self.dim)]
        if fvm.wall2 is None and not any(fvm.varying_patches(bc) for bc in bcs):
            return None
        G = self.grad_U(self.U)
        return self.xp.stack([fvm.tangent_dn(bc, G[:, c, :], self.U[:, c])
                              for c, bc in enumerate(bcs)], axis=1)

    def _friction_sum(self) -> float:
        """Plus grand Σ|frottement| des parois (sans compensation entre faces opposées)."""
        xp = self.xp
        return max((float(xp.sum(xp.abs(self.wall_traction(self.patch_slices[p.name]))))
                    for p in self.mesh.patches if p.type == "wall"), default=0.0)

    def forces(self, patches=None):
        """Efforts (par unité d'envergure en 2D, totaux en 3D ; ρ = 1) sur des patches :
        pression + frottement."""
        xp = self.xp
        fvm = self.fvm
        names = patches or [p.name for p in self.mesh.patches if p.type == "wall"]
        out = {}
        pb = self.static_p_b()
        for name in names:
            sl = self.patch_slices[name]
            Fp = xp.sum(pb[sl, None] * fvm.Sb[sl], axis=0)
            Fv = xp.sum(self.wall_traction(sl), axis=0)
            out[name] = {"pressure": Fp, "viscous": Fv, "total": Fp + Fv}
        return out

    def moment(self, patch, center=(0.0, 0.0)):
        """Moment (par unité d'envergure, ρ = 1) des efforts de pression et de frottement
        sur `patch` autour de `center`, convention aéronautique : positif = cabrer, soit le
        sens HORAIRE pour un écoulement selon +x (profil : C_m,BA = −C_l/4 si la portance
        s'applique au quart de corde). Jusqu'ici le sens trigonométrique était renvoyé
        (signe opposé, contraire à ce qu'annonçait cette documentation)."""
        xp = self.xp
        fvm = self.fvm
        sl = self.patch_slices[patch]
        pb = self.static_p_b()[sl]
        dF = pb[:, None] * fvm.Sb[sl] + self.wall_traction(sl)
        # 3D : moment autour de l'axe parallèle à z passant par `center` (x, y seuls servent)
        r = self.backend.asarray(self.mesh.face_centers[self.mesh.n_internal:][
            self.patch_slices[patch]][:, :2] - np.asarray(center, float)[:2])
        return -float(xp.sum(r[:, 0] * dF[:, 1] - r[:, 1] * dF[:, 0]))

    def wall_shear(self, patch):
        """(abscisse curviligne implicite) centres de faces, τ_w signé (tangente locale), y⁺."""
        xp = self.xp
        fvm = self.fvm
        sl = self.patch_slices[patch]
        Pb = fvm.Pb[sl]
        n = fvm.nb_hat[sl]
        du = self.U[Pb] - self.U_fixed[sl]
        if self.wall_grad_T is not None:                        # paroi tournante (C45)
            du = du - (self._nu_wall_mol(sl) * fvm.dperp[sl]
                       / self.nu_wall[sl])[:, None] * self.wall_grad_T[sl]
        dn = self._foot_dn_U()
        if dn is not None:
            du = du - fvm.dperp[sl][:, None] * dn[sl]
        if self.dim == 2:
            t = xp.column_stack([-n[:, 1], n[:, 0]])
            ut = xp.sum(du * t, axis=1)
        else:                                     # 3D : norme de la vitesse tangentielle
            ut = self._tangential(du, n)
        tau = self.nu_wall[sl] * ut / fvm.dperp[sl]
        mag = xp.abs(tau)
        if self.swirl:                            # y⁺ : frottement total, u_θ comprise
            mag = xp.sqrt(tau ** 2 + (self.nu_wall[sl] * self._swirl_wall_shear()[sl]) ** 2)
        yplus = fvm.dperp[sl] * xp.sqrt(mag) / self.nu
        xf = self.mesh.face_centers[self.mesh.n_internal:][sl]
        return xf, tau, yplus

    def mean_fields(self) -> dict:
        """Moyennes et écarts-types temporels (si [output] average_from est donné)."""
        return self.averager.fields() if self.averager is not None else {}

    def fields(self) -> dict:
        xp = self.xp
        out = {"U": self.U, "p": self.static_p(), "U_mag": xp.linalg.norm(self.U, axis=1),
               "vorticity": self.flow().vorticity}
        if self.rot is not None:
            out["p_reduced"] = self.p
            out["U_absolute"] = self.U + self.backend.asarray(
                self.rot.frame_velocity(self.mesh.cell_centers))
        out.update(self.mean_fields())
        if self.model.variables:
            out["nut_over_nu"] = self.nut / self.nu
            out.update(self.state)
            if getattr(self.model, "f_rotation", None) is not None:
                out["f_rotation"] = self.model.f_rotation
        if self.energy is not None:
            out["T"] = self.T
        out.update(self.scalars)
        if self.rheology is not None:
            out["viscosity"] = self.nu_lam
            out["shear_rate"] = self.shear_rate()
        out["wall_distance"] = self.mesh.wall_distance
        return out

    def bulk_temperature(self, x):
        """Température de mélange Σ u_x T V / Σ u_x V de la tranche de cellules dont
        l'étendue en x contient chaque abscisse de `x` (conduites orientées selon x)."""
        xp = self.xp
        m = self.mesh
        nodes_x = np.where(m.cell_nodes >= 0, m.points[np.maximum(m.cell_nodes, 0), 0], np.nan)
        lo, hi = np.nanmin(nodes_x, axis=1), np.nanmax(nodes_x, axis=1)
        w = self.backend.to_host(self.U[:, 0] * self.fvm.V)
        T = self.backend.to_host(self.T)
        out = np.empty(len(x))
        for i, xi in enumerate(np.asarray(x, float)):
            sel = (lo <= xi) & (xi <= hi)
            out[i] = np.sum(w[sel] * T[sel]) / np.sum(w[sel]) if np.any(sel) else np.nan
        return xp.asarray(out) if self.backend.is_gpu else out

    def port_report(self):
        """Entrées et sorties d'un écoulement interne (rien avec un champ lointain) : débit sortant (volume par
        seconde ; 2D : par unité de profondeur ; axisymétrique : sur 360°), pression statique moyenne (surface),
        pression totale et température moyennes (débit). Repère tournant : vitesses relatives ; p_total_reduced =
        p_total − ½|Ω×r|², conservée sans perte. Renvoie (table par frontière, perte de charge de l'entrée à la
        sortie), ou None."""
        kinds = {n: b["type"] for n, b in self.boundaries.items()}
        if "farfield" in kinds.values():
            return None
        fvm, host = self.fvm, self.backend.to_host
        A, F, p, U = (np.asarray(host(a), dtype=float) for a in (
            fvm.magSb, self.F_b, self.static_p_b(), self.boundary_U(self.U)))
        H = p + 0.5 * np.sum(U ** 2, axis=1)
        if self.swirl:
            H = H + 0.5 * np.asarray(host(self.boundary_scalar("U_theta")), dtype=float) ** 2
        T = None if self.energy is None else np.asarray(host(self.boundary_T(self.T)), dtype=float)
        cols = {"p_total": H, "p_total_reduced": None if self.rot is None else H - np.asarray(host(self.rot.phi_b)),
                "T": T}
        out, power = {}, 0.0
        for name, sl in self.patch_slices.items():
            Q = float(F[sl].sum()) if kinds.get(name) in ("inlet", "outlet", "pressure_inlet") else 0.0
            if abs(Q) <= 1e-9 * self.u_scale * A[sl].sum():
                continue
            out[name] = {"flow_rate": Q * (2.0 * np.pi if self.axisymmetric else 1.0),
                         "p": float(p[sl] @ A[sl] / A[sl].sum()),
                         **{k: float(F[sl] @ v[sl]) / Q for k, v in cols.items() if v is not None}}
            power -= Q * out[name].get("p_total_reduced", out[name]["p_total"])
        q_in = -sum(d["flow_rate"] for d in out.values() if d["flow_rate"] < 0.0)
        if not q_in or all(d["flow_rate"] < 0.0 for d in out.values()):
            return None
        return out, power * (2.0 * np.pi if self.axisymmetric else 1.0) / q_in

    def wall_heat_flux(self, patch):
        """(T_paroi, flux q entrant dans le fluide, en unités cinématiques q/(ρ c_p))."""
        fvm = self.fvm
        sl = self.patch_slices[patch]
        alpha = self._wall_diffusivity(self.nu / float(self.energy["Pr"]))
        alpha = alpha if isinstance(alpha, float) else alpha[sl]
        Tb, bc = self.boundary_T(self.T), self.temperature_bc()
        # ∂T/∂n de l'équation, pas (T_b − T_P)/d : T_b est au centre de la face, pas au pied de
        # la perpendiculaire (flux imposé en triangles : q affiché faux de C37 à C50)
        q = bc[2][sl] * self.T[fvm.Pb[sl]] + bc[3][sl]
        dn = self._foot_dn(bc, self.T, Tb)
        return Tb[sl], alpha * (q if dn is None else q + dn[sl])
