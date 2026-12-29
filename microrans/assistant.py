"""Règles de l'assistant (arbre du modèle, maillage réglé par la physique,
diagnostic après calcul). Aucun import de Qt : tout est testable et utilisable sans
interface ; les vues sont dans gui/assistant.py.

« Assistant » veut dire ici règles explicites : chaque valeur proposée porte sa raison et sa
source, chaque constat du diagnostic porte la valeur mesurée, l'action et le passage de la
documentation (ou la mesure) qui le justifie. Pas de modèle de langage, pas de réseau.

Trois parties :
1. `case_tree`    : état de chaque étape du cas (validate.check_case + maillage + résultats) ;
2. `propose_mesh` : première maille, couches, domaine et finesse à partir de Re et du modèle ;
3. `diagnose`     : constats sur un calcul terminé (summary.json + historique des résidus).
"""
from __future__ import annotations

import copy
import json
import math
import re
from dataclasses import dataclass, field

import numpy as np

# --------------------------------------------------------------------------- états
OK, TODO, ERROR, WARN, STALE, NONE = ("ok", "a_completer", "erreur", "avertissement",
                                      "perime", "vide")
STATE_LABELS = {OK: "complet", TODO: "à compléter", ERROR: "erreur",
                WARN: "à vérifier", STALE: "périmé", NONE: "pas encore fait / sans objet"}
_RANK = {NONE: 0, OK: 1, STALE: 2, WARN: 3, TODO: 4, ERROR: 5}


def worst(states) -> str:
    """État d'un nœud parent : le plus grave de ses enfants (vide si tous le sont)."""
    return max(states, key=_RANK.__getitem__, default=NONE)


@dataclass
class Node:
    """Nœud de l'arbre. page : étape de l'interface (« maillage », « physique »…) ; path :
    clé du cas à montrer, ex. ("physics", "nu") ou ("boundary", "inlet", "U")."""
    key: str
    label: str
    value: str = ""
    state: str = OK
    messages: list = field(default_factory=list)
    page: str = ""
    path: tuple | None = None
    children: list = field(default_factory=list)

    def walk(self):
        yield self
        for c in self.children:
            yield from c.walk()

    def find(self, key):
        return next((n for n in self.walk() if n.key == key), None)


# --------------------------------------------------------------------------- lecture du cas
def _g(v) -> str:
    """Nombre court en français (4 chiffres significatifs)."""
    if isinstance(v, bool):
        return "oui" if v else "non"
    if isinstance(v, int):
        return f"{v:,}".replace(",", " ")
    if isinstance(v, float):
        return f"{v:.4g}"
    if isinstance(v, (list, tuple)):
        return "(" + ", ".join(_g(x) for x in v) + ")"
    return str(v)


def g2(v: float) -> str:
    """2 chiffres significatifs, sans notation 2.3e+02."""
    return _g(float(f"{v:.2g}"))


def _num(v):
    return float(v) if isinstance(v, (int, float)) and not isinstance(v, bool) else None


def _sec(cfg, name) -> dict:
    d = cfg.get(name)
    return d if isinstance(d, dict) else {}


def turbulence_model(cfg) -> str:
    from .models import canonical_name
    try:
        return canonical_name(str(_sec(cfg, "physics").get("model") or "laminar"))
    except ValueError:
        return "laminar"


def reference_velocity(cfg, mesh=None):
    """U_ref du calcul (même règle que fv2d.solver.choose_reference_velocity) ; sans
    maillage : à partir des vitesses constantes ; None si un débit ou une formule décide."""
    ph = _sec(cfg, "physics")
    if ph.get("reference_velocity") is not None:
        return _num(ph["reference_velocity"])
    bcs = _sec(cfg, "boundary")
    if mesh is not None:
        from .fv2d.solver import choose_reference_velocity
        try:
            return choose_reference_velocity(None, mesh, bcs, bool(ph.get("axisymmetric")))[0]
        except Exception:                            # noqa: BLE001 — cas incomplet
            return None
    inflow, walls = [], []
    for spec in bcs.values():
        if not isinstance(spec, dict) or spec.get("type") not in ("inlet", "farfield", "wall"):
            continue
        U = spec.get("U")
        if spec["type"] == "inlet" and ("flow_rate" in spec or U is None):
            return None
        if U is None:
            continue
        if not all(_num(c) is not None for c in U):
            return None
        v = math.sqrt(sum(float(c) ** 2 for c in U))
        if v > 0.0:
            (walls if spec["type"] == "wall" else inflow).append(v)
    found = inflow or walls
    return max(found) if found else 1.0


def viscosity(cfg, mesh=None):
    """ν (m²/s) : donnée, ou U L / Re ; None si indéterminée."""
    ph = _sec(cfg, "physics")
    nu = _num(ph.get("nu"))
    if nu is not None:
        return nu if nu > 0 else None
    Re, U = _num(ph.get("reynolds")), reference_velocity(cfg, mesh)
    if Re is None or Re <= 0 or U is None:
        return None
    return U * float(ph.get("reference_length", 1.0)) / Re


@dataclass
class Body:
    """Corps vu par l'écoulement : longueur dans le sens de U∞, épaisseur en travers, plus
    grande dimension (corde, diamètre)."""
    name: str
    length: float
    thickness: float
    size: float
    perimeter: float
    center: tuple
    kind: str                                        # « profil » ou « non profilé »


# épaisseur / longueur à partir de laquelle un corps est traité comme « non profilé »
# (cylindre 1, plaque en travers ≫ 1, NACA 0012 à 4° : 0.17) : choix, pas une mesure
BLUFF = 0.5


def bodies(cfg, base_dir=".") -> list[Body]:
    """Dimensions des [[bodies]] (contours illisibles ignorés : signalés par la vérification
    du cas)."""
    from .mesh2d.geometry import shape_from_dict
    a = math.radians(_num(_sec(cfg, "physics").get("angle_of_attack")) or 0.0)
    out = []
    for i, spec in enumerate(cfg.get("bodies") or []):
        try:
            sh = shape_from_dict(dict(spec), base_dir)
            P = sh.boundary_curve(n=400)
        except Exception:                            # noqa: BLE001
            continue
        s, t = P @ [math.cos(a), math.sin(a)], P @ [-math.sin(a), math.cos(a)]
        L, e = float(np.ptp(s)), float(np.ptp(t))
        size = float(np.linalg.norm(P[:, None] - P[None], axis=2).max())
        per = float(np.linalg.norm(P - np.roll(P, 1, axis=0), axis=1).sum())
        out.append(Body(str(spec.get("name", f"corps {i + 1}")), L, e, size, per,
                        tuple(float(c) for c in 0.5 * (P.min(axis=0) + P.max(axis=0))),
                        "non profilé" if e >= BLUFF * L else "profil"))
    return out


def expected_boundaries(cfg, base_dir=".") -> list[str] | None:
    """Noms des frontières AVANT de mailler, déduits de [mesh], [domain], [[bodies]] ; None
    s'il faut lire ou construire le maillage (fichier importé, préréglage)."""
    from .mesh2d.builder import _outer
    from .mesh2d.geometry import shape_from_dict
    m = _sec(cfg, "mesh")
    kind = str(m.get("type", "unstructured")).lower()
    per = {str(p) for pair in m.get("periodic") or [] for p in pair[:2]}
    if "preset" in m or kind == "file":
        return None
    try:
        if kind == "hole":
            from .mesh3d.hole import PATCHES
            names = list(PATCHES)
        elif kind == "disk":
            names = [str(m.get("name", "wall"))]
        elif kind in ("rectangle", "box"):
            nm = _sec(m, "names")
            sides = ["left", "right", "bottom", "top"] + (["back", "front"] if kind == "box"
                                                          else [])
            names = [str(nm.get(s, s)) for s in sides]
        elif kind == "blocks":
            names = list(m.get("patches") or {})
        else:
            names = []
            for spec in cfg.get("bodies") or []:
                names += shape_from_dict(dict(spec), base_dir).patch_names()
            names += (["farfield"] if kind in ("ogrid", "cgrid") else
                      _outer(cfg).patch_names())
    except Exception:                                # noqa: BLE001 — géométrie incomplète
        return None
    if m.get("cut_axis"):
        names.append("axis")
    e = m.get("extrude")
    if isinstance(e, dict):
        z = _sec(e, "names")
        per |= {str(p) for pair in e.get("periodic") or [] for p in pair[:2]}
        names += [str(z.get("back", "back")), str(z.get("front", "front"))]
    return [n for n in dict.fromkeys(names) if n not in per]


# --------------------------------------------------------------------------- signatures
# clés sans effet sur le résultat physique : les changer ne périme pas un calcul
_NEUTRAL = {("output",), ("sweep",), ("solver", "max_iter"), ("solver", "log_every"),
            ("solver", "numba"), ("solver", "threads"), ("solver", "backend")}


def flatten(cfg, prefix=()) -> dict:
    out = {}
    for k, v in cfg.items():
        p = prefix + (str(k),)
        if isinstance(v, dict):
            out.update(flatten(v, p))
        elif isinstance(v, list) and v and all(isinstance(x, dict) for x in v):
            for i, x in enumerate(v):
                out.update(flatten(x, p + (str(i + 1),)))
        else:
            out[p] = v
    return out


def changed_keys(before: dict, after: dict) -> list[str]:
    """Réglages qui ont changé depuis le calcul (hors clés sans effet physique), en clair."""
    a, b = flatten(before), flatten(after)
    out = []
    for p in dict.fromkeys([*a, *b]):
        if p[:1] in _NEUTRAL or p[:2] in _NEUTRAL:
            continue
        va, vb = a.get(p), b.get(p)
        if json.dumps(va, default=str) == json.dumps(vb, default=str):
            continue
        if _num(va) is not None and _num(va) == _num(vb):           # 1 et 1.0
            continue

        def t(v):
            return "—" if v is None else _g(v)
        out.append(f"[{'.'.join(p[:-1])}] {p[-1]} : {t(va)} → {t(vb)}" if len(p) > 1
                   else f"{p[0]} : {t(va)} → {t(vb)}")
    return out


# --------------------------------------------------------------------------- frottement
def cf_plate(re_x: float) -> float:
    """Frottement local de la plaque plane turbulente, Schultz-Grunow : 0.370 (log₁₀ Re_x)^
    −2.584 (corrélation déjà utilisée pour valider la plaque plane, README § 6)."""
    return 0.370 * math.log10(max(re_x, 1e3)) ** -2.584


def pipe_lambda(re_d: float) -> float:
    """Loi de Prandtl (tuyau lisse) : 1/√λ = 2 log₁₀(Re √λ) − 0.8 (README § 6)."""
    x = 8.0
    for _ in range(100):
        x = 2.0 * math.log10(max(re_d, 2300.0) / x) - 0.8
    return 1.0 / x ** 2


# rapport y⁺ max / estimation « plaque plane en x = L » mesuré avec ce code (22 décembre 2026) : plaque 1.55 (lois de paroi) et 2.0 ; NACA 0012, Re = 1e6 : 1.8 (α = 0)
# et 2.5 (α = 4°) ; Re = 1e5 : 3.4 ; cylindre stationnaire, Re = 1e5 (SA) et 1e6 (SST) : 1.72
# et 1.77. Moyenne (surface) / estimation : 0.89 à 1.12 sur ces 7 calculs
# trou à arête vive (exemple, 29 décembre) : max 2.9, moyenne 1.25 fois le tuyau établi (jet décollé à l'entrée, rotation)
PEAK = {"plaque": 2.0, "profil": 2.5, "non profilé": 1.75, "établi": 1.0, "trou": 2.9}
MEAN = {"trou": 1.25}
# y⁺ visé au maximum en parois résolues (centre de la 1re maille, niveau normal). Depuis C66 et C71, SA, k-ω et SST sont à
# 3 % ou mieux jusqu'aux seuils de fv2d/report.py (YPLUS : 3.5 et 2.5) ; k-ε est déjà à +4 à +8 % à y⁺ ≤ 1
TARGET = {"sa": 1.0, "ke": 0.5, "kw": 1.0, "sst": 1.0, "sst_gamma": 1.0}


@dataclass
class WallFlow:
    """Estimation du frottement sur une paroi : u_τ typique, facteur de pointe, source."""
    kind: str
    length: float
    reynolds: float
    u_tau: float
    delta: float                                     # épaisseur de couche limite (ou h)
    source: str


def wall_flow(cfg, base_dir=".", mesh=None) -> dict[str, WallFlow] | None:
    """{paroi : WallFlow} pour les écoulements reconnus (corps en écoulement externe ;
    rectangle à parois en y : plaque, canal, tuyau) ; None sinon."""
    U, nu = reference_velocity(cfg, mesh), viscosity(cfg, mesh)
    if not U or not nu:
        return None
    turb = turbulence_model(cfg) != "laminar"
    m = _sec(cfg, "mesh")
    kind = str(m.get("type", "unstructured")).lower()

    def external(L, k):
        Re = U * L / nu
        if turb:
            return WallFlow(k, L, Re, U * math.sqrt(cf_plate(Re) / 2.0),
                            0.37 * L * Re ** -0.2,
                            "frottement de plaque plane turbulente (Schultz-Grunow) en x = L")
        return WallFlow(k, L, Re, U * math.sqrt(0.332 / math.sqrt(Re)),
                        5.0 * L / math.sqrt(Re), "plaque plane laminaire (Blasius)")
    if kind in ("ogrid", "cgrid", "unstructured", "hybrid"):
        out = {b.name: external(b.length, b.kind) for b in bodies(cfg, base_dir)}
        return out or None
    if kind == "hole":
        d, U = float(m.get("diameter", 1.0)), hole_velocity(cfg, mesh)
        if not U:
            return None
        Re = U * d / nu
        lam = pipe_lambda(Re) if turb else 64.0 / Re
        return {"hole": WallFlow("trou", d, Re, U * math.sqrt(lam / 8.0), 0.5 * d,
                                 "perte de charge du tuyau lisse (loi de Prandtl)" if turb else "écoulement de Poiseuille établi")}
    if kind != "rectangle":
        return None
    try:
        H, Lx = float(m["y1"]) - float(m["y0"]), float(m["x1"]) - float(m["x0"])
    except (KeyError, TypeError, ValueError):
        return None
    if H <= 0 or Lx <= 0:
        return None
    walls = rectangle_walls(cfg)
    if not walls:
        return None
    axi = bool(_sec(cfg, "physics").get("axisymmetric"))
    f = _num((_sec(cfg, "physics").get("body_force") or [0.0])[0]) or 0.0
    names = {walls[s] for s in walls}
    if m.get("periodic") and f > 0:                  # établi : bilan de force, exact
        k = 0.5 if axi or len(walls) == 2 else 1.0
        ut = math.sqrt(k * f * H)
        what = "bilan de force exact, u_τ² = " + ("f R / 2 (tuyau)" if axi else "f H / 2 "
                                                  "(canal)" if len(walls) == 2 else "f H")
        d = H if axi or len(walls) == 1 else 0.5 * H
        return {n: WallFlow("établi", H, U * H / nu, ut, d, what) for n in names}
    other = {"bottom": "top", "top": "bottom"}
    if len(walls) == 1 and not axi:
        side = _sec(m, "names").get(other[next(iter(walls))], other[next(iter(walls))])
        bc = _sec(_sec(cfg, "boundary"), str(side)).get("type")
        if bc != "symmetry":                         # frontière libre : plaque
            return {n: external(Lx, "plaque") for n in names}
    if axi:
        D, d = 2.0 * H, H
        lam = pipe_lambda(U * D / nu) if turb else 64.0 / (U * D / nu)
        ut, src = U * math.sqrt(lam / 8.0), "perte de charge du tuyau lisse (loi de Prandtl)"
    else:
        D = H if len(walls) == 2 else 2.0 * H        # hauteur totale du canal
        d = 0.5 * D
        cf = 0.073 * (U * D / nu) ** -0.25 if turb else 12.0 / (U * D / nu)
        ut, src = U * math.sqrt(cf / 2.0), "frottement du canal plan établi (Dean 1978)"
    return {n: WallFlow("établi", D, U * D / nu, ut, d, src if turb else
                        "écoulement de Poiseuille établi") for n in names}


def hole_velocity(cfg, mesh=None):
    """Vitesse débitante dans le trou de [mesh] type = "hole" : débit ou vitesse à l'entrée de la chambre, ramenés à la
    section du trou ; sinon la vitesse de référence."""
    m, b = _sec(cfg, "mesh"), _sec(_sec(cfg, "boundary"), "inlet")
    d = float(m.get("diameter", 1.0))
    Q, U = _num(b.get("flow_rate")), b.get("U")
    if Q:
        return abs(Q) / (0.25 * math.pi * d * d)
    if isinstance(U, (list, tuple)) and len(U) == 3 and _num(U[2]):
        return abs(float(U[2])) * (float(m.get("chamber_diameter") or 4.0 * d) / d) ** 2
    return reference_velocity(cfg, mesh)


def rectangle_walls(cfg) -> dict[str, str]:
    """{côté : nom} des parois fixes en y d'un maillage rectangle (bottom, top)."""
    nm, bnd = _sec(_sec(cfg, "mesh"), "names"), _sec(cfg, "boundary")
    out = {}
    for side in ("bottom", "top"):
        name = str(nm.get(side, side))
        if str(_sec(bnd, name).get("type", "")).lower() == "wall":
            out[side] = name
    return out


def first_heights(cfg, mesh=None) -> dict[str, float]:
    """{paroi : épaisseur de la 1re maille} : maillage construit si fourni (moyenne, hauteur =
    2 × distance du centre à la paroi), sinon réglages du cas."""
    if mesh is not None:
        ni, out = mesh.n_internal, {}
        bnd = _sec(cfg, "boundary")
        for p in mesh.patches:
            if str(_sec(bnd, p.name).get("type", p.type)).lower() != "wall" or not p.size:
                continue
            d = np.asarray(mesh.d_perp_b)[p.start - ni:p.start - ni + p.size]
            w = np.asarray(mesh.magSf)[p.start:p.start + p.size]
            out[p.name] = float(2.0 * np.sum(d * w) / np.sum(w))
        return out
    m = _sec(cfg, "mesh")
    kind = str(m.get("type", "unstructured")).lower()
    names = [str(b.get("name", f"corps {i + 1}")) for i, b in enumerate(cfg.get("bodies") or [])
             if isinstance(b, dict)]
    if kind in ("ogrid", "cgrid"):
        h = _num(m.get("first_height", 1e-3))
    elif kind == "hybrid":
        h = _num(_sec(m, "layers").get("first_height", 1e-3))
    elif kind == "hole":
        names, h = ["hole"], _num(m.get("first_height")) or float(m.get("diameter", 1.0)) / 50.0
    elif kind == "rectangle":
        from .mesh2d.blocks import grading_distribution
        try:
            g = (m.get("grading") or (1.0, 1.0))[1]
            s = grading_distribution(int(m["ny"]), g) * (float(m["y1"]) - float(m["y0"]))
        except Exception:                            # noqa: BLE001 — réglage incomplet
            return {}
        return {n: float(s[1] - s[0] if side == "bottom" else s[-1] - s[-2])
                for side, n in rectangle_walls(cfg).items()}
    else:
        return {}
    return {n: h for n in names} if h else {}


def expected_yplus(cfg, base_dir=".", mesh=None) -> dict[str, tuple[float, float]]:
    """{paroi : (y⁺ moyen, y⁺ max) attendus} avec le maillage actuel, AVANT de calculer. y⁺
    au centre de la 1re maille, comme le solveur ; {} si laminaire ou écoulement non reconnu."""
    if turbulence_model(cfg) == "laminar":
        return {}
    fl, h, nu = wall_flow(cfg, base_dir, mesh), first_heights(cfg, mesh), viscosity(cfg, mesh)
    if not fl or not h:
        return {}
    return {n: (0.5 * h[n] * f.u_tau / nu * MEAN.get(f.kind, 1.0), 0.5 * h[n] * f.u_tau / nu * PEAK[f.kind])
            for n, f in fl.items() if n in h}


def yplus_verdict(mean: float, ymax: float, treatment: str, model: str = "sa"
                  ) -> tuple[str, str]:
    """(état, phrase) pour un y⁺ attendu et le traitement de paroi du cas. Seuils : ceux du solveur (fv2d/report.py,
    YPLUS) en parois résolues ; README § 8 point 4 et § 6 pour les lois de paroi (zone tampon 5-30 moins précise)."""
    if treatment == "wall_function":
        if mean < 5:
            return WARN, "1re maille dans la sous-couche visqueuse : loi de paroi inutile"
        if mean < 30:
            return WARN, "zone tampon (5 à 30) : loi de paroi moins précise"
        if ymax > 300:
            return WARN, "au-delà de 300 : hors de la plage prévue (30 à 300)"
        return OK, "dans la plage des lois de paroi (30 à 300)"
    from .fv2d.report import YPLUS
    limit = YPLUS[model][0]
    if mean > limit or ymax > 2.0 * limit:
        return ERROR, f"au-delà du seuil {limit:g} de ce modèle : frottement et chaleur faux"
    if ymax > limit:
        return WARN, f"au-dessus du seuil {limit:g} de ce modèle à certains endroits : frottement et chaleur locaux faux"
    return OK, f"parois résolues (seuil de ce modèle : {limit:g})"


# ---------------------------------------------------------------- maillage réglé par la physique
@dataclass
class Item:
    path: tuple
    label: str
    value: object
    before: object
    why: str
    source: str


@dataclass
class Proposal:
    ok: bool
    why_not: str = ""
    level: str = "normal"
    regime: str = ""
    context: list = field(default_factory=list)      # [(grandeur, valeur)]
    items: list = field(default_factory=list)
    notes: list = field(default_factory=list)
    yplus_mean: float | None = None
    yplus_max: float | None = None
    cells: int | None = None


LEVELS = {"grossier": 0.5, "normal": 1.0, "fin": 2.0}
HOLE_LEVELS = {"grossier": 1.0, "normal": 1.5, "fin": 2.0}      # 3D : rapport 2 = 8 fois plus de mailles
# rayon du domaine / longueur du corps. Depuis C59, le champ lointain d'un corps isolé en 2D est corrigé : README § 8
# point 6b (NACA 0012) et § 6 (cylindre)
DOMAINS = {"profil": {"court": 15.0, "recommandé": 30.0, "long": 100.0},
           "non profilé": {"court": 20.0, "recommandé": 40.0, "long": 80.0}}


def farfield_corrected(cfg) -> bool:
    """La correction du champ lointain (C59) agit-elle ? Corps isolé en 2D, `farfield` et `outlet` seuls autour, sans
    flottabilité, zone poreuse, force de volume ni repère tournant (README § 8 point 6b)."""
    ph = _sec(cfg, "physics")
    if (ph.get("axisymmetric") or any(_num(c) for c in ph.get("body_force") or []) or cfg.get("porous") or cfg.get("rotation")
            or _num(_sec(cfg, "energy").get("beta"))):
        return False
    outer = [b for b in _sec(cfg, "boundary").values() if isinstance(b, dict) and b.get("type") not in ("wall", None)]
    return all(b["type"] in ("farfield", "outlet") and b.get("vortex") != "none" for b in outer)


def _domain_ratio(kind: str, domain: str, corrected: bool) -> float:
    """Longueurs de corps jusqu'au bord ; sans la correction du champ lointain, « recommandé » devient « long »."""
    return DOMAINS[kind]["long" if domain == "recommandé" and not corrected else domain]


def domain_error(kind: str, ratio: float, corrected: bool = True) -> float:
    """Écart relatif de C_d dû à un champ lointain placé à `ratio` longueurs, d'après les mesures du dépôt : NACA 0012
    (α = 4°, Re = 1e6), au plus 1 % dès 15 cordes avec la correction, +3.8 % à 30 cordes sans (ordre 1) ; cylindre
    Re = 20 : +0.45 % à 40 diamètres avec, +1.6 % sans. Autres cas : ordre de grandeur, pas une correction."""
    if kind == "profil":
        return 0.01 * max(1.0, 15.0 / ratio) if corrected else 0.038 * (30.0 / ratio)
    return 0.0045 * (40.0 / ratio) ** 1.5 if corrected else 0.016 * (40.0 / ratio) ** 1.2


def _round(v: float, n: int = 2) -> float:
    return float(f"{v:.{n}g}")


def _get(cfg, path):
    d = cfg
    for p in path:
        d = d.get(p) if isinstance(d, dict) else None
    return d


def _count(h1: float, total: float, q: float) -> int:
    """Nombre de couches de raison q, 1re épaisseur h1, pour couvrir `total`."""
    return math.ceil(math.log(1.0 + (q - 1.0) * total / h1) / math.log(q))


def propose_mesh(cfg, level: str = "normal", domain: str = "recommandé", yplus: float | None = None,
                 base_dir=".", mesh=None, first_height: float | None = None) -> Proposal:
    """Réglages de maillage déduits de Re, de la longueur des corps et du modèle.

    level : grossier / normal / fin = famille emboîtée de rapport 2 (à domaine égal), pour
    pouvoir calculer un GCI ; domain : voir DOMAINS ; yplus : visé (défaut 1 au maximum en
    parois résolues, 50 en moyenne avec lois de paroi) ; first_height : 1re maille du niveau
    normal imposée (recalage sur un y⁺ mesuré, voir `rescale_first_height`)."""
    m, ph = _sec(cfg, "mesh"), _sec(cfg, "physics")
    kind = str(m.get("type", "unstructured")).lower()
    P = Proposal(False, level=level)
    if ph.get("compressible"):
        P.why_not = "Cas compressible : non pris en charge."
        return P
    if kind in ("blocks", "file", "box") or "preset" in m:
        P.why_not = (f"Maillage « {kind} » : les tailles ne sont pas des réglages simples. "
                     "Seul le y⁺ attendu est contrôlé (nœud Maillage), si l'écoulement est "
                     "reconnu.")
        return P
    if kind == "disk":
        P.why_not = "Disque (conduite extrudée) : pas de règle ici ; régler n_side, n_radial et first_height."
        return P
    if kind == "hole":
        return _propose_hole(cfg, P, yplus, mesh)
    if isinstance(ph.get("viscosity"), dict):
        P.why_not = "Fluide non newtonien : aucune règle de maillage mesurée dans ce dépôt."
        return P
    if _num(_sec(cfg, "energy").get("beta")):
        P.why_not = ("Convection naturelle : la couche limite thermique commande le maillage, "
                     "pas Re ; aucune règle ici.")
        return P
    if ph.get("axisymmetric") and cfg.get("bodies"):
        P.why_not = ("Corps de révolution : l'effet du domaine et la finesse n'ont été mesurés "
                     "ici que pour des corps plans (cylindre, profil).")
        return P
    U, nu = reference_velocity(cfg, mesh), viscosity(cfg, mesh)
    if not nu:
        P.why_not = ("Il faut la viscosité ν ou le nombre de Reynolds, et la vitesse amont "
                     "(page Physique, page Conditions limites).")
        return P
    fl = wall_flow(cfg, base_dir, mesh)
    if not fl:
        P.why_not = ("Aucune paroi reconnue : définir le corps, ou la condition « Paroi » des "
                     "côtés y du rectangle (page Conditions limites).")
        return P
    model = turbulence_model(cfg)
    turb = model != "laminar"
    wf = turb and _sec(cfg, "solver").get("wall_treatment") == "wall_function"
    s = LEVELS[level]
    ref = min(fl.values(), key=lambda f: nu / f.u_tau / PEAK[f.kind])     # paroi la plus exigeante
    ext = ref.kind in ("profil", "non profilé")
    P.regime = "laminaire" if not turb else "lois de paroi" if wf else "parois résolues"
    P.context = [("Vitesse de référence U", _g(U)), ("Viscosité ν", _g(nu)),
                 ("Longueur L (paroi)", _g(ref.length)), ("Re = U L / ν", _g(ref.reynolds))]
    if turb:
        P.context += [("Vitesse de frottement u_τ estimée", _g(ref.u_tau)),
                      ("Épaisseur visqueuse ν / u_τ", _g(nu / ref.u_tau))]
    P.context.append(("Épaisseur de couche limite estimée" if ref.kind != "établi"
                      else "Demi-hauteur ou rayon", _g(ref.delta)))

    def add(path, label, value, why, source):
        P.items.append(Item(tuple(path), label, value, _get(cfg, path), why, source))

    # --- première maille (niveau normal), puis famille emboîtée de rapport 2
    q = 1.2 if turb else 1.1
    peak = PEAK[ref.kind]
    if wf:
        target = yplus or 50.0
        h = 2.0 * target * nu / ref.u_tau
        dplus = ref.delta * ref.u_tau / nu
        why = (f"y⁺ moyen visé {_g(target)} au centre de la 1re maille (lois de paroi : 30 à "
               f"300) : 2 × {_g(target)} × ν / u_τ, u_τ d'après : {ref.source}. Identique aux "
               "trois niveaux (la 1re maille doit rester dans la zone log).")
        src = "README § 6 (canal, y⁺ ≈ 50 : débit à −2.3 / +3.9 / 0.0 % en SA / SST / k-ω), § 8 point 4"
        if target > 0.2 * dplus:
            P.notes.append(f"Couche limite trop mince pour une loi de paroi : δ⁺ ≈ "
                           f"{dplus:.0f}, la loi log ne va que jusqu'à y⁺ ≈ 0.2 δ⁺ = "
                           f"{0.2 * dplus:.0f} < {_g(target)}. Préférer les parois résolues.")
    elif turb:
        target = yplus or TARGET[model]
        h = 2.0 * target * nu / (ref.u_tau * peak)
        why = (f"y⁺ max visé {_g(target)} au niveau normal (2.2 fois plus en grossier, 2.1 "
               f"fois moins en fin) : 2 × y⁺ × ν / u_τ, u_τ d'après : {ref.source}"
               + (f", divisé par {_g(peak)} (pointe locale de frottement, mesurée entre 1.6 et "
                  "3.4)" if peak > 1 else "") + ".")
        if model == "ke" and not yplus:
            why += " Avec k-ε, l'erreur sur λ est déjà de +4 à +8 % à y⁺ ≤ 1 dans un tuyau (couches de taux 1.2)."
        src = "docs/depannage.md § 4 (y⁺) ; README § 8 point 19"
    else:
        target, h = None, ref.delta / 50.0
        why = ("1/50 de l'épaisseur de couche limite laminaire 5 L / √Re (réglage de "
               "l'exemple cylindre Re = 100).")
        src = "exemple cylindre_re100_urans ; README § 6"
    if first_height:
        h, why = first_height, ("recalée sur le y⁺ mesuré du calcul précédent (y⁺ est "
                                "proportionnel à la 1re maille).")
    hn, qs = h, {0.5: q * q, 1.0: q, 2.0: math.sqrt(q)}[s]
    if not wf:                                       # emboîté : une maille sur deux / en deux
        h = {0.5: hn * (1.0 + q), 1.0: hn, 2.0: hn / (1.0 + math.sqrt(q))}[s]
    h = _round(h, 2)

    if ext:
        fam = "profil" if ref.kind == "profil" else "non profilé"
        ratio = _domain_ratio(fam, domain, farfield_corrected(cfg))
        Lmax = max(b.size for b in bodies(cfg, base_dir))
        R = _round(ratio * Lmax, 2)
        corr = farfield_corrected(cfg)
        err = domain_error(fam, ratio, corr)
        dwhy = (f"{_g(ratio)} longueurs de corps : effet du bord sur C_d ≈ {100 * err:.1f} % "
                + (("(NACA 0012, α = 4°, champ lointain corrigé : 1 % au plus de 15 à 300 cordes)" if corr else
                    "(NACA 0012, α = 4°, champ lointain non corrigé : +7.2 / +3.8 / +1.1 % à 15 / 30 / 100 cordes)")
                   if fam == "profil" else
                   ("(cylindre Re = 20, champ lointain corrigé : +1.3 / +0.45 / +0.2 % à 20 / 40 / 80 diamètres)" if corr else
                    "(cylindre Re = 20, champ lointain non corrigé : +3.7 / +1.6 / +0.7 % à 20 / 40 / 80 diamètres)"))
                + ". Ordre de grandeur pour un autre cas.")
        dsrc = "README § 8 point 6b" if fam == "profil" else "README § 6 (GCI), § 8 point 7"
        base = 128 if fam == "profil" else 96
        nwhy = (f"{base} mailles au niveau normal, comme " + (
            "l'exemple NACA 0012 (en O, 64 / 128 / 256 mailles : C_l 0.4298 / 0.4293 / 0.4305, C_d 0.01145 partout)"
            if fam == "profil" else "l'exemple cylindre (Re = 20, C_d : +0.8 / +0.2 / +0.04 % de "
            "la valeur extrapolée avec 48 / 96 / 192 mailles)") + ".")
        nsrc = "README § 8 point 6" if fam == "profil" else "README § 6 (GCI)"
        if kind in ("ogrid", "cgrid"):
            nr = 2 * math.ceil(_count(hn, R, q) / 2)
            nr = int(nr * s) if not wf else 2 * math.ceil(_count(h, R, qs) / 2)
            add(("mesh", "first_height"), "Épaisseur de la 1re maille", h, why, src)
            add(("mesh", "n_radial"), "Mailles dans la direction normale", nr,
                f"raison géométrique {qs:.2f} de la paroi au champ lointain "
                f"({'1.22 dans les mesures NACA' if turb else '1.1 en laminaire'}).",
                "README § 8 point 6b" if turb else "README § 6 (GCI)")
            add(("mesh", "n_around"), "Mailles autour du corps", int(base * s), nwhy, nsrc)
            add(("mesh", "farfield_radius"), "Rayon du champ lointain", R, dwhy, dsrc)
            na = int(base * s)
            if kind == "cgrid":
                add(("mesh", "n_wake"), "Mailles le long du sillage", int(32 * s),
                    "32 au niveau normal (étude O / C du dépôt).", "README § 8 point 6")
                na += 2 * int(32 * s)
            P.cells = na * nr
        else:
            if kind == "unstructured" and turb:
                add(("mesh", "type"), "Type de maillage", "hybrid",
                    "des triangles seuls ne contrôlent pas la 1re maille.", "docs/depannage.md § 4")
                kind = "hybrid"
            hs = _round(max(f.length for f in fl.values()) * math.pi / 128 / s / (
                1.0 if fam == "non profilé" else 1.5), 2)
            th = 1.2 * ref.delta
            if kind == "hybrid":
                nl = max(4, _count(h, th, qs))
                add(("mesh", "layers", "first_height"), "Épaisseur de la 1re couche", h, why,
                    src)
                add(("mesh", "layers", "ratio"), "Raison des couches", _round(qs, 3),
                    "progression géométrique usuelle des couches de paroi (exemples : 1.2 à "
                    "1.25).", "exemples mesh_cylindre_hybride, mesh_naca_multi")
                add(("mesh", "layers", "n"), "Nombre de couches", nl,
                    f"couvre 1.2 fois la couche limite estimée ({_g(ref.delta)}).",
                    "docs/glossaire.md (couches de paroi)")
            add(("mesh", "h_surface"), "Taille sur les corps", hs,
                f"≈ {math.ceil(sum(b.perimeter for b in bodies(cfg, base_dir)) / hs)} mailles "
                "sur l'ensemble des corps." + (
                    " Mesuré (NACA 2412, 3°, Re = 2e6, SA) : grossier et normal à 1.4 et 0.1 % du C_d du maillage en O, "
                    "C_l à 0.3 et 0.6 %." if kind == "hybrid" and fam == "profil" else ""), nsrc)
            add(("mesh", "growth"), "Croissance des triangles", _round(0.15 / s ** 0.5, 2),
                "0.12 à 0.15 dans les exemples hybrides.",
                "exemples mesh_cylindre_hybride, mesh_naca_multi")
            add(("mesh", "h_max"), "Taille maximale (loin)", _round(R / 8.0 / s, 2),
                "un huitième de la distance au bord.", "choix, non mesuré")
            bs = bodies(cfg, base_dir)
            xc = _round(sum(b.center[0] for b in bs) / len(bs), 3)
            yc = _round(sum(b.center[1] for b in bs) / len(bs), 3)
            dw = dwhy
            for k, v, lab in (("x0", xc - R, "Domaine : x min"), ("x1", xc + R, "x max"),
                              ("y0", yc - R, "y min"), ("y1", yc + R, "y max")):
                add(("domain", k), lab, _round(v, 3), dw if k == "x0" else "idem.", dsrc)
            nl = next((i.value for i in P.items if i.path[-1] == "n"), 0)
            g = next(i.value for i in P.items if i.path[-1] == "growth")
            per = sum(b.perimeter for b in bs)
            # quadrilatères : exact à 1 % ; triangles : intégrale de 1 / taille² × 2.5 (rapport
            # mesuré sur 6 maillages : 1.9 à 3.2)
            P.cells = int(per / hs * nl + 2.5 * 2 * math.pi / (0.433 * g * g)
                          * max(math.log(1 + g * R / hs) - 1.0, 1.0))
            if P.cells > 15000:
                P.notes.append("Au-delà de ~15 000 cellules le mailleur de triangles est lent "
                               "(README § 8 point 6).")
    else:
        H = float(m["y1"]) - float(m["y0"])
        walls = rectangle_walls(cfg)
        from .mesh2d.blocks import grading_for_first_cell
        half = 0.5 * H if len(walls) == 2 else H
        if turb:
            n = 2 * math.ceil(_count(hn, half, q) / 2)
            n = max(4, int(n * s) if not wf else math.ceil(_count(h, half, qs)))
        else:
            n = int(32 * s) if len(walls) == 2 else int(64 * s)
            h = half / n
            why, src = ("mailles régulières : 64 sur la hauteur au niveau normal (cavité "
                        "Re = 100 : u min à 1.0 / 0.3 / 0.1 % de la valeur extrapolée avec 32 / "
                        "64 / 128).", "README § 6 (GCI)")
        g1 = grading_for_first_cell(n, h / half) if turb else 1.0
        first, last = "bottom" in walls, "top" in walls
        gy = ([[0.5, 0.5, _round(g1, 4)], [0.5, 0.5, _round(1 / g1, 4)]] if first and last
              and g1 > 1 else _round(g1 if first else 1 / g1, 4))
        ny = 2 * n if len(walls) == 2 else n
        gx = (m.get("grading") or [1.0, 1.0])[0]
        add(("mesh", "ny"), "Mailles selon y", ny,
            f"raison géométrique {qs:.2f} depuis la paroi." if turb else why,
            "README § 6 (tuyau et canal turbulents)" if turb else src)
        add(("mesh", "grading"), "Progression x, y", [gx, gy],
            (f"1re maille {_g(h)} : " + why) if turb else "mailles régulières.", src)
        nx = int(m.get("nx", 1))
        nm, bnd = _sec(m, "names"), _sec(cfg, "boundary")
        if not turb and all(_sec(bnd, str(nm.get(s, s))).get("type") == "wall"
                            for s in ("left", "right")):              # cavité
            nx = max(4, round(ny * (float(m["x1"]) - float(m["x0"])) / H))
            add(("mesh", "nx"), "Mailles selon x", nx, "mailles carrées (cavité).", src)
        else:
            P.notes.append("nx (sens de l'écoulement) n'est pas proposé : inchangé, à "
                           "raffiner dans le même rapport pour un GCI.")
        P.cells = nx * ny
    if turb:
        P.yplus_mean = 0.5 * h * ref.u_tau / nu
        P.yplus_max = P.yplus_mean * peak
        if h * qs > ref.delta:
            P.notes.append("La 1re maille dépasse l'épaisseur de couche limite estimée.")
    if model == "sst_gamma":
        P.notes.append("Transition (SST + γ) : ce maillage ne règle que la direction normale ; "
                       "la direction de l'écoulement demande bien plus de mailles "
                       "(docs/transition.md).")
    if wf:
        P.notes.append("Lois de paroi : les trois niveaux ne sont pas exactement emboîtés "
                       "(1re maille fixe) ; le GCI est alors indicatif.")
    if m.get("extrude"):
        P.notes.append("Extrusion 3D : seul le maillage 2D de base est réglé.")
    P.ok = True
    # une proposition que la vérification du cas refuse (couches en collision…) est réduite,
    # sinon signalée
    new = apply_proposal(cfg, P)
    errs = _mesh_errors(new)
    nl = next((i for i in P.items if i.path == ("mesh", "layers", "n")), None)
    n0 = nl.value if nl else 0
    while errs and nl and nl.value > 3 and any("couches" in e for e in errs):
        nl.value -= 1
        errs = _mesh_errors(apply_proposal(cfg, P))
    if nl and nl.value < n0:
        nl.why = (f"{n0} pour couvrir la couche limite, réduit à {nl.value} : corps ou bord du "
                  "domaine trop proches.")
    P.notes += [f"Refusé par la vérification du cas : {e}" for e in errs]
    P.ok = not errs
    if errs:
        P.why_not = "La vérification du cas refuse ces réglages (voir les remarques)."
    return P


def _propose_hole(cfg, P: Proposal, yplus, mesh=None) -> Proposal:
    """Trou et chambre (3D). Le niveau grossier redonne à 2 % près les réglages de l'exemple trou_radial_tournant_3d ; rapports entre
    mailles voisines : docs/repere_tournant.md § 3.17 (C72)."""
    from .mesh3d.hole import hole_cells
    m, model = _sec(cfg, "mesh"), turbulence_model(cfg)
    d, turb = float(m.get("diameter", 1.0)), model != "laminar"
    if turb and _sec(cfg, "solver").get("wall_treatment") == "wall_function":
        P.why_not = "Trou avec lois de paroi : jamais mesuré ici. Préférer les parois résolues (défaut)."
        return P
    nu, fl = viscosity(cfg, mesh), wall_flow(cfg, mesh=mesh)
    if not nu or not fl:
        P.why_not = "Il faut la viscosité ν et la vitesse ou le débit à l'entrée de la chambre."
        return P
    w, f = fl["hole"], HOLE_LEVELS[P.level]
    P.regime = "parois résolues" if turb else "laminaire"
    P.context = [("Vitesse débitante dans le trou", _g(float(f"{w.u_tau / math.sqrt((pipe_lambda(w.reynolds) if turb else 64 / w.reynolds) / 8):.4g}"))),
                 ("Viscosité ν", _g(nu)), ("Diamètre d", _g(d)), ("Re = U d / ν", _g(float(f"{w.reynolds:.4g}")))]
    if turb:
        from .fv2d.report import YPLUS
        target = yplus or YPLUS[model][0]
        hn = min(2.0 * target * nu / (w.u_tau * PEAK["trou"]), d / 50.0)
        why = (f"y⁺ max visé {_g(target)} au niveau normal, seuil de ce modèle : 2 × y⁺ × ν / u_τ, u_τ d'après : {w.source}, divisé par "
               f"{PEAK['trou']:g} (frottement à l'entrée, mesuré sur l'exemple).")
        src = "docs/depannage.md § 4 (y⁺) ; exemple trou_radial_tournant_3d"
        P.context.append(("Vitesse de frottement u_τ estimée", _g(float(f"{w.u_tau:.4g}"))))
    else:
        hn, why, src = d / 75.0, "un cinquantième du diamètre au niveau grossier (défaut du mailleur).", "microrans/mesh3d/hole.py"
    h1 = 1.5 * hn                                    # niveau grossier ; les autres : tout divisé par f
    dz1 = 0.8 * h1
    L, Dc, H = float(m.get("length", 10.0)), float(m.get("chamber_diameter") or 4.0 * d), float(m.get("chamber_length") or 2.0 * d)

    def add(key, label, value, reason, source="docs/repere_tournant.md § 3.17"):
        P.items.append(Item(("mesh", key), label, value, _get(cfg, ("mesh", key)), reason, source))

    def n(h, total, q):
        return 2 * round(f * _count(h, total, q) / 2)
    add("first_height", "1re maille à la paroi du trou", _round(h1 / f, 3), why, src)
    add("first_dz", "1re maille sur la face percée", _round(dz1 / f, 3), "0.8 fois la précédente, comme l'exemple.")
    add("n_side", "Mailles par côté du carré central", 2 * round(3 * f), f"{8 * round(3 * f)} mailles sur le tour du trou.")
    add("n_radial", "Couches autour du carré", n(h1, 0.2 * d, 1.28), "chaque maille 1.28 fois plus grande que la précédente (niveau "
        "grossier) ; au-delà de 1.4, chaleur et perte de charge trop faibles.")
    add("nz", "Mailles le long du trou", n(dz1, L, 1.19), "rapport 1.19 depuis la face percée.")
    add("n_chamber", "Couronnes de la chambre", n(h1, 0.5 * (Dc - d), 1.33), "rapport 1.33 ; à 1.7, perte de charge 1.6 % trop forte (sans rotation).")
    add("nz_chamber", "Mailles selon z dans la chambre", n(dz1, H, 1.28), "rapport 1.28 ; à 1.7, perte de charge 2.3 % trop forte (sans rotation).")
    P.cells = hole_cells({**m, **{i.path[1]: i.value for i in P.items}})
    if turb:
        y = 0.5 * h1 / f * w.u_tau / nu
        P.yplus_mean, P.yplus_max = y * MEAN["trou"], y * PEAK["trou"]
    P.notes.append("Durée mesurée sur la machine de test, un cœur : 18 000 mailles ≈ 4 min, 57 000 ≈ 20 min, 146 000 ≈ 1 h 30 "
                   "(docs/repere_tournant.md § 5). Commencer par « Grossier ».")
    if turb:
        P.notes.append("Trou rond à arête vive en turbulent : aucune mesure trouvée pour valider ce cas (docs/repere_tournant.md § 4).")
    errs = _mesh_errors(apply_proposal(cfg, P))
    P.notes += [f"Refusé par la vérification du cas : {e}" for e in errs]
    P.ok, P.why_not = not errs, "La vérification du cas refuse ces réglages (voir les remarques)." if errs else ""
    return P


def _mesh_errors(cfg) -> list[str]:
    from .fv2d.validate import check_case
    try:
        check_case(copy.deepcopy(cfg), mesh_only=True)
    except ValueError as exc:
        return [e for e in str(exc).split("\n") if not e.startswith("Remarque")]
    return []


def apply_proposal(cfg, proposal: Proposal) -> dict:
    """Nouveau cas avec les valeurs proposées (le cas d'origine n'est pas modifié)."""
    return apply_values(cfg, {i.path: i.value for i in proposal.items})


def apply_values(cfg, values: dict) -> dict:
    new = copy.deepcopy(cfg)
    for path, v in values.items():
        d = new
        for p in path[:-1]:
            d = d.setdefault(p, {})
        if v is None:
            d.pop(path[-1], None)
        else:
            d[path[-1]] = copy.deepcopy(v)
    return new


def rescale_first_height(h: float, measured: float, target: float = 1.0) -> float:
    """1re maille corrigée par un y⁺ mesuré : y⁺ = (h/2) u_τ / ν, proportionnel à h tant que
    u_τ ne dépend pas du maillage."""
    return _round(h * target / measured, 2)


# --------------------------------------------------------------------------- diagnostic
@dataclass
class Finding:
    """Un constat : valeur mesurée, raison, action, source ; fix = {chemin : valeur} si
    l'action est une modification du cas ; go = nœud de l'arbre à ouvrir sinon."""
    rule: str
    state: str
    title: str
    measured: str
    why: str = ""
    action: str = ""
    source: str = ""
    fix: dict | None = None
    fix_label: str = ""
    go: str | None = None


def residuals(history) -> np.ndarray:
    """Résidu qui décide de l'arrêt (max sur les équations, hors continuité et sondes)."""
    from .postprocess import is_probe_key
    keys = [k for k in history[0] if k not in ("iteration", "continuity")
            and not is_probe_key(k)]
    return np.array([max(float(h.get(k, 0.0)) for k in keys) for h in history])


@dataclass
class Trend:
    state: str                                       # « baisse », « lente » ou « plateau »
    last: float
    decades_per_100: float
    remaining: float                                 # itérations jusqu'à tol (inf : jamais)


def residual_trend(history, tol: float, slow: float = 5.0) -> Trend | None:
    """Tendance des résidus sur le dernier tiers du calcul (droite des moindres carrés sur
    log₁₀ r). remaining : itérations encore nécessaires pour atteindre tol au rythme actuel ;
    « lente » si elles dépassent `slow` fois celles déjà faites ; « plateau » si la baisse
    n'est pas plus grande que la dispersion autour de la droite."""
    if not history or len(history) < 30:
        return None
    r = np.log10(np.maximum(residuals(history), 1e-300))
    n = max(30, len(r) // 3)
    x, y = np.arange(n, dtype=float), r[-n:]
    a, b = np.polyfit(x, y, 1)
    noise = float(np.std(y - (a * x + b)))
    drop = -a * n
    left = (b + a * (n - 1) - math.log10(tol)) / -a if a < 0 and tol > 0 else math.inf
    if drop <= max(2.0 * noise, 0.01):
        return Trend("plateau", float(10 ** r[-1]), float(100 * a), math.inf)
    left = max(left, 0.0)
    return Trend("lente" if left > slow * len(r) else "baisse", float(10 ** r[-1]),
                 float(100 * a), float(left))


def unsteady_suspect(cfg, base_dir=".", mesh=None):
    """Corps non profilé calculé en stationnaire au-delà de Re ≈ 47 (seuil du cylindre) :
    (corps, Re fondé sur l'épaisseur), sinon None. docs/depannage.md § 4."""
    if str(_sec(cfg, "solver").get("mode", "steady")).lower() != "steady":
        return None
    if str(_sec(cfg, "mesh").get("type", "")).lower() not in ("ogrid", "cgrid", "hybrid",
                                                              "unstructured"):
        return None
    if _sec(cfg, "physics").get("axisymmetric"):
        return None                                  # sphère : autre seuil (~ 270-300)
    U, nu = reference_velocity(cfg, mesh), viscosity(cfg, mesh)
    if not U or not nu:
        return None
    for b in bodies(cfg, base_dir):
        Re = U * b.thickness / nu
        if b.kind == "non profilé" and Re > 47:
            return b, Re
    return None


def domain_ratio(cfg, base_dir="."):
    """(corps, distance au bord / longueur, « rayon » ou « bord le plus proche ») ou None."""
    m = _sec(cfg, "mesh")
    kind = str(m.get("type", "")).lower()
    bs = bodies(cfg, base_dir)
    if not bs or _sec(cfg, "physics").get("axisymmetric"):
        return None                                  # corps de révolution : pas de mesure
    b = max(bs, key=lambda x: x.size)
    if kind in ("ogrid", "cgrid"):
        return b, float(m.get("farfield_radius", 20.0)) / b.size, "rayon"
    if kind in ("unstructured", "hybrid"):
        from .mesh2d.builder import _outer
        try:
            x0, y0, x1, y1 = _outer(cfg).bbox()
        except Exception:                            # noqa: BLE001
            return None
        d = min(b.center[0] - x0, x1 - b.center[0], b.center[1] - y0, y1 - b.center[1])
        return b, d / b.size, "bord le plus proche"
    return None


# réglages de finesse : deux calculs qui ne diffèrent que par eux forment une étude de maillage
_SIZE_KEYS = {"n_around", "n_radial", "n_wake", "first_height", "h_max", "h_surface", "growth",
              "nx", "ny", "nz", "grading", "layers", "blocks", "refinements",
              "n_side", "n_chamber", "nz_chamber", "first_dz"}


def study_signature(cfg) -> str:
    c = copy.deepcopy({k: v for k, v in cfg.items() if k not in ("output", "sweep", "initial")})
    for k in _SIZE_KEYS:
        _sec(c, "mesh").pop(k, None)
    for k in ("max_iter", "log_every", "tol", "monitor_tol", "numba", "threads", "backend"):
        _sec(c, "solver").pop(k, None)
    return json.dumps(c, sort_keys=True, default=str)


def study_record(cfg, summary) -> dict:
    """Une ligne de l'étude de maillage : nombre de cellules et efforts d'un calcul."""
    vals = {}
    for n, w in summary.items():
        if isinstance(w, dict) and "Cd" in w:
            vals.update({f"Cd {n}": w["Cd"], f"Cl {n}": w.get("Cl", 0.0)})
    ref = max((abs(v) for v in vals.values()), default=0.0)
    vals = {k: v for k, v in vals.items() if abs(v) > 1e-3 * ref}       # composantes nulles
    if _num(summary.get("head_loss")) is not None:                      # conduite : ce que l'on cherche, avant les efforts
        vals = {"perte de charge": summary["head_loss"], **{f"chaleur {n}": w["heat_flux"] for n, w in summary.items()
                if isinstance(w, dict) and _num(w.get("heat_flux"))}, **vals}
    return {"signature": study_signature(cfg), "cells": summary.get("n_cells"), "dim": summary.get("dimension", 2),
            "converged": summary.get("converged"), "values": vals}


def mesh_study(records, cfg) -> dict:
    """{"runs": [...], "gci": {grandeur: résultat de gci.gci}} à partir des calculs de même
    physique et même domaine (records : study_record), maillages distincts triés du fin au
    grossier. GCI seulement si 3 maillages convergés, rapport > 1.3 (Celik et al. 2008)."""
    from .gci import gci
    sig = study_signature(cfg)
    by = {r["cells"]: r for r in records if r["signature"] == sig and r["converged"]}
    runs = [by[n] for n in sorted(by, reverse=True)]
    out = {"runs": runs, "gci": {}, "why": ""}
    if len(runs) < 3:
        return out
    a, b, c = runs[:3]
    dim = a.get("dim", 2)
    r = [(a["cells"] / b["cells"]) ** (1 / dim), (b["cells"] / c["cells"]) ** (1 / dim)]
    if min(r) <= 1.3:
        out["why"] = f"rapports de raffinement {r[0]:.2f} et {r[1]:.2f} : il faut plus de 1.3"
        return out
    for k in a["values"]:
        if k in b["values"] and k in c["values"]:
            try:
                out["gci"][k] = gci([x["values"][k] for x in (a, b, c)],
                                    [x["cells"] for x in (a, b, c)], dim)
            except ValueError as exc:
                out["why"] = str(exc)
    return out


def _wall_table(summary) -> dict:
    return {k: v for k, v in summary.items() if isinstance(v, dict) and "yplus_max" in v}


def diagnose(cfg, summary, history=None, base_dir=".", mesh_warnings=(), records=()
             ) -> list[Finding]:
    """Constats sur un calcul terminé, du plus grave au moins grave. cfg : cas CALCULÉ (pas le
    cas en cours d'édition) ; summary : summary.json ; history : résidus par itération ;
    records : study_record des calculs de la session (étude de maillage)."""
    out: list[Finding] = []
    sc, ph = _sec(cfg, "solver"), _sec(cfg, "physics")
    if ph.get("compressible"):
        return [Finding("portee", NONE, "Cas compressible",
                        "aucune règle ne couvre le compressible",
                        action="lire le résumé et docs/compressible.md",
                        source="docs/compressible.md")]
    steady = summary.get("mode") == "steady"
    # 1. convergence
    if steady:
        out.append(_convergence(sc, summary, history))
    # 2. y⁺ mesuré
    if turbulence_model(cfg) != "laminar":
        for name, w in _wall_table(summary).items():
            out.append(_yplus(cfg, name, w, summary.get("warnings") or []))
    if cfg.get("rotation") and "energy" in cfg and turbulence_model(cfg) != "laminar":
        done = _get(cfg, ("physics", "model_options", "rotation_correction")) is False
        out.append(Finding(
            "rotation", WARN, "Chaleur turbulente en rotation : à encadrer", "repère tournant, modèle " + turbulence_model(cfg),
            "Contre les mesures de la NASA (conduit carré), la paroi vers laquelle Coriolis pousse le fluide est trop refroidie de 4 à "
            "15 % ; la paroi opposée, la plus chaude, l'est de 17 à 62 % trop peu. La mesure y est presque toujours entre le calcul "
            "avec et le calcul sans correction de rotation.",
            "comparer au calcul avec correction (défaut)" if done else "refaire le calcul sans correction de rotation, garder l'intervalle",
            "docs/repere_tournant.md § 3.18", fix={} if done else {("physics", "model_options", "rotation_correction"): False},
            fix_label="" if done else "Préparer le calcul sans correction", go="modele"))
    # 3. écoulement probablement instationnaire
    sus = unsteady_suspect(cfg, base_dir) if steady else None
    if sus:
        b, Re = sus
        U, D = summary.get("reference_velocity") or 1.0, b.thickness
        out.append(Finding(
            "instationnaire", ERROR, "Écoulement probablement instationnaire",
            f"calcul stationnaire, « {b.name} » non profilé, Re = {Re:.3g} (épaisseur) > 47",
            "Derrière un corps non profilé, des tourbillons se détachent au-delà de Re ≈ 47 "
            "(cylindre). Le calcul stationnaire peut converger sur la solution symétrique : "
            "mesuré à Re = 100, C_d 1.104 au lieu de 1.33 à 1.35 (17 % trop bas), sans aucun "
            "signal.",
            "passer en instationnaire (Δt = 0.05 D/U, durée 200 D/U, comme l'exemple "
            "cylindre_re100_urans)", "docs/depannage.md § 4",
            fix={("solver", "mode"): "transient", ("solver", "dt"): _round(0.05 * D / U, 3),
                 ("solver", "t_end"): _round(200.0 * D / U, 3),
                 ("initial", "perturbation"): 0.3},
            fix_label="Passer en instationnaire", go="etude.type"))
    # 4. domaine
    dom = domain_ratio(cfg, base_dir)
    if dom:
        out.append(_domain(cfg, *dom))
    # 5. schéma d'ordre 1
    if str(sc.get("convection_U", "kappa")) == "upwind":
        out.append(Finding(
            "upwind", WARN, "Convection d'ordre 1 (upwind)", "convection_U = upwind",
            "Sert à passer le démarrage, pas à donner le résultat final : C_l +5 % et C_d +7 % sur un profil "
            "à volet (Re = 100), C_d +78 % sur un NACA 2412 en hybride (Re = 2e6).",
            "revenir au schéma par défaut et continuer le calcul", "docs/depannage.md § 2",
            fix={("solver", "convection_U"): None}, fix_label="Schéma par défaut",
            go="etude"))
    # 6. grande incidence
    inc = _incidence(cfg)
    if steady and inc is not None and abs(inc) > 14:
        out.append(Finding(
            "decrochage", WARN, "Incidence au-delà du domaine vérifié", f"α = {_g(inc)}°",
            "Le décrochage n'est ni validé ni fiable en RANS stationnaire ; polaire vérifiée "
            "jusqu'à 14° seulement.", "ne pas utiliser C_l max sans données d'essai",
            "README § 8 point 10"))
    # 7. qualité du maillage
    tri = str(_sec(cfg, "mesh").get("type")).lower() in ("hybrid", "unstructured")
    for w in mesh_warnings:
        out.append(Finding("qualite", WARN, "Qualité du maillage", w,
                           "Seuils usuels d'OpenFOAM : précision et convergence dégradées.",
                           "affiner là où la géométrie est fine (h_surface), réduire growth"
                           if tri else "surveiller la convergence ; pas de remède mesuré ici "
                           "(l'exemple NACA 0012 en O est à 76° et converge)",
                           "docs/depannage.md § 2", go="maillage"))
    # 8. avertissements du solveur (y⁺ : déjà traité ci-dessus)
    for w in summary.get("warnings") or []:
        if not w.startswith("y⁺ max"):
            out.append(Finding("solveur", WARN, "Avertissement du solveur", w,
                               source="summary.json"))
    # 9. étude de maillage
    if steady:
        out.append(_study(cfg, summary, records))
    else:
        out.append(Finding(
            "transitoire", NONE, "Calcul instationnaire", f"t = {_g(summary.get('time'))}, "
            f"{_g(summary.get('steps', 0))} pas",
            "Pas de règle ici pour le pas de temps ni pour la durée du régime "
            "établi.", "refaire avec Δt / 2 et comparer", "README § 5.1"))
    return sorted(out, key=lambda f: -_RANK[f.state])


def _incidence(cfg):
    vals = [_num(b.get("incidence")) for b in cfg.get("bodies") or []
            if isinstance(b, dict) and b.get("type") == "naca"]
    a = _num(_sec(cfg, "physics").get("angle_of_attack")) or 0.0
    return max(((v or 0.0) + a for v in vals), key=abs, default=None)


def _convergence(sc, summary, history) -> Finding:
    tol = float(sc.get("tol", 1e-5))
    it = summary.get("iterations")
    tr = residual_trend(history, tol) if history else None
    last = float(residuals(history)[-1]) if history else None
    if summary.get("converged"):
        mt = _num(sc.get("monitor_tol"))
        if last is not None and last >= tol and mt:
            return Finding(
                "convergence", OK if mt <= 3e-4 else WARN, "Convergé (efforts stabilisés)",
                f"{_g(it)} itérations, résidu {last:.1e} (tol = {tol:.0e} non atteinte), efforts "
                f"stables à {mt:.0e}",
                f"Arrêt sur monitor_tol : l'erreur restante mesurée va jusqu'à 2.8 fois ce seuil, "
                f"soit ≤ {2.8 * mt:.1e} (relatif).",
                "" if mt <= 3e-4 else "monitor_tol = 3e-4 au plus pour 0.1 % sur les efforts",
                "docs/depannage.md § 3")
        return Finding("convergence", OK, "Convergé",
                       f"{_g(it)} itérations"
                       + (f", résidu {last:.1e} < tol = {tol:.0e}" if last is not None else ""),
                       "Résidus sous tol et efforts stables à 1e-4 près sur 100 itérations "
                       "(forces_check).", "", "docs/depannage.md § 3")
    head = f"{_g(it)} itérations, " + (f"résidu {last:.1e} pour tol = {tol:.0e}"
                                       if last is not None else "max_iter atteint")
    if last is not None and last < tol:
        return Finding("convergence", WARN, "Non convergé : efforts encore en variation", head,
                       "Résidus sous tol, mais les efforts bougeaient encore de plus de 1e-4 "
                       "sur 100 itérations.", "augmenter max_iter et continuer le calcul",
                       "docs/depannage.md § 3", go="calcul")
    if tr is None:
        return Finding("convergence", ERROR, "Non convergé", head, "",
                       "augmenter max_iter et continuer le calcul", "docs/depannage.md § 3",
                       go="calcul")
    if tr.state == "plateau":
        return Finding(
            "convergence", ERROR, "Non convergé : les résidus ne baissent plus", head
            + f" ; pente {tr.decades_per_100:+.2f} décade / 100 itérations sur le dernier tiers",
            "Plateau ou oscillation : l'écoulement réel est peut-être instationnaire, ou le maillage bloque la "
            "convergence (les relaxations automatiques ont déjà été baissées par le solveur).",
            "essayer mode = transient ; sinon vérifier la qualité du maillage",
            "docs/depannage.md § 3", go="etude.type")
    n = 100 * math.ceil(tr.remaining / 100)
    txt = f" ; −{abs(tr.decades_per_100):.2f} décade / 100 itérations"
    if tr.state == "baisse":
        return Finding("convergence", ERROR, "Non convergé : les résidus baissent encore",
                       head + txt, "Arrêté trop tôt (max_iter) : les efforts ne sont pas "
                       "ceux de la solution convergée.",
                       f"continuer le calcul : ≈ {_g(n)} itérations de plus au rythme actuel "
                       "(extrapolation)", "docs/depannage.md § 3",
                       fix={("solver", "max_iter"): max(n, 100)},
                       fix_label=f"max_iter = {_g(max(n, 100))}, puis Continuer", go="calcul")
    if str(sc.get("algorithm", "auto")).lower() not in ("simple", "simplec") or summary.get("dimension") == 3:
        return Finding("convergence", ERROR, "Non convergé : baisse très lente", head + txt,
                       f"Au rythme actuel il faudrait ≈ {_g(n)} itérations de plus.",
                       "vérifier la qualité du maillage et les conditions limites avant de continuer", "docs/depannage.md § 3", go="etude")
    return Finding("convergence", ERROR, "Non convergé : baisse très lente", head + txt,
                   f"Au rythme actuel il faudrait ≈ {_g(n)} itérations de plus.",
                   "essayer l'algorithme couplé (2 à 27 fois moins de temps sur les exemples, "
                   "sauf transition et convection naturelle)", "docs/depannage.md § 3",
                   fix={("solver", "algorithm"): "coupled"}, fix_label="Algorithme couplé",
                   go="etude")


def _yplus(cfg, name, w, warnings=()) -> Finding:
    treat = _sec(cfg, "solver").get("wall_treatment", "resolved")
    ymax, mean = float(w["yplus_max"]), float(w["yplus_mean"])
    model = turbulence_model(cfg)
    if treat == "wall_function":
        state, why = yplus_verdict(mean, ymax, treat, model)
    else:                                            # le solveur a pesé l'erreur sur toute la paroi : un seul jugement
        why = next((x for x in warnings if x.startswith("y⁺ max") and f"« {name} »" in x), "")
        state = WARN if "seulement" in why else ERROR if why else OK
        why = why.split(". Correction")[0] or "frottement d'ensemble juste à 3 % près d'après les mesures en tuyau"
    f = Finding("yplus", state, f"y⁺ sur « {name} »" + ("" if state == OK else " hors plage"),
                f"y⁺ max {ymax:.3g}, moyen {mean:.3g} ; traitement "
                + ("résolu" if treat != "wall_function" else "par lois de paroi"),
                why[:1].upper() + why[1:] + ".", "", "docs/depannage.md § 4", go="maillage")
    if state == OK:
        return f
    m = _sec(cfg, "mesh")
    path = {"ogrid": ("mesh", "first_height"), "cgrid": ("mesh", "first_height"),
            "hole": ("mesh", "first_dz" if name == "plate" else "first_height"),
            "hybrid": ("mesh", "layers", "first_height")}.get(str(m.get("type")).lower())
    h = _num(_get(cfg, path)) if path else None
    if h:
        wf = treat == "wall_function"
        new = rescale_first_height(h, mean if wf else ymax, 50.0 if wf else TARGET[model])
        f.action = (f"1re maille {_g(h)} → {_g(new)} (y⁺ est proportionnel à son épaisseur), "
                    "puis revoir le nombre de couches (Maillage › Proposition)")
        f.fix, f.fix_label = {path: new}, f"1re maille = {_g(new)}"
    else:
        f.action = ("affiner la 1re maille (grading des blocs)" if treat != "wall_function"
                    else "épaissir ou affiner la 1re maille pour rester entre 30 et 300")
        if state == ERROR and turbulence_model(cfg) in ("sa", "kw", "sst") and mean >= 30:
            f.action += ", ou passer en lois de paroi (y⁺ moyen dans leur plage)"
            f.fix = {("solver", "wall_treatment"): "wall_function"}
            f.fix_label = "Passer en lois de paroi"
    return f


def _domain(cfg, b: Body, ratio, what) -> Finding:
    corr = farfield_corrected(cfg)
    err = domain_error(b.kind, ratio, corr)
    good = err <= 0.015                              # seuil : choix, pas une mesure
    ref = (("NACA 0012, α = 4°, Re = 1e6 : " + ("1 % au plus sur C_d de 15 à 300 cordes" if corr else
                                                "C_d +3.8 % et C_l −1.5 % à 30 cordes")) if b.kind == "profil" else
           "cylindre Re = 20 : C_d " + ("+1.3 / +0.45 / +0.2" if corr else "+3.7 / +1.6 / +0.7") + " % à 20 / 40 / 80 diamètres"
           ) + (", champ lointain corrigé" if corr else ", champ lointain non corrigé")
    f = Finding("domaine", OK if good else WARN,
                "Taille du domaine" + ("" if good else " insuffisante"),
                f"{what} à {ratio:.3g} longueurs de « {b.name} » : écart attendu sur C_d "
                f"≈ {100 * err:.1f} %",
                f"Ordre de grandeur transposé de la mesure {ref}.",
                "", "README § 8 point 6b" if b.kind == "profil" else "README § 6 (GCI)",
                go="maillage.proposition")
    if not good:
        want = _domain_ratio(b.kind, "recommandé", corr)
        f.action = (f"éloigner le bord à {want:g} longueurs ; quelques couches radiales de plus "
                    "suffisent (Maillage › Proposition)")
    return f


def _study(cfg, summary, records) -> Finding:
    st = mesh_study(records, cfg)
    runs = st["runs"]
    if st["gci"]:
        formal = 1 if _sec(cfg, "solver").get("convection_U") == "upwind" else 2

        def bounded(g):         # ordre apparent au-dessus du schéma : GCI brut optimiste
            return max(g["gci_fine"], 1.25 * g["e_a"] / (g["r21"] ** formal - 1.0)
                       if g["p"] > formal + 0.5 else 0.0)
        k, g = max(st["gci"].items(), key=lambda kv: bounded(kv[1]))
        u, high = 100 * bounded(g), g["p"] > formal + 0.5
        cells = " / ".join(_g(r["cells"]) for r in runs[:3])
        vals = " / ".join(f"{r['values'][k]:.5g}" for r in runs[:3])
        state = OK if u <= 2.0 and not g["oscillating"] and not high else WARN
        why = ("Incertitude due au maillage seulement (pas au domaine, ni au modèle), sur la "
               "grandeur la moins convergée.")
        if high:
            why = (f"Ordre apparent au-dessus de l'ordre {formal} du schéma : le maillage "
                   f"grossier est trop loin de la convergence. GCI calculé avec l'ordre "
                   f"{formal} (le GCI brut, {100 * g['gci_fine']:.2g} %, est optimiste).")
        elif g["oscillating"]:
            why = "Convergence oscillante : ordre apparent à prendre avec prudence."
        return Finding(
            "gci", state, "Indépendance au maillage chiffrée",
            f"{k} = {vals} ({cells} cellules) ; GCI {u:.2g} %, ordre apparent "
            f"{g['p']:.2f}, extrapolé {g['phi_ext']:.5g}", why,
            "" if state == OK else "ajouter un maillage deux fois plus fin et relire le GCI des "
            "trois plus fins", "README § 6 (GCI)")
    n = len(runs)
    m = (f"{n} maillage{'s' if n > 1 else ''} convergé{'s' if n > 1 else ''} avec cette physique "
         "et ce domaine")
    if n >= 2:
        k = next(iter(runs[0]["values"]), None)
        if k and k in runs[1]["values"]:
            a, b = runs[0]["values"][k], runs[1]["values"][k]
            m += f" ; {k} : {b:.5g} → {a:.5g} ({100 * (a - b) / a:+.2g} %)"
    return Finding("gci", WARN, "Indépendance au maillage non vérifiée", m,
                   st["why"] or "Un résultat « convergé » (résidus) peut encore dépendre du "
                   "maillage ; il faut 3 maillages pour chiffrer l'incertitude (GCI).",
                   "calculer les niveaux grossier, normal et fin (même domaine)",
                   "docs/depannage.md § 4", go="maillage.proposition")


def verdict(findings) -> tuple[str, str]:
    """(état, phrase) d'ensemble."""
    n = {s: sum(f.state == s for f in findings) for s in (ERROR, WARN)}
    if n[ERROR]:
        return ERROR, (f"Résultat à ne pas utiliser en l'état : {n[ERROR]} point"
                       f"{'s' if n[ERROR] > 1 else ''} bloquant{'s' if n[ERROR] > 1 else ''}, "
                       f"{n[WARN]} à vérifier.")
    if n[WARN]:
        return WARN, f"Résultat à confirmer : {n[WARN]} point{'s' if n[WARN] > 1 else ''} à vérifier."
    return OK, ("Aucun des contrôles de cet outil ne signale de problème (ils ne remplacent pas "
                "une comparaison à une référence).")


# --------------------------------------------------------------------------- arbre du modèle
_MISSING = re.compile(r"manquant|\bdonner\b|vide : il faut|exactement un")
_TAG = re.compile(r"^(?:Section )?\[{1,2}([^\]]+)\]{1,2}(?: n° (\d+),?)?\s*([\w]*)")
_MODEL_KEYS = {"model", "model_options", "wall_treatment"}
_BC_FR = {"wall": "paroi", "inlet": "entrée", "outlet": "sortie", "symmetry": "symétrie",
          "farfield": "champ lointain", "axis": "axe", "pressure_inlet": "entrée (p totale)",
          "slip_wall": "paroi glissante", "supersonic_inlet": "entrée supersonique",
          "supersonic_outlet": "sortie supersonique"}
_MODEL_FR = {"laminar": "laminaire", "sa": "Spalart-Allmaras", "ke": "k-ε", "kw": "k-ω",
             "sst": "k-ω SST", "sst_gamma": "SST + transition γ"}
_MESH_FR = {"rectangle": "rectangle", "ogrid": "en O", "cgrid": "en C",
            "unstructured": "triangles", "hybrid": "hybride", "file": "importé",
            "blocks": "multi-blocs", "box": "pavé 3D", "disk": "disque", "hole": "trou et chambre (3D)"}


def route(message: str) -> tuple[str, tuple | None]:
    """(nœud, chemin de la clé) concernés par un message de validate.check_case, d'après son
    préfixe « [section] clé »."""
    m = _TAG.match(message)
    if not m:
        if message.startswith("Maillage"):
            return "maillage", ("mesh", "type")
        if message.startswith("Rectangle") or message.startswith("Géométrie"):
            return "geometrie", None
        return "cas", None
    sec, _, key = m.group(1), m.group(2), m.group(3)
    top = sec.split(".")[0]
    path = tuple(sec.split(".")) + ((key,) if key else ())
    path = path if len(path) > 1 else None           # section sans clé : champ par défaut
    if top == "boundary":
        name = sec[len("boundary."):]
        if not key and "la vitesse" in message:
            key = "U"
        return (f"cl.{name}", ("boundary", name) + ((key,) if key else ())) if name else (
            "cl", None)
    if top in ("domain", "bodies"):
        return "geometrie", path
    if top == "mesh":
        return "maillage", path
    if top == "physics":
        return ("modele" if key in _MODEL_KEYS else "fluide"), path
    if top == "solver":
        return ("modele" if key in _MODEL_KEYS else "etude.type" if key in (
            "mode", "dt", "t_end") else "etude.numerique"), path
    if top in ("turbulence",):
        return "modele", path
    if top in ("energy",):
        return "thermique", path
    if top == "rotation":
        return "rotation", path
    if top == "output":
        return "etude.sorties", path
    if top in ("flow", "initial", "scalars", "porous", "actuator_disk"):
        return {"flow": "fluide", "initial": "initial"}.get(top, "options"), path
    return "cas", None


def case_messages(cfg) -> dict[str, list[tuple[str, str, tuple | None]]]:
    """{nœud : [(état, message, chemin)]} d'après validate.check_case (seule source)."""
    from .fv2d.validate import check_case
    out: dict[str, list] = {}

    def put(state, msg):
        key, path = route(msg)
        out.setdefault(key, []).append((state, msg, path))
    try:
        for w in check_case(copy.deepcopy(cfg)):
            put(WARN, w)
    except ValueError as exc:
        for e in str(exc).split("\n"):
            if e.startswith("Remarque : "):
                put(WARN, e.removeprefix("Remarque : "))
            elif e.strip():
                put(TODO if _MISSING.search(e) else ERROR, e)
    return out


def _bc_value(spec) -> str:
    t = str(spec.get("type", "?")).lower()
    s = _BC_FR.get(t, t)
    if t in ("inlet", "farfield") and "flow_rate" not in spec and spec.get("U") is not None:
        s += f", U = {_g(spec['U'])}"
    elif "flow_rate" in spec:
        s += f", Q = {_g(spec['flow_rate'])}"
    elif t == "wall" and any(c not in (0, 0.0) for c in spec.get("U") or []):
        s += f" mobile, U = {_g(spec['U'])}"
    elif t == "outlet":
        s += f", p = {_g(spec.get('p', 0.0))}"
    if "T" in spec:
        s += f", T = {_g(spec['T'])}"
    return s


def case_tree(cfg, base_dir=".", mesh=None, mesh_stale=False, guessed=(), run_cfg=None,
              summary=None, findings=None, failure: str = "", mesh_checks=None) -> Node:
    """Arbre du modèle avec l'état de chaque nœud.

    mesh : maillage affiché (None : pas encore fait) ; mesh_stale : ses réglages ont changé ;
    guessed : frontières dont la condition a été supposée d'après leur nom ; run_cfg, summary :
    cas et résumé du dernier calcul ; findings : `diagnose` de ce calcul ; failure : message
    du dernier calcul s'il a échoué ; mesh_checks : mesh.check() déjà calculé."""
    msgs = case_messages(cfg)
    ph, m, sc = _sec(cfg, "physics"), _sec(cfg, "mesh"), _sec(cfg, "solver")
    comp = bool(ph.get("compressible"))
    kind = str(m.get("type", "unstructured")).lower()
    good_mesh = mesh if not mesh_stale else None

    def node(key, label, value="", page="", path=None, state=OK, children=(), extra=()):
        mine = msgs.pop(key, []) + list(extra)
        n = Node(key, label, value, worst([state] + [s for s, _, _ in mine]
                                          + [c.state for c in children]),
                 [(s, t) for s, t, _ in mine], page, path, list(children))
        hit = next((p for s, _, p in sorted(mine, key=lambda x: -_RANK[x[0]]) if p), None)
        if hit:
            n.path = hit
        return n
    # --- géométrie
    bs = cfg.get("bodies") or []
    if kind in ("ogrid", "cgrid", "unstructured", "hybrid"):
        geo = ", ".join(str(b.get("name", b.get("type", "?"))) for b in bs
                        if isinstance(b, dict)) or "aucun corps"
        extra = [] if bs or "geometrie" in msgs else [
            (TODO, "Aucun corps défini (page Maillage, « Objets »).", ("bodies",))]
    elif kind in ("rectangle", "box"):
        a = [m.get(k) for k in ("x0", "x1", "y0", "y1")]
        geo = (f"{_g(a[1] - a[0])} × {_g(a[3] - a[2])}" if all(_num(v) is not None for v in a)
               else "à définir")
        extra = []
    elif kind == "hole":
        d = float(m.get("diameter", 1.0))
        geo, extra = (f"trou Ø {_g(d)} × {_g(m.get('length', 10.0))}, chambre Ø {_g(m.get('chamber_diameter') or 4 * d)} × "
                      f"{_g(m.get('chamber_length') or 2 * d)}"), []
    elif kind == "disk":
        geo, extra = f"disque, rayon {_g(m.get('radius', 0.5))}", []
    else:
        geo, extra = {"file": str(m.get("path") or "fichier à choisir"),
                      "blocks": f"{len(m.get('blocks') or [])} blocs"}.get(kind, ""), []
    n_geo = node("geometrie", "Géométrie", geo, "maillage",
                 ("bodies",) if bs else ("mesh", {"hole": "diameter", "disk": "radius"}.get(kind, "x0")), extra=extra)
    # --- maillage
    extra, val = [], _MESH_FR.get(kind, kind)
    state = OK
    if mesh is None:
        extra.append((NONE, "Pas encore généré (le calcul maillera tout seul).", None))
        state = NONE
    elif mesh_stale:
        extra.append((STALE, "Réglages modifiés depuis le maillage affiché : à régénérer.",
                      None))
    else:
        val += f", {_g(int(mesh.n_cells))} cellules"
        extra += [(WARN, f"{w} (seuil usuel : précision et convergence dégradées).", None)
                  for w in (mesh.check() if mesh_checks is None else mesh_checks)]
    treat = sc.get("wall_treatment", "resolved")
    if not comp:
        for w, (mean, ymax) in expected_yplus(cfg, base_dir, good_mesh).items():
            st, why = yplus_verdict(mean, ymax, treat, turbulence_model(cfg))
            if st != OK:
                extra.append((WARN, f"y⁺ attendu sur « {w} » : ≈ {g2(mean)} en moyenne, ≈ "
                              f"{g2(ymax)} au maximum : {why}. Voir « Proposition ».",
                              ("mesh", "first_height")))
    # outil, pas une étape : jamais d'état (rien n'oblige à suivre la proposition)
    prop = Node("maillage.proposition", "Proposition", "y⁺, couches, domaine",
                NONE, [], "proposition")
    n_mesh = node("maillage", "Maillage", val, "maillage", ("mesh", "type"), state, [prop],
                  extra)
    # --- physique
    if comp:
        fl = _sec(cfg, "flow")
        n_fluid = node("fluide", "Écoulement amont", f"compressible, Mach {_g(fl.get('mach', '?'))}",
                       "toml")
    else:
        U, nu = reference_velocity(cfg, good_mesh), viscosity(cfg, good_mesh)
        L = _num(ph.get("reference_length", 1.0)) or 1.0
        law = _sec(ph, "viscosity").get("model")
        val = (f"Re = {_g(float(f'{U * L / nu:.4g}'))}" if U and nu else
               "Re inconnu avant maillage" if nu or ph.get("reynolds") else
               "" if law else "ν ou Re à donner")
        if law:
            val = f"{val}, {law}".lstrip(", ")
        n_fluid = node("fluide", "Fluide et échelles", val, "physique",
                       ("physics", "reynolds" if "reynolds" in ph else "nu"),
                       TODO if val == "ν ou Re à donner" else OK)
    model = turbulence_model(cfg)
    val = _MODEL_FR.get(model, model) + ("" if model == "laminar" else ", lois de paroi" if
                                         treat == "wall_function" else ", parois résolues")
    kids = [n_fluid, node("modele", "Turbulence", val, "physique",
                          ("physics", "model"))]
    if not comp:
        on = "energy" in cfg
        kids.append(node("thermique", "Thermique", "température résolue" if on else
                         "non résolue", "physique", ("energy", "Pr"), OK if on else NONE))
    if cfg.get("rotation") or "rotation" in msgs:
        r = _sec(cfg, "rotation")
        kids.append(node("rotation", "Repère tournant", f"{_g(r['rpm'])} tr/min" if _num(r.get("rpm")) is not None else
                         f"ω = {_g(r.get('omega', '?'))} rad/s", "physique", ("rotation", "rpm" if "rpm" in r else "omega")))
    opts = [n for k, n in (("scalars", "scalaires"), ("porous", "zones poreuses"),
                           ("actuator_disk", "disques")) if cfg.get(k)]
    if opts or "options" in msgs:
        kids.append(node("options", "Options", ", ".join(opts), "physique"))
    ini = _sec(cfg, "initial")
    from .fv2d.case import start_velocity
    kids.append(node("initial", "État initial", "reprise d'un calcul" if ini.get("restart")
                     else f"U = {_g(start_velocity(cfg, len(ini.get('U') or [0.0, 0.0])))}" if not comp else "amont",
                     "physique", ("initial", "U")))
    n_phys = Node("physique", "Physique", "", worst(k.state for k in kids), [], "physique",
                  None, kids)
    # --- conditions limites
    bnd = _sec(cfg, "boundary")
    if good_mesh is not None:
        per = {p for pair in good_mesh.periodic_pairs for p in pair[:2]}
        names = [n for n, _, _ in good_mesh.all_boundary_patches() if n not in per]
    else:
        names = expected_boundaries(cfg, base_dir)
    kids = []
    for n in dict.fromkeys([*(names if names is not None else bnd), *bnd]):
        spec, extra, st = bnd.get(n), [], OK
        if not isinstance(spec, dict):
            extra.append((TODO, f"Condition à choisir pour la frontière « {n} ».",
                          ("boundary", n, "type")))
            spec = {}
        elif names is not None and n not in names:
            extra.append((WARN, f"Aucune frontière « {n} » dans ce maillage : condition ignorée "
                          "par le calcul.", ("boundary", n)))
        elif n in guessed:
            extra.append((WARN, "Condition supposée d'après le nom de la frontière : à "
                          "confirmer.", ("boundary", n, "type")))
        kids.append(node(f"cl.{n}", n, _bc_value(spec) if spec.get("type") else "à définir",
                         "conditions", ("boundary", n), st, (), extra))
    extra = [] if kids else [(TODO, "Aucune frontière connue : définir la géométrie ou générer "
                              "le maillage.", None)]
    n_cl = node("cl", "Conditions limites", "", "conditions", None,
                worst(k.state for k in kids) if kids else TODO, kids, extra)
    # --- étude
    steady = str(sc.get("mode", "steady")).lower() == "steady"
    extra = []
    sus = unsteady_suspect(cfg, base_dir, good_mesh) if not comp else None
    if sus:
        extra.append((WARN, f"« {sus[0].name} » est non profilé et Re = {sus[1]:.3g} > 47 : "
                      "l'écoulement réel est probablement instationnaire (C_d 17 % trop bas "
                      "en stationnaire à Re = 100, docs/depannage.md § 4).", ("solver", "mode")))
    kids = [node("etude.type", "Régime", "stationnaire" if steady else
                 f"instationnaire, t final = {_g(sc.get('t_end', '?'))}", "numerique",
                 ("solver", "mode"), extra=extra),
            node("etude.numerique", "Schémas et arrêt",
                 (f"tol {_num(sc.get('tol', 1e-5)) or 0:.0e}, ≤ {_g(sc.get('max_iter', 3000))} "
                  "it.") if steady else f"Δt = {_g(sc.get('dt', '?'))}", "numerique",
                 ("solver", "tol" if steady else "dt")),
            node("etude.sorties", "Sorties", str(_sec(cfg, "output").get("directory", "")),
                 "numerique", ("output", "directory"))]
    n_study = Node("etude", "Étude", "", worst(k.state for k in kids), [], "numerique", None,
                   kids)
    # --- résultats
    stale = changed_keys(run_cfg, cfg) if summary is not None and run_cfg is not None else []
    if failure:
        n_calc = Node("calcul", "Calcul", "échec du dernier calcul", ERROR,
                      [(ERROR, failure)], "calcul")
    elif summary is None:
        n_calc = Node("calcul", "Calcul", "pas encore lancé", NONE, [], "calcul")
    elif stale:
        more = [f"… et {len(stale) - 6} autres"] if len(stale) > 6 else []
        n_calc = Node("calcul", "Calcul", "à relancer", STALE,
                      [(STALE, "Réglages modifiés depuis le calcul : " + " ; ".join(
                          stale[:6] + more) + ".")], "calcul")
    else:
        c = summary.get("converged")
        n_calc = Node("calcul", "Calcul", "convergé" if c else "non convergé" if c is False
                      else "terminé", ERROR if c is False else OK, [], "calcul")
    if summary is None:
        n_res = Node("resultats", "Résultats", "", NONE, [], "resultats")
    else:
        st, phrase = verdict(findings or [])
        kids = [Node("resultats.diagnostic", "Diagnostic",
                     "du calcul précédent" if stale else
                     {ERROR: "ne pas utiliser", WARN: "à confirmer", OK: "rien à signaler"}[st],
                     STALE if stale else st,
                     [] if stale else [(st, phrase)] + [(f.state, f"{f.title}" + (f" — {f.action}" if f.action
                                                                 else ""))
                                       for f in findings or [] if f.state in (ERROR, WARN)],
                     "diagnostic"),
                Node("resultats.champs", "Champs et efforts", "", STALE if stale else OK, [],
                     "resultats")]
        n_res = Node("resultats", "Résultats", "périmés" if stale else "",
                     STALE if stale else st, [], "resultats", None, kids)
    root = Node("cas", "Cas", "", OK, [], "", None,
                [n_geo, n_mesh, n_phys, n_cl, n_study, n_calc, n_res])
    # messages sans nœud reconnu : jamais perdus
    for left in msgs.values():
        root.messages += [(s, t) for s, t, _ in left]
    root.state = worst([c.state for c in root.children] + [s for s, _ in root.messages])
    return root


def next_step(root: Node) -> tuple[Node, str]:
    """Première chose à faire, dans l'ordre de l'arbre."""
    def deepest(n):
        """Feuille la plus à gauche qui porte l'état du nœud."""
        c = next((c for c in n.children if c.state == n.state), None)
        return deepest(c) if c is not None and not n.messages else n
    for s in (ERROR, TODO):
        for n in root.children[:5]:                  # avant le calcul
            if n.state == s:
                d = deepest(n)
                return d, next((t for st, t in d.messages if st == s), d.label)
    calc = root.find("calcul")
    if calc.state == ERROR and calc.messages:
        return calc, "Le dernier calcul a échoué : voir le message."
    if calc.state in (NONE, STALE):
        warn = [n for r in root.children[:5] for n in r.walk()
                if any(s == WARN for s, _ in n.messages)]
        if warn:
            return warn[0], "Rien ne bloque le calcul. À vérifier d'abord : " + next(
                t for s, t in warn[0].messages if s == WARN)
    if calc.state == NONE:
        mesh = root.find("maillage")
        if mesh.state == NONE:
            return mesh, "Générer le maillage (ou lancer le calcul, qui maillera)."
        return calc, "Le cas est complet : lancer le calcul."
    if calc.state == STALE:
        return calc, "Réglages modifiés depuis le calcul : relancer."
    d = root.find("resultats.diagnostic")
    if len(d.messages) > 1:
        return d, d.messages[1][1] + "."
    return d, "Aucun point à reprendre : lire le diagnostic, puis comparer à une référence."
