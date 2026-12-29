"""Réglages acceptés mais ignorés dans le contexte du cas (C44, audit 4).

Une clé connue peut rester sans effet : température imposée sans [energy], vitesse sur une
sortie, omega sur une paroi sans rotation propre, intensité turbulente en laminaire… Le calcul
tourne alors avec une autre physique que celle écrite. Un avertissement par cause, avec la clé
qui manque. Limité à ce qui change la solution ou une sortie demandée : un réglage numérique
inutilisé ne change pas la solution convergée (liste : tools/audit/c19_cles_sans_effet.py).

Choix écrit en toutes lettres (model = "laminar", mode = "steady", enabled = false) : pas
d'avertissement pour les réglages laissés de côté, sauf une sortie demandée et impossible."""
from __future__ import annotations

import math

INC, COMP = "incompressible", "compressible"

# clés lues par type de frontière (type, scalars et scalar_flux : à part)
BC_INC = {"wall": ("U", "T", "q", "U_theta", "omega"),
          "inlet": ("U", "flow_rate", "profile", "T", "U_theta"),
          "pressure_inlet": ("p0", "p", "T", "U_theta"), "outlet": ("p", "p_mean"),
          "farfield": ("U", "p", "T", "U_theta", "vortex"), "symmetry": (), "axis": ()}
_STATE = ("mach", "pressure", "p", "temperature", "T", "density", "velocity", "U", "angle")
BC_COMP = {"farfield": (*_STATE, "vortex"), "supersonic_inlet": _STATE,
           "inlet": ("p0", "total_pressure", "T0", "total_temperature", "direction", "angle"),
           "outlet": ("p", "pressure"), "supersonic_outlet": (), "slip_wall": (), "symmetry": (),
           "wall": ("T", "temperature", "U")}
# clé -> clés prioritaires : si l'une est là, la première est ignorée
PRIORITY_BC = {INC: {"U": ("flow_rate",), "q": ("T",), "p": ("p0", "p_mean"), "U_theta": ("omega",)},
               COMP: {"mach": ("velocity", "U"), "angle": ("velocity", "U", "direction"),
                      "p": ("pressure",), "T": ("temperature",), "U": ("velocity",),
                      "total_pressure": ("p0",), "total_temperature": ("T0",)}}
_COMMON = ("type", "name", "patch_type", "angle", "incidence", "rotation_center", "scale",
           "translate")
SHAPES = {"circle": ("center", "radius"), "ellipse": ("center", "a", "b"),
          "rectangle": ("x0", "y0", "x1", "y1", "names"), "polygon": ("points",),
          "naca": ("code", "chord", "n", "closed_te", "trailing_edge"),
          "spline": ("points", "n"), "file": ("path", "sharp_angle", "smooth")}
REGIONS = {"rectangle": ("x0", "x1", "y0", "y1"), "circle": ("center", "radius"),
           "expression": ("expression",)}


def _table(d, key) -> dict:
    v = d.get(key) if isinstance(d, dict) else None
    return v if isinstance(v, dict) else {}


def _tables(d, key) -> list:
    v = d.get(key)
    return [x for x in v if isinstance(x, dict)] if isinstance(v, list) else []


def _names(keys) -> str:
    return ", ".join(keys)


def shapes(cfg: dict, mesh_type: str) -> list[str]:
    """[domain], [[bodies]] : paramètres d'un autre type de forme ; n d'un naca en O ou en C."""
    out = []
    dom = _table(cfg, "domain")
    for where, s in [("[domain]", dom)] * bool(dom) + [
            (f"[[bodies]] n° {i + 1}", b) for i, b in enumerate(_tables(cfg, "bodies"))]:
        kind = str(s.get("type", "")).lower()
        if kind not in SHAPES:
            continue
        read = SHAPES[kind]
        if kind == "naca" and "n" in s and mesh_type in ("ogrid", "cgrid"):
            out.append(f"{where} n : sans effet pour un maillage « {mesh_type} » (points du profil : "
                       "[mesh] n_around).")
        if kind == "file" and "smooth" in s and str(s.get("path", "")).lower().endswith((".dxf", ".svg")):
            out.append(f"{where} smooth : sans effet pour un fichier DXF ou SVG (segments et arcs "
                       "exacts), lu pour .dat, .txt et .csv.")
        extra = [k for k in s if k not in _COMMON and k not in read
                 and any(k in v for v in SHAPES.values())]
        if extra:
            out.append(f"{where} {_names(extra)} : sans effet pour une forme « {kind} » (lues : "
                       f"{_names(read)}"
                       + (" ; position : translate = [dx, dy])." if "center" in extra else ")."))
    return out


def _boundaries(cfg, kind, energy, swirl, viscous) -> list[str]:
    out, thermal, spin = [], [], []
    names = list(_table(cfg, "scalars")) if kind == INC else []
    for name, spec in _table(cfg, "boundary").items():
        if not isinstance(spec, dict) or not spec.get("type"):
            continue
        t, sec = str(spec["type"]).lower(), f"[boundary.{name}]"
        if kind == COMP:
            from .compressible import _ALIASES
            t = _ALIASES.get(t, t)
        table = BC_INC if kind == INC else BC_COMP
        if t not in table:
            continue                                      # type inconnu : refusé au lancement
        read = table[t]
        known = {k for v in table.values() for k in v}
        given = [k for k in spec if k in known]
        wrong = [k for k in given if k not in read]
        if wrong:
            out.append(f"{sec} {_names(wrong)} : sans effet pour une frontière « {t} » "
                       + (f"(lues : {_names(read)})." if read else "(aucune valeur à donner)."))
        for k, first in PRIORITY_BC[kind].items():
            win = [f for f in first if f in spec and f in read]
            if k in spec and k in read and win:
                out.append(f"{sec} {k} : ignoré, {win[0]} est donné aussi (garder l'un des deux).")
        if kind == COMP:
            if t == "wall" and not viscous and any(k in spec for k in read):
                out.append(f"{sec} {_names([k for k in read if k in spec])} : sans effet sans "
                           "viscosité, la paroi glisse ([flow] viscosity = \"constant\" ou "
                           "\"sutherland\").")
            continue
        if not energy:
            thermal += [f"{sec} {k}" for k in ("T", "q") if k in spec and k in read]
        if not swirl:
            spin += [(sec, t, k) for k in ("omega", "U_theta") if k in spec and k in read]
        if "profile" in spec and t == "inlet" and "flow_rate" not in spec and str(
                spec["profile"]).lower() != "uniform":
            out.append(f"{sec} profile : sans effet avec U, l'entrée reste uniforme ; donner le "
                       "débit flow_rate, ou une formule (U = [\"6*y*(1 - y)\", 0.0]).")
        for k in ("scalars", "scalar_flux"):
            bad = [n for n in _table(spec, k) if n not in names]
            if bad:
                out.append(f"{sec} {k} : {_names(bad)} inconnu(s), sans effet (scalaires du cas : "
                           f"{_names(names) or 'aucun'} ; à déclarer dans [scalars.<nom>]).")
        both = [n for n in _table(spec, "scalar_flux") if n in names and (
            n in _table(spec, "scalars") or t in ("inlet", "pressure_inlet", "farfield"))]
        if both:
            out.append(f"{sec} scalar_flux ({_names(both)}) : ignoré, la valeur du scalaire est "
                       "imposée sur cette frontière.")
    if thermal:
        out.append(f"{_names(thermal)} : sans effet, la température n'est pas calculée "
                   "(ajouter [energy], avec Pr et T_ref).")
    if spin:
        what = _names(f"{sec} {k}" for sec, _, k in spin)
        wall = any(t == "wall" and k == "omega" for _, t, k in spin)
        out.append(f"{what} : sans effet sans rotation propre ([physics] swirl = true, "
                   "axisymétrique)." + (" Cylindre tournant dans le plan, centre (xc, yc), "
                                        "ω en rad/s : U = [\"-ω*(y - yc)\", \"ω*(x - xc)\"] avec "
                                        "les nombres à la place de ω, xc, yc." if wall else ""))
    return out


def _rotation(cfg, ph) -> list[str]:
    from ..models import canonical_name
    out = []
    try:
        model = canonical_name(str(ph.get("model") or "laminar"))
    except (ValueError, KeyError):
        return out                              # modèle inconnu : signalé par validate
    opts = ph.get("model_options")
    on = opts.get("rotation_correction", True) if isinstance(opts, dict) else True
    if model != "laminar" and not (model in ("sa", "sst") and on):
        out.append("[rotation] : le modèle de turbulence ignore la rotation (turbulence amplifiée d'un côté "
                   "d'un canal, amortie de l'autre) ; frottement des deux parois égal au lieu de 1.7 pour 1 "
                   "(canal, 2Ωh/U = 0.45)" + (" ; choisir model = \"sst\", corrigé." if model != "sst" else "."))
    flat = [n for n, b in _table(cfg, "boundary").items() if isinstance(b, dict)
            and str(b.get("type", "")).lower() == "outlet" and "p_mean" not in b]
    if flat:
        out.append(f"[rotation] : pression uniforme sur la sortie {_names(flat)}. Juste si elle débouche dans "
                   "un grand volume ; si la conduite continue, Coriolis y veut une pression variable en "
                   "travers : donner p_mean (pression moyenne) au lieu de p.")
    return out


def _incompressible(cfg, dim) -> list[str]:
    from .rheology import PARAMS
    out = []
    ph, sc, oc = _table(cfg, "physics"), _table(cfg, "solver"), _table(cfg, "output")
    en = _table(cfg, "energy")
    energy = "energy" in cfg and en.get("enabled", True) is not False
    out += _boundaries(cfg, INC, "energy" in cfg, bool(ph.get("swirl")), True)
    if energy and "gravity" in en and "beta" not in en:
        out.append("[energy] gravity : sans effet sans la dilatation thermique beta (1/K, défaut "
                   "0) : pas de flottabilité.")
    if _table(ph, "model_options").get("buoyancy_production") and not (energy and en.get("beta")):
        out.append("[physics.model_options] buoyancy_production : sans effet sans flottabilité ([energy] beta).")
    if energy and "cp" in en and not _table(cfg, "rotation"):
        out.append("[energy] cp : sans effet sans repère tournant ([rotation]).")
    if not energy and oc.get("nusselt"):
        out.append("[output] nusselt : sans effet, la température n'est pas calculée ([energy]).")
    if not ph.get("model") and _table(cfg, "turbulence"):
        out.append("[turbulence] : sans effet, le calcul est laminaire (défaut) ; choisir un "
                   "modèle ([physics] model = \"sst\", \"sa\", \"kw\"…).")
    visc = _table(ph, "viscosity")
    if _table(cfg, "rotation"):
        out += _rotation(cfg, ph)
    law = str(visc.get("model", "newtonian")).lower()
    if law == "newtonian":
        extra = [k for k in visc if "model" not in visc]
        if extra:
            out.append(f"[physics.viscosity] {_names(extra)} : sans effet, fluide newtonien (ν de "
                       "[physics]) ; choisir une loi : model = \"power_law\", \"carreau\"…")
    elif law in PARAMS:
        every = {k for v in PARAMS.values() for k in v} | {"a"}
        read = (*PARAMS[law], *(("a",) if law == "carreau" else ()))
        extra = [k for k in visc if k in every and k not in read]
        if extra:
            out.append(f"[physics.viscosity] {_names(extra)} : sans effet pour la loi {law} (lues : "
                       f"{_names(read)}).")
        if "nu" in ph:
            out.append(f"[physics] nu : la viscosité vient de la loi {law} ; nu n'est pas utilisé.")
    if "reference_area" in ph and dim == 2 and not ph.get("axisymmetric"):
        out.append("[physics] reference_area : sans effet en 2D plan (coefficients rapportés à "
                   "reference_length) ; axisymétrique et 3D seulement.")
    init = _table(cfg, "initial")
    if "perturbation_center" in init and not init.get("perturbation"):
        out.append("[initial] perturbation_center : sans effet sans amplitude (perturbation).")
    for i, s in enumerate(_table(cfg, "scalars").items()):
        if isinstance(s[1], dict) and "diffusivity" in s[1] and "schmidt" in s[1]:
            out.append(f"[scalars.{s[0]}] schmidt : ignoré, diffusivity est donné aussi.")
    for i, z in enumerate(_tables(cfg, "porous")):
        sec = f"[[porous]] {z.get('name', f'n° {i + 1}')}"
        region = str(z.get("region", "rectangle"))
        extra = [k for r, v in REGIONS.items() if r != region for k in v if k in z]
        if region in REGIONS and extra:
            out.append(f"{sec} {_names(extra)} : sans effet, zone « {region} » (lues : "
                       f"{_names(REGIONS[region])}) ; choisir region.")
        if "darcy" in z and "permeability" in z:
            out.append(f"{sec} permeability : ignoré, darcy est donné aussi.")
    for i, d in enumerate(_tables(cfg, "actuator_disk")):
        sec = f"[[actuator_disk]] {d.get('name', f'n° {i + 1}')}"
        if "thrust" in d:
            if "thrust_coefficient" in d:
                out.append(f"{sec} thrust_coefficient : ignoré, thrust est donné aussi.")
            if "mode" in d:
                out.append(f"{sec} mode : sans effet avec thrust, dont le signe décide (> 0 : pousse "
                           "le fluide vers +x ; < 0 : le freine, éolienne).")
        if "center" in d and ph.get("axisymmetric"):
            out.append(f"{sec} center : sans effet en axisymétrique (disque sur l'axe).")
    alpha = ph.get("angle_of_attack")
    bnd = [b for b in _table(cfg, "boundary").values() if isinstance(b, dict)]
    if _num(alpha) and alpha and not any(b.get("type") in ("inlet", "farfield") for b in bnd):
        out.append("[physics] angle_of_attack : aucune vitesse amont à incliner (ni inlet ni "
                   "farfield) ; seuls les axes de Cd et Cl tournent.")
    if not alpha:
        for name, b in _table(cfg, "boundary").items():
            U = b.get("U") if isinstance(b, dict) and b.get("type") == "farfield" else None
            if (isinstance(U, (list, tuple)) and len(U) == dim and all(_num(c) for c in U)
                    and abs(U[1]) > 1e-9 * abs(U[0])):
                a, m = math.degrees(math.atan2(U[1], U[0])), math.hypot(U[0], U[1])
                z = ", 0.0" * (dim - 2)
                out.append(f"[boundary.{name}] U incliné de {a:.3g}° sans angle_of_attack : Cd et "
                           "Cl restent les composantes selon x et y, pas la traînée et la "
                           f"portance ; pour celles-ci : U = [{m:.6g}, 0.0{z}] et [physics] "
                           f"angle_of_attack = {a:.4g}.")
                break
    if str(sc.get("mode", "steady")).lower() == "steady":
        unst = [k for k in ("animate", "average_from", "vtk_every") if oc.get(k)]
        if unst:
            out.append(f"[output] {_names(unst)} : sans effet en stationnaire ([solver] mode = "
                       "\"transient\").")
    return out


def _compressible(cfg) -> list[str]:
    out = []
    fl = _table(cfg, "flow")
    default = "constant" if "mu" in fl or "reynolds" in fl else "inviscid"
    visc = str(fl.get("viscosity", default)).lower()
    out += _boundaries(cfg, COMP, True, False, visc != "inviscid")
    if visc == "inviscid":
        extra = [k for k in ("mu", "reynolds", "prandtl", "T_ref", "sutherland_S") if k in fl]
        if extra:
            out.append(f"[flow] {_names(extra)} : sans effet, viscosity = \"inviscid\" (Euler : ni "
                       "frottement ni conduction) ; mettre \"constant\" ou \"sutherland\".")
    else:
        extra = [k for k in ("T_ref", "sutherland_S") if k in fl]
        if visc == "constant" and extra:
            out.append(f"[flow] {_names(extra)} : sans effet, viscosity = \"constant\" (loi de "
                       "Sutherland : \"sutherland\").")
        if "mu" in fl and "reynolds" in fl:
            out.append("[flow] mu : ignoré, reynolds est donné aussi (μ en est déduit).")
    if all(k in fl for k in ("pressure", "temperature", "density")):
        out.append("[flow] temperature : ignoré, pressure et density sont donnés aussi (deux "
                   "grandeurs suffisent).")
    if "mach" in fl and "velocity" in fl:
        out.append("[flow] mach : ignoré, velocity est donné aussi.")
    return out


def _num(v) -> bool:
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def unused(cfg: dict, kind: str, dim: int | None) -> list[str]:
    """Avertissements pour les réglages ignorés du cas (textes)."""
    out = _compressible(cfg) if kind == COMP else _incompressible(cfg, dim or 2)
    sc, init = _table(cfg, "solver"), _table(cfg, "initial")
    if "mode" not in sc and ("t_end" in sc or "dt" in sc):
        out.append(f"[solver] {_names(k for k in ('dt', 't_end') if k in sc)} : sans effet, le "
                   "calcul est stationnaire (mode = \"steady\" par défaut) ; pour un calcul "
                   "instationnaire : mode = \"transient\".")
    extra = [k for k in ("restart_mode", "restart_shift_U") if k in init]
    if extra and not init.get("restart"):
        out.append(f"[initial] {_names(extra)} : sans effet sans fichier de reprise (restart).")
    return out
