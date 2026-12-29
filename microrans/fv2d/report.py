"""Résumé lisible d'un calcul (interface, fin de calcul) à partir de summary.json : phrases
en français, 4 chiffres significatifs (avant : JSON brut à 16 chiffres)."""
from __future__ import annotations

from pathlib import Path

MODES = {"steady": "stationnaire", "transient": "instationnaire"}
ALGORITHMS = {"COUPLED": "couplé pression-vitesse", "SIMPLEC": "SIMPLEC", "SIMPLE": "SIMPLE"}
MODELS = {"laminar": "laminaire", "sa": "Spalart-Allmaras", "ke": "k-ε", "kw": "k-ω",
          "sst": "k-ω SST", "sst_gamma": "k-ω SST + transition γ", "euler": "Euler (non "
          "visqueux)"}
_DONE = {"mode", "model", "n_cells", "axisymmetric", "nu", "reference_velocity",
         "reference_length", "angle_of_attack", "converged", "iterations",
         "iterations_this_run", "wall_time_s", "wall_time_total_s", "U_mean", "backend",
         "checkpoint", "solver", "flux", "order", "limiter", "gas", "freestream", "reynolds",
         "dynamic_pressure", "final_residuals", "time", "steps", "steps_this_run",
         "totals_initial", "totals_final", "viscosity", "porous", "actuator_disks", "scalars",
         "probes", "lines", "animation", "restart", "fmg", "warnings", "dimension",
         "reference_area", "algorithm", "algorithm_choice", "microrans", "far_field", "ports", "head_loss", "rotation",
         "turbulent_prandtl"}


# Traitement résolu, centre de la 1re maille à y⁺ : écart (%) de λ, puis du Nusselt, à la limite des maillages fins,
# le plus petit et le plus grand mesurés (tuyau établi, Re_τ de 265 à 5 000, Pr = 0.7, taux 1.2 ; README, § 8, point 19 ;
# C71, 28 décembre 2026). Seuil : au-dessous, |écart de λ| ≤ 3 % (SST + γ : 3.5 % ; k-ε, remesuré le 29 après C69, départ depuis SST :
# +4 à +8 % à y⁺ ≤ 1).
YPLUS = {
    "sa": (3.5, {4: (5, 6, 2, 3), 5: (9, 12, 3, 5), 6: (12, 15, 4, 6), 15: (14, 17, 10, 13),
                 30: (-42, -38, -18, -16), 50: (-73, -69, -42, -39)}),
    "kw": (2.5, {3: (3, 5, 1, 2), 4: (8, 14, 3, 5), 5: (11, 19, 4, 7), 6: (14, 20, 5, 8), 15: (-13, -12, -5, -3),
                 30: (-51, -47, -25, -23), 50: (-74, -71, -44, -41)}),
    "sst": (2.5, {3: (2, 6, 1, 3), 4: (3, 8, 1, 3), 5: (3, 8, 1, 3), 6: (4, 8, 1, 3), 15: (-14, -14, -5, -3),
                  30: (-57, -54, -30, -28), 50: (-79, -77, -50, -48)}),
    "sst_gamma": (3.0, {4: (-2, 5, -1, 2), 5: (10, 26, 4, 11), 6: (12, 24, 5, 10), 15: (-26, -25, -11, -11),
                        30: (-58, -58, -31, -31), 50: (-80, -80, -50, -50)}),
    "ke": (1.0, {1: (6, 8, 2, 3), 2: (12, 17, 5, 7), 3: (13, 19, 4, 7), 4: (40, 53, 14, 19), 5: (45, 65, 16, 24),
                 15: (-11, 1, -6, 2)})}


def yplus_warning(model: str, wall: str, yp, d, area) -> str | None:
    """1re maille trop haute pour le traitement résolu : avertissement si l'erreur estimée sur le frottement d'ensemble
    (part du frottement qui vient de faces au-dessus du seuil × erreur mesurée à leur y⁺) dépasse 3 %. yp : y⁺, d :
    distance du centre, area : aire, par face. Dépassement local (point d'impact, bord d'attaque…) : signalé comme
    tel, et seulement au-delà de deux fois le seuil."""
    limit, table = YPLUS[model]
    over = yp > limit
    if not over.any():
        return None
    tau = (yp / d) * (yp / d) * area                              # ∝ |τ_w| A
    share, top = float(tau[over].sum() / tau.sum()), float(yp.max())
    fix = (f"diviser la hauteur de la 1re maille par {top:.2g} environ (y⁺ ≈ 1)" + (
        ", ou, si y⁺ dépasse 30 partout, wall_treatment = \"wall_function\"" if model in ("sa", "kw", "sst") else ""))
    y = float((tau * yp)[over].sum() / tau[over].sum())
    below, above = [k for k in table if k <= y], [k for k in table if k > y]
    near = below[-1:] + above[:1]
    if share * max(abs(v) for k in near for v in table[k][:2]) <= 3.0:
        if top <= 2 * limit:
            return None
        return (f"y⁺ max = {top:.3g} sur « {wall} » avec le traitement résolu, mais sur {_pct(area[over].sum() / area.sum())}"
                f" de la paroi seulement ({_pct(share)} du frottement) ; ailleurs y⁺ ≤ {limit:g}. Efforts d'ensemble peu "
                f"touchés, frottement et flux de chaleur faux à cet endroit. Correction : {fix}.")

    def span(lo, hi):
        lo, hi = (f"{v:+d}".replace("-", "−") for v in (lo, hi))
        return f"{lo} %" if lo == hi else f"{lo} à {hi} %"

    seen = " ; ".join(f"y⁺ = {k} : {span(*table[k][:2])} (chaleur {span(*table[k][2:])})" for k in near)
    return (f"y⁺ max = {top:.3g} sur « {wall} » avec le traitement résolu ; {_pct(share)} du frottement vient de mailles à "
            f"y⁺ > {limit:g}, seuil du modèle {MODELS[model]} (y⁺ moyen {y:.2g}). Frottement faux ; erreur mesurée dans un "
            f"tuyau, {seen}. Correction : {fix}.")


def _pct(x) -> str:
    return "moins de 1 %" if x < 0.01 else f"{100 * x:.0f} %"


def quality_text(mesh) -> list[str]:
    """Qualité du maillage en tête du calcul (avant : seulement par microrans mesh et
    l'interface, alors que le message de divergence y renvoie)."""
    q = mesh.quality()
    return ([f"Maillage : non-orthogonalité max {q['non_orthogonality_max_deg']:.1f}° (moy. "
             f"{q['non_orthogonality_mean_deg']:.1f}°), asymétrie max {q['skewness_max']:.2f}"]
            + [f"  ATTENTION : {w} (seuil usuel : précision et convergence dégradées)"
               for w in mesh.check()])


def _g(v) -> str:
    if isinstance(v, bool) or v is None:
        return {True: "oui", False: "non", None: "—"}[v]
    if isinstance(v, int):
        return f"{v:,}".replace(",", " ")
    if isinstance(v, float):
        return f"{v:.4g}" if v == v else "non défini"
    if isinstance(v, (list, tuple)):
        return "(" + ", ".join(_g(x) for x in v) + ")"
    return str(v)


def _walls(s: dict) -> dict:
    return {k: v for k, v in s.items() if isinstance(v, dict) and ("Cd" in v or "Cd_mean" in v)}


def summary_text(s: dict) -> str:
    """Texte du résumé ; les clés inconnues sont listées à la fin (rien n'est perdu)."""
    comp = s.get("solver") == "compressible"
    out = []
    mode = MODES.get(s.get("mode"), s.get("mode", "?"))
    model = MODELS.get(str(s.get("model")).lower(), s.get("model", "?"))
    head = f"Calcul {'compressible ' if comp else ''}{mode}, {model}"
    if s.get("axisymmetric"):
        head += ", axisymétrique"
    if s.get("dimension") == 3:
        head += ", 3D"
    out.append(f"{head} — {_g(s.get('n_cells'))} cellules.")
    if comp:
        out.append(f"Schéma : flux {s.get('flux')}, ordre {s.get('order')}, limiteur "
                   f"{s.get('limiter')}.")
    t = s.get("wall_time_total_s", s.get("wall_time_s"))
    dur = f" ({t:.1f} s)" if isinstance(t, (int, float)) else ""
    if s.get("converged") is True:
        out.append(f"Convergé en {_g(s.get('iterations'))} itérations{dur}.")
    elif s.get("converged") is False:
        out.append(f"NON CONVERGÉ après {_g(s.get('iterations'))} itérations{dur} : "
                   "résultats à vérifier (augmenter max_iter, voir les résidus).")
    elif "time" in s:
        steps = f" en {_g(s['steps'])} pas" if "steps" in s else ""
        out.append(f"Temps simulé t = {_g(s['time'])}{steps}{dur}.")
    elif dur:
        out.append(f"Terminé{dur}.")
    for w in s.get("warnings") or []:
        out.append(f"ATTENTION : {w}")
    if comp:
        fs = s.get("freestream") or {}
        if fs:
            out.append(f"Amont : Mach {_g(fs.get('mach'))}, vitesse {_g(fs.get('speed'))} "
                       f"m/s, p = {_g(fs.get('p'))} Pa, T = {_g(fs.get('T'))} K, "
                       f"ρ = {_g(fs.get('rho'))} kg/m³"
                       + (f", Re = {_g(s['reynolds'])}" if s.get("reynolds") else "") + ".")
        res = s.get("final_residuals")
        if res:
            out.append("Résidus finaux : " + ", ".join(f"{k} {_g(v)}" for k, v in res.items())
                       + ".")
        ti, tf = s.get("totals_initial"), s.get("totals_final")
        if ti and tf and ti.get("mass"):
            out.append(f"Conservation : masse {_g(tf['mass'] / ti['mass'] - 1.0)} (écart "
                       "relatif final / initial).")
    elif s.get("nu"):
        U, L = s.get("reference_velocity", 1.0), s.get("reference_length", 1.0)
        out.append(f"ν = {_g(s['nu'])} m²/s, U = {_g(U)}, L = {_g(L)} → Re = U L / ν = "
                   f"{_g(U * L / s['nu'])}.")
    if s.get("angle_of_attack"):
        out.append(f"Incidence α = {_g(s['angle_of_attack'])}°.")
    walls = _walls(s)
    if walls:
        out.append("")
        if comp:
            out.append("Efforts (coefficients : force / (½ ρ U² L), par unité de profondeur) :")
        elif s.get("axisymmetric"):
            out.append("Efforts (coefficients : force sur 360° / (½ U² A_ref), A_ref = π L²/4 "
                       "par défaut) :")
        elif s.get("dimension") == 3:
            out.append("Efforts (coefficients : force / (½ U² A_ref), A_ref = "
                       f"{_g(s.get('reference_area'))} ; Cs : effort latéral selon z) :")
        else:
            out.append("Efforts (coefficients : force / (½ U² L), par unité de profondeur) :")
        def c(v, w):                                # bruit d'arrondi (1e-17…) : 0
            ref = max(abs(w.get(k, 0.0) or 0.0) for k in ("Cd", "Cl", "Cm", "Cd_mean"))
            return "0" if isinstance(v, float) and abs(v) < 1e-9 * ref else _g(v)

        yp = any("yplus_max" in w for w in walls.values())
        cs = any("Cs" in w for w in walls.values())
        w0 = max(9, max(len(n) for n in walls) + 1)
        # une espace au moins entre colonnes (avant : « 2.134-3.938e-09 » collés)
        out.append(f"  {'frontière':<{w0}} {'Cd':>9} {'Cl':>9}" + (f" {'Cs':>9}" if cs else "")
                   + f" {'Cm':>9}" + (f" {'y⁺ max':>8}" if yp else ""))
        for name, w in walls.items():
            out.append(f"  {name:<{w0}} {c(w.get('Cd'), w):>9} {c(w.get('Cl'), w):>9}"
                       + (f" {c(w.get('Cs'), w):>9}" if cs else "")
                       + f" {c(w.get('Cm'), w):>9}"
                       + (f" {_g(w.get('yplus_max')):>8}" if yp else ""))
        for name, w in walls.items():
            if "Cd_pressure" in w:
                visc = w.get("Cd_viscous") or 0.0
                sign = "−" if visc < 0 else "+"
                out.append(f"  {name} : Cd = {c(w.get('Cd_pressure'), w)} (pression) {sign} "
                           f"{c(abs(visc), w)} (frottement).")
            if "strouhal" in w:
                out.append(f"  {name}, sur la 2e moitié du calcul : Cd moyen "
                           f"{_g(w.get('Cd_mean'))}, Cl efficace {_g(w.get('Cl_rms'))}, "
                           f"amplitude de Cl {_g(w.get('Cl_amplitude'))}, Strouhal "
                           f"{_g(w.get('strouhal'))} ({_g(w.get('periods_used'))} périodes).")
            if "Nu_mean" in w:
                out.append(f"  {name} : Nusselt moyen {_g(w['Nu_mean'])}, flux de chaleur "
                           f"{_g(w.get('heat_flux'))}.")
            if "torque" in w:
                out.append(f"  {name} : couple {_g(w['torque'])}.")
            extra = {k: v for k, v in w.items() if k not in (
                "Cd", "Cl", "Cs", "Cm", "Cd_pressure", "Cd_viscous", "yplus_max", "yplus_mean",
                "strouhal", "Cd_mean", "Cl_rms", "Cl_amplitude", "periods_used", "Nu_mean",
                "heat_flux", "torque")}
            if extra:
                out.append(f"  {name} : " + ", ".join(f"{k} = {_g(v)}" for k, v in extra.items()))
    ports = s.get("ports")
    if ports:
        rot = any("p_total_reduced" in d for d in ports.values())
        heads = [("flow_rate", "débit sortant"), ("p", "p statique"), ("p_total", "p totale")] + (
            [("p_total_reduced", "p tot. − ½Ω²r²")] if rot else []) + (
            [("T", "T mélange")] if any("T" in d for d in ports.values()) else [])
        w0 = max(9, max(map(len, ports)) + 1)
        out += ["", "Entrées et sorties (pressions divisées par ρ ; p totale et T : moyennes pondérées par le débit"
                + (" ; vitesses relatives) :" if rot else ") :"),
                f"  {'frontière':<{w0}} " + " ".join(f"{h:>14}" for _, h in heads)]
        out += [f"  {n:<{w0}} " + " ".join(f"{_g(d.get(k)):>14}" for k, _ in heads) for n, d in ports.items()]
        if s.get("head_loss") is not None:
            out.append(f"  Perte de charge (entrée − sortie de {'p tot. − ½Ω²r²' if rot else 'la pression totale'}) : "
                       f"{_g(s['head_loss'])} m²/s².")
    other = []
    r = s.get("rotation")
    if r:
        w = [float(k) for k in r["omega"]]
        n = sum(k * k for k in w) ** 0.5
        other.append(f"Repère tournant : {_g(n)} rad/s ({_g(n * 30.0 / 3.141592653589793)} tr/min) autour de l'axe de "
                     f"direction ({', '.join(_g(k / (n or 1.0)) for k in w)}) passant par ("
                     f"{', '.join(_g(k) for k in r['center'])}).")
    if s.get("turbulent_prandtl") is not None:
        from .turbulent_prandtl import describe
        other.append(f"Prandtl turbulent : {describe(s['turbulent_prandtl'])}.")
    v = s.get("viscosity")
    if isinstance(v, dict):
        other.append(f"Viscosité : {v.get('model')} ; ν de {_g(v.get('nu_min'))} à "
                     f"{_g(v.get('nu_max'))} m²/s ; {_g(v.get('cells_at_nu_max'))} cellule(s) "
                     "à la borne ν max.")
    for z in s.get("porous") or []:
        other.append(f"Zone poreuse « {z.get('name')} » : {_g(z.get('cells'))} cellules, "
                     f"vitesse moyenne {_g(z.get('U_mean'))}, dissipation "
                     f"{_g(z.get('dissipation'))}.")
    for d in s.get("actuator_disks") or []:
        other.append(f"Disque « {d.get('name')} » : poussée {_g(d.get('thrust'))}, couple "
                     f"{_g(d.get('torque'))}, puissance {_g(d.get('power'))}, vitesse au "
                     f"disque {_g(d.get('U_disk'))}.")
    for name, b in (s.get("scalars") or {}).items():
        flux = ", ".join(f"{p} {_g(x['flux'])}" for p, x in b.items()
                         if isinstance(x, dict) and "flux" in x)
        other.append(f"Scalaire « {name} » : flux sortants {flux} ; source totale "
                     f"{_g(b.get('source_total'))}.")
    for p in s.get("probes") or []:
        vals = ", ".join(f"{k} = {_g(x)}" for k, x in p.items() if k not in ("x", "y", "z"))
        where = ", ".join(_g(p[a]) for a in "xyz" if a in p)
        other.append(f"Sonde ({where}) : {vals}.")
    if s.get("U_mean") and not comp:
        u = s["U_mean"]
        if isinstance(u, (list, tuple)):              # L6 : bruit d'arrondi (1e-17…) → 0
            ref = max((abs(x) for x in u if isinstance(x, (int, float))), default=0.0)
            u = "(" + ", ".join("0" if isinstance(x, float) and abs(x) < 1e-9 * ref
                                else _g(x) for x in u) + ")"
        else:
            u = _g(u)
        other.append(f"Vitesse moyenne dans le domaine : {u}.")
    if other:
        out.append("")
        out.extend(other)
    files = [Path(p).name for p in (s.get("lines") or [])]
    if s.get("animation"):
        files.append(Path(s["animation"]).name)
    if files:
        out.append("")
        out.append("Fichiers : " + ", ".join(files) + ".")
    rest = {k: v for k, v in s.items() if k not in _DONE and k not in walls}
    if rest:
        out.append("")
        out.append("Autres valeurs : " + "; ".join(f"{k} = {_g(v)}" for k, v in rest.items()))
    out.append("")
    out.append("Toutes les valeurs : summary.json dans le dossier de résultats.")
    return "\n".join(out)
