"""Campagne 18 : invariances physiques. Le même calcul, déplacé, tourné, retourné, à une autre
échelle ou à une autre vitesse, doit donner les mêmes champs sans dimension, cellule par cellule.

Parti de C35 (2026-12-22) : aires et centres des cellules faux loin de l'origine, sans message.
Un défaut de ce genre ne se voit pas en comparant à une référence (le cas de référence est
toujours près de l'origine, en axes x / y, avec L = 1 et U = 1).

    python tools/audit/c18_invariances.py [cas ...] [--transfo T R M S V]

Nombre d'itérations fixé (tol = 0) : deux calculs équivalents doivent rester à l'arrondi près,
même non convergés. Écart affiché : max |Δ| / échelle sur toutes les cellules.
T : translation (1000, 6500) ; R : rotation de 37° ; M : miroir y → −y ; S : longueurs × 1e-3 ;
V : vitesses × 100 ; s et v : longueurs × 1000 et vitesses × 0.01 (nombres sans dimension
inchangés). Un seuil en valeur absolue peut n'agir que dans un sens.

Écart à nombre d'itérations fixé mais pas à convergence : arrêt des solveurs linéaires à une
itération près, ou terme explicite (symétrie inclinée du couplé). À convergence (--tol 1e-9),
un écart supérieur à ~100 × tol est un défaut."""
import argparse
import copy
import re
import sys
import tempfile
import warnings

import numpy as np

from microrans.cli import examples_dir
from microrans.fv2d.case import run_case
from microrans.mesh2d.builder import build_mesh, load_config
from microrans.mesh2d.mesh import Mesh2D

warnings.simplefilter("ignore")
TH = np.radians(37.0)
ID = np.eye(2)
TRANSFOS = {"0": (ID, (0, 0), 1.0, 1.0),           # même calcul relancé : bruit de fond
            "T": (ID, (1000.0, 6500.0), 1.0, 1.0),
            "R": (np.array([[np.cos(TH), -np.sin(TH)], [np.sin(TH), np.cos(TH)]]), (0, 0), 1, 1),
            "M": (np.diag([1.0, -1.0]), (0, 0), 1.0, 1.0),
            "S": (ID, (0, 0), 1e-3, 1.0),
            "V": (ID, (0, 0), 1.0, 100.0),
            "s": (ID, (0, 0), 1e3, 1.0),
            "v": (ID, (0, 0), 1.0, 0.01)}


def maillage(m, A, t, s):
    bnd = {p.name: m.face_nodes[p.start:p.start + p.size] for p in m.patches if p.size}
    per = []
    for a, b, *tr in getattr(m, "_paires", []):
        per.append((a, b, tuple(s * A @ np.asarray(tr[0]))) if tr else (a, b))
    return Mesh2D(s * m.points @ A.T + np.asarray(t, float), m.cell_nodes, bnd,
                  dict(m.patch_types), per or None)


def _vec(v, A, f=1.0):
    return (f * A @ np.asarray(v, float)).tolist()


def _expr(e, t):
    """Expression de x, y : seulement pour une translation."""
    return re.sub(r"\by\b", f"(y-({float(t[1])}))", re.sub(r"\bx\b", f"(x-({float(t[0])}))", e))


def config(c, A, t, s, v):
    """Le même cas, transformé ; None si le cas ne s'y prête pas (expression, région)."""
    c = copy.deepcopy(c)
    simple = np.array_equal(A, ID) and s == 1.0 and v == 1.0
    ph = c["physics"]
    comp = bool(ph.get("compressible"))
    if comp and v != 1.0:
        return None                                # le nombre de Mach changerait
    for k in ("nu",):
        if k in ph:
            ph[k] *= s * v
    if not comp:
        ph["reference_velocity"] = v * ph.get("reference_velocity", 1.0)
    ph["reference_length"] = s * ph.get("reference_length", 1.0)
    if "body_force" in ph:
        ph["body_force"] = _vec(ph["body_force"], A, v * v / s)
    miroir = np.linalg.det(A) < 0
    angle = np.degrees(np.arctan2(A[1, 0], A[0, 0]))
    if ph.get("angle_of_attack"):
        ph["angle_of_attack"] = (-1 if miroir else 1) * ph["angle_of_attack"] + angle
        tourne = False                             # la vitesse d'entrée suit déjà l'incidence
    else:
        tourne = True
    for sec in [*c["boundary"].values(), c.get("initial", {})]:
        if isinstance(sec.get("U"), list):
            if any(isinstance(x, str) for x in sec["U"]):
                if not simple:
                    return None
                sec["U"] = [_expr(x, t) if isinstance(x, str) else x for x in sec["U"]]
            elif tourne:
                sec["U"] = _vec(sec["U"], A, v)
            else:
                sec["U"] = [v * x for x in sec["U"]]
        for k, q in list(sec.get("scalars", {}).items()):
            if isinstance(q, str):
                if not simple:
                    return None
                sec["scalars"][k] = _expr(q, t)
        if "flow_rate" in sec:
            sec["flow_rate"] *= s * v
        if "vortex" in sec:
            sec["vortex"] = (s * A @ np.asarray(sec["vortex"]) + t).tolist()
    if comp and not np.array_equal(A, ID) and not ph.get("angle_of_attack"):
        ph["angle_of_attack"] = angle
    e = c.get("energy")
    if e and "gravity" in e:
        e["gravity"] = _vec(e["gravity"], A, v * v / s)
    for sc in c.get("scalars", {}).values():
        sc["diffusivity"] = sc.get("diffusivity", 0.0) * s * v
        if "source" in sc:
            sc["source"] *= v / s
    for p in c.get("porous", []):
        if not simple:
            return None
        p.update(x0=p["x0"] + t[0], x1=p["x1"] + t[0], y0=p["y0"] + t[1], y1=p["y1"] + t[1])
    for k in ("dt", "t_end"):
        if k in c["solver"]:
            c["solver"][k] *= s / v
    o = c.setdefault("output", {})
    for k in ("probes", "lines", "line_average"):
        o.pop(k, None)
    if "moment_center" in o:
        o["moment_center"] = (s * A @ np.asarray(o["moment_center"]) + t).tolist()
    return c


def champs(sol, A, s, v, comp):
    """Champs sans dimension, vecteurs ramenés dans les axes d'origine."""
    f = {}
    if comp:
        W = np.asarray(sol.primitives() if callable(getattr(sol, "primitives", None)) else sol.W)
        W = W if W.shape[0] != 4 or W.shape[1] == 4 else W.T
        return {"rho": W[:, 0], "U": W[:, 1:3] @ A, "p": W[:, 3]}
    f["U"] = np.asarray(sol.U) @ A / v
    f["p"] = np.asarray(sol.p) / v ** 2
    if not sol.has_fixed_p:
        f["p"] = f["p"] - f["p"][0]
    if getattr(sol, "nut", None) is not None and np.max(np.abs(sol.nut)) > 0:
        f["nut"] = np.asarray(sol.nut) / (s * v)
    if getattr(sol, "energy", None) is not None:
        f["T"] = np.asarray(sol.T)
    return f


def _ex(nom, **sol):
    c = load_config(examples_dir() / f"{nom}.toml")
    c["solver"].update(sol)
    return c


def cas_disponibles():
    cyl = load_config(examples_dir() / "mesh_cylindre_hybride.toml")
    cyl.update(initial={"U": [1.0, 0.0]}, solver={"mode": "steady"},
               physics={"reynolds": 20, "reference_velocity": 1.0, "reference_length": 1.0,
                        "model": "laminar"},
               boundary={"inlet": {"type": "inlet", "U": [1.0, 0.0]}, "outlet": {"type": "outlet"},
                         "bottom": {"type": "symmetry"}, "top": {"type": "symmetry"},
                         "cylinder": {"type": "wall"}})
    cyl["mesh"].update(h_surface=0.1, h_max=2.0, layers=dict(n=6, first_height=5e-3, ratio=1.3))
    tri = copy.deepcopy(cyl)
    tri["mesh"]["type"] = "unstructured"
    tri["mesh"].pop("layers")
    urans = copy.deepcopy(cyl)
    urans["physics"]["reynolds"] = 100
    urans["solver"] = {"mode": "transient", "dt": 0.05, "t_end": 0.5}
    d = {"cavite": _ex("cavite_re100"), "convection": _ex("convection_naturelle_ra1e5"),
         "poreux": _ex("filtre_poreux_conduite"), "scalaires": _ex("melange_deux_courants"),
         "plaque_sa": _ex("plaque_plane_sa"), "plaque_paroi": _ex("plaque_plane_loi_de_paroi"),
         "plaque_t3a": _ex("plaque_plane_transition_t3a"), "naca_sa": _ex("naca0012_sa"),
         "hybride": cyl, "triangles": tri, "urans": urans,
         "comp_naca": _ex("compressible_naca0012_transsonique"),
         "comp_plaque": _ex("compressible_plaque_laminaire"),
         "comp_rampe": _ex("compressible_rampe_mach2")}
    for m in ("ke", "kw", "sst"):
        c = _ex("plaque_plane_sa")
        c["physics"]["model"] = m
        d[f"plaque_{m}"] = c
    for nom in ("cavite", "naca_sa", "hybride", "plaque_sst"):
        c = copy.deepcopy(d[nom])
        c["solver"]["algorithm"] = "SIMPLEC"
        d[nom + "_simplec"] = c
    return d


def lance(c, m, it, tol=0.0):
    c = copy.deepcopy(c)
    c["solver"].update(tol=tol)
    c["solver"].pop("monitor_tol", None)
    if c["solver"].get("mode") != "transient":
        c["solver"]["max_iter"] = it
    with tempfile.TemporaryDirectory() as d:
        s, sol = run_case(c, out_dir=d, verbose=False, plot=False, return_solver=True, mesh=m)
    return s, sol


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("cas", nargs="*")
    ap.add_argument("--transfo", nargs="+", default=list(TRANSFOS))
    ap.add_argument("--it", type=int, default=0, help="itérations (défaut 12 ; SIMPLEC : 40)")
    ap.add_argument("--tol", type=float, default=0.0, help="comparer à convergence (résidus)")
    a = ap.parse_args()
    tous, mauvais = cas_disponibles(), 0
    for nom in a.cas or tous:
        c0 = tous[nom]
        m0 = build_mesh(c0, base_dir=str(examples_dir()))
        it = a.it or (5000 if a.tol else
                      40 if c0["solver"].get("algorithm") == "SIMPLEC" else 12)
        comp = bool(c0["physics"].get("compressible"))
        try:
            s0, r0 = lance(config(c0, ID, (0, 0), 1.0, 1.0), maillage(m0, ID, (0, 0), 1.0), it,
                           a.tol)
        except Exception as e:                     # noqa: BLE001 — campagne : on continue
            print(f"{nom:20s} référence : {type(e).__name__} {str(e)[:110]}", flush=True)
            mauvais += 1
            continue
        f0 = champs(r0, ID, 1.0, 1.0, comp)
        lig = []
        for k in a.transfo:
            A, t, s, v = TRANSFOS[k]
            c = config(c0, A, np.asarray(t, float), s, v)
            if c is None:
                lig.append(f"{k} —")
                continue
            try:
                s1, r = lance(c, maillage(m0, A, t, s), it, a.tol)
            except Exception as e:                 # noqa: BLE001
                lig.append(f"{k} {type(e).__name__} {str(e)[:70]}")
                mauvais += 1
                continue
            f = champs(r, A, s, v, comp)
            d = {q: np.max(np.abs(f[q] - f0[q])) / (np.max(np.abs(f0[q])) + 1e-300) for q in f0}
            q = max(d, key=d.get)
            pire = "!!" if d[q] > 1e-4 else ("?" if d[q] > 1e-7 else "")
            mauvais += d[q] > 1e-4
            fin = "" if not a.tol else f" {s1['iterations']} it" + ("" if s1["converged"] else
                                                                   " NON CONVERGÉ")
            lig.append(f"{k} {d[q]:.1e} ({q}){pire}{fin}")
        print(f"{nom:20s} {m0.n_cells:6d} {s0.get('algorithm') or '':8s}| " + " | ".join(lig),
              flush=True)
    print(f"{mauvais} écart(s) > 1e-4")
    return int(mauvais > 0)


if __name__ == "__main__":
    sys.exit(main())
