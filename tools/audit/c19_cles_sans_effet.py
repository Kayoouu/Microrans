"""Campagne 19 : chaque clé du fichier de cas a-t-elle un effet, ou un avertissement ?

Une clé acceptée, sans effet et sans message est un résultat faux silencieux en puissance :
l'utilisateur croit avoir changé le calcul (audit 4, 2026-12-23).

    python tools/audit/c19_cles_sans_effet.py [hôte ...] [--cles motif]

Chaque clé (valeur plausible différente du défaut) est ajoutée à chaque cas hôte, réduit à
quelques itérations. E : les champs, le maillage ou le résumé changent ; W : message nouveau qui
cite la clé ; X : cas refusé ; « ! » : rien du tout. Seuls les « ! » sont listés à la fin, à trier à la
main : certains sont normaux (sortie, matériel, valeur égale à celle du cas)."""
import argparse
import contextlib
import copy
import fnmatch
import hashlib
import io
import json
import re
import sys
import tempfile
import warnings

import numpy as np

from microrans.cli import examples_dir
from microrans.fv2d.case import run_case
from microrans.fv2d.validate import warn_case
from microrans.mesh2d.builder import load_config

EX = examples_dir()


def ex(nom, **sections):
    c = copy.deepcopy(load_config(EX / f"{nom}.toml"))
    c.pop("sweep", None)
    for s, v in sections.items():
        c.setdefault(s, {}).update(v)
    return c


def hotes():
    """Cas courts : une physique ou une famille de maillage chacun."""
    st = {"max_iter": 6, "tol": 1e-30}
    h = {
        "cavite": ex("cavite_re100", mesh={"nx": 12, "ny": 12}, solver=st),
        "plaque_sst": ex("plaque_plane_sa", physics={"model": "sst"}, solver=st),
        "plaque_ke": ex("plaque_plane_sa", physics={"model": "ke"}, solver=st),
        "cyl_O_urans": ex("cylindre_re100_urans", mesh={"n_around": 32, "n_radial": 16},
                          solver={"dt": 0.05, "t_end": 0.15}),
        "naca_C": ex("naca0012_sa", mesh={"type": "cgrid", "n_around": 32, "n_radial": 16,
                                          "n_wake": 8}, solver=st),
        "convection": ex("convection_naturelle_ra1e5", mesh={"nx": 16, "ny": 16}, solver=st),
        "tuyau_axi": ex("tuyau_turbulent_sst", solver=st),
        "transsonique": ex("compressible_naca0012_transsonique",
                           mesh={"n_around": 32, "n_radial": 16}, solver=st),
        "comp_plaque": ex("compressible_plaque_laminaire", solver=st),
        "canal_3d": ex("canal_turbulent_3d", solver=st),
        "melange": ex("melange_deux_courants", solver=st),
        "poreux": ex("filtre_poreux_conduite", solver=st),
        "sang": ex("sang_carreau_artere", solver=st),
        "eolienne": ex("eolienne_disque_actuateur", solver=st),
    }
    c = ex("naca0012_sa", solver=st)
    c["mesh"] = {"type": "unstructured", "h_max": 4.0, "h_surface": 0.1, "max_iter": 40}
    c["domain"] = {"type": "circle", "radius": 8.0, "name": "farfield"}
    h["triangles"] = c
    c = copy.deepcopy(c)
    c["mesh"].update(type="hybrid", layers={"n": 4, "first_height": 5e-3, "ratio": 1.3})
    h["hybride"] = c
    return h


# clé -> valeur essayée (« * » : toutes les frontières, l'une après l'autre)
CLES = {
    "mesh.cut_axis": True, "mesh.x0": -0.1, "mesh.nx": 9, "mesh.nz": 3, "mesh.grading": [2.0, 3.0],
    "mesh.n_around": 24, "mesh.n_radial": 12, "mesh.farfield_radius": 13.0,
    "mesh.first_height": 3e-3, "mesh.n_wake": 6, "mesh.wake_length": 7.0,
    "mesh.center": [0.3, 0.01], "mesh.h_max": 3.0, "mesh.h_surface": 0.07,
    "mesh.surface_angle": 20.0, "mesh.growth": 0.35, "mesh.max_iter": 25, "mesh.scale": 2.0,
    "mesh.path": "rien.msh",
    "domain.radius": 7.0, "domain.x0": -7.0, "domain.angle": 5.0,
    "bodies.0.radius": 0.3, "bodies.0.a": 0.4, "bodies.0.code": "0015", "bodies.0.chord": 0.9,
    "bodies.0.n": 60, "bodies.0.trailing_edge": "sharp", "bodies.0.closed_te": False,
    "bodies.0.angle": 3.0, "bodies.0.incidence": 3.0, "bodies.0.rotation_center": [0.5, 0.1],
    "bodies.0.scale": 0.9, "bodies.0.translate": [0.1, 0.0], "bodies.0.sharp_angle": 20.0,
    "bodies.0.x0": -0.2, "bodies.0.center": [0.1, 0.1],
    "physics.nu": 0.0123, "physics.reynolds": 321.0, "physics.reference_velocity": 1.7,
    "physics.reference_length": 1.9, "physics.reference_area": 2.3, "physics.model": "sa",
    "physics.model_options.ft2": True, "physics.model_options.kato_launder": True,
    "physics.model_options.faute_de_frappe": 1, "physics.body_force": [0.01, 0.0],
    "physics.angle_of_attack": 2.0, "physics.axisymmetric": True, "physics.swirl": True,
    "physics.viscosity.K": 0.01, "physics.viscosity.n": 0.7, "physics.viscosity.a": 1.5,
    "physics.viscosity.m": 0.7, "physics.viscosity.tau_y": 0.01, "physics.viscosity.relax": 0.3,
    "physics.viscosity.nu_max": 0.004, "physics.viscosity.gamma_ref": 3.0,
    "flow.mach": 0.6, "flow.gamma": 1.3, "flow.prandtl": 0.9, "flow.mu": 1e-3,
    "flow.reynolds": 700.0, "flow.T_ref": 250.0, "flow.sutherland_S": 90.0,
    "flow.density": 1.5, "flow.pressure": 9e4, "flow.temperature": 310.0,
    "flow.velocity": [90.0, 3.0], "flow.viscosity": "constant",
    "initial.U": [0.2, 0.05], "initial.perturbation": 0.3,
    "initial.perturbation_center": [2.0, 0.1], "initial.restart_mode": "fields",
    "initial.restart_shift_U": [0.1, 0.0], "initial.rho": 1.1, "initial.p": 9e4,
    "initial.T": 280.0, "initial.mach": 0.3,
    "turbulence.intensity": 0.05, "turbulence.viscosity_ratio": 7.0,
    "energy.Pr": 3.0, "energy.Pr_t": 0.6, "energy.beta": 0.01, "energy.T_ref": 3.0,
    "energy.gravity": [0.5, -3.0], "energy.T0": 2.0, "energy.delta_T": 5.0, "energy.source": 1.3,
    "scalars.traceur.schmidt": 0.4, "scalars.traceur.Sc_t": 0.3, "scalars.traceur.source": 2.0,
    "scalars.traceur.initial": 0.4, "scalars.traceur.scheme": "upwind",
    "porous.0.darcy": 77.0, "porous.0.permeability": 0.03, "porous.0.forchheimer": 3.0,
    "porous.0.angle": 30.0, "porous.0.center": [1.0, 0.1], "porous.0.radius": 0.4,
    "actuator_disk.0.radius": 0.4, "actuator_disk.0.hub_radius": 0.1,
    "actuator_disk.0.thrust": 0.3, "actuator_disk.0.thrust_coefficient": 0.5,
    "actuator_disk.0.torque": 0.05, "actuator_disk.0.mode": "propeller",
    "actuator_disk.0.distribution": "uniform",
    "boundary.*.U": [0.3, 0.02], "boundary.*.p": 0.7, "boundary.*.p0": 1.3, "boundary.*.T": 7.0,
    "boundary.*.q": 3.0, "boundary.*.flow_rate": 0.3, "boundary.*.profile": "parabolic",
    "boundary.*.U_theta": 0.3, "boundary.*.omega": 2.0, "boundary.*.mach": 0.4,
    "boundary.*.angle": 3.0, "boundary.*.direction": [1.0, 0.1], "boundary.*.T0": 330.0,
    "boundary.*.vortex": [0.25, 0.0], "boundary.*.velocity": [80.0, 1.0],
    "boundary.*.density": 1.4, "boundary.*.scalars.inconnu": 1.0,
    "boundary.*.scalar_flux.inconnu": 1.0,
    "solver.algorithm": "SIMPLE", "solver.relax_U": 0.6, "solver.relax_p": 0.4,
    "solver.relax_turb": 0.5, "solver.relax_turb_cfl": 3.0, "solver.relax_T": 0.4,
    "solver.relax_scalar": 0.4, "solver.pseudo_dt": 0.3, "solver.pseudo_cfl": 2.0,
    "solver.convection_U": "upwind", "solver.convection_turb": "linearUpwind",
    "solver.convection_T": "upwind", "solver.solver_p": "direct", "solver.solver_U": "direct",
    "solver.solver_turb": "direct", "solver.time_scheme": "euler", "solver.adjust_dt": True,
    "solver.max_co": 0.2, "solver.max_dt": 0.01, "solver.cn_theta": 0.8,
    "solver.ddt_phi_coeff": 0.3, "solver.wall_treatment": "wall_function", "solver.threads": 2,
    "solver.n_outer": 4, "solver.n_corr": 4, "solver.turbulence_every_outer": True,
    "solver.n_nonorth": 3, "solver.nonorth_limit": 0.2, "solver.gradient": "corrected",
    "solver.max_iter": 4, "solver.dt": 0.03, "solver.t_end": 0.1, "solver.fmg_levels": 1,
    "solver.fmg_tol": 0.5, "solver.flux": "hllc", "solver.order": 1, "solver.limiter": "none",
    "solver.venkat_k": 2.0, "solver.limiter_freeze": 2, "solver.entropy_fix": 0.4,
    "solver.cfl": 0.4, "solver.steady_scheme": "rk5", "solver.cfl_max": 3.0,
    "solver.cfl_growth": 1.01, "solver.cfl_adapt": False, "solver.cfl_cuts": 0,
    "solver.linear_sweeps": 1, "solver.implicit_jacobian": "rusanov",
    "solver.linear_solver": "sgs", "solver.linear_iter": 1, "solver.linear_tol": 0.5,
    "solver.first_order_iter": 3, "solver.viscous_factor": 9.0, "solver.monitor_window": 3,
    "output.forces": [], "output.moment_center": [0.25, 0.1], "output.average_from": 0.06,
    "output.animate": "vorticity", "output.animate_every": 1, "output.animate_fps": 3,
    "output.vtk_every": 1, "output.nusselt": "bulk", "output.slice_axis": "x",
    "output.slice_value": 0.3, "output.vtk_format": "ascii",
}


def poser(c, chemin, valeur):
    d, parts = c, chemin.split(".")
    for i, p in enumerate(parts[:-1]):
        suivant = parts[i + 1]
        if isinstance(d, list):
            if int(p) >= len(d):
                raise KeyError(chemin)
            d = d[int(p)]
        else:
            if suivant == "0" and p not in d:
                raise KeyError(chemin)
            d = d.setdefault(p, {})
    d[parts[-1]] = valeur


def empreinte(x, h):
    if isinstance(x, dict):
        for k in sorted(x, key=str):
            if not re.search(r"time_s|time$|timings|directory|checkpoint|file|warnings|backend"
                             r"|algorithm_choice|path|animation", str(k)):
                h.update(str(k).encode())
                empreinte(x[k], h)
    elif isinstance(x, (list, tuple)):
        for v in x:
            empreinte(v, h)
    elif isinstance(x, np.ndarray):
        h.update(np.ascontiguousarray(x).tobytes())
    else:
        h.update(repr(x).encode())


def calcul(c):
    """(empreinte, messages) ; empreinte = « refus … » si le cas est refusé."""
    h, f = hashlib.sha256(), io.StringIO()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            messages = list(warn_case(c, base_dir=str(EX)))
        except ValueError as e:
            return "refus : " + str(e)[:150], []
    with tempfile.TemporaryDirectory() as d, contextlib.redirect_stdout(f), \
            contextlib.redirect_stderr(f), warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        try:
            s, sol = run_case(copy.deepcopy(c), base_dir=str(EX), out_dir=d, verbose=True,
                              plot=False, return_solver=True)
        except Exception as e:                       # noqa: BLE001 — refus ou plantage : noté
            return f"refus : {type(e).__name__} {str(e)[:150]}", messages
        from pathlib import Path
        sorties = sorted(p.name for p in Path(d).rglob("*") if p.is_file())
    empreinte(sorties, h)
    empreinte(json.loads(json.dumps(s, default=str)), h)
    empreinte(np.asarray(sol.mesh.points), h)
    for a in ("U", "p", "T", "nut", "W", "Q"):
        v = getattr(sol, a, None)
        if v is not None and not callable(v):
            empreinte(np.asarray(v), h)
    messages += s.get("warnings", []) + [str(x.message) for x in w] + f.getvalue().splitlines()
    return h.hexdigest(), messages


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("hote", nargs="*")
    p.add_argument("--cles", default="*", help="motif (ex. solver.*)")
    a = p.parse_args()
    muets = []
    for nom, c0 in hotes().items():
        if a.hote and nom not in a.hote:
            continue
        h0, m0 = calcul(c0)
        print(f"== {nom} : {h0[:60]}", flush=True)
        if h0.startswith("refus"):
            continue
        vus = set(m0)
        for cle, val in CLES.items():
            if not fnmatch.fnmatch(cle, a.cles):
                continue
            noms = [cle] if ".*." not in cle else [cle.replace("*", b, 1) for b in c0["boundary"]]
            for k in noms:
                c = copy.deepcopy(c0)
                try:
                    poser(c, k, val)
                except KeyError:
                    continue
                if c == c0:
                    continue
                parts = [x for x in k.split(".") if not x.isdigit()]
                if len(parts) > 2 and parts[0] == "boundary":        # nom de la frontière : exclu
                    parts = parts[2:]
                court = "|".join(re.escape(x) for x in set(parts) - {
                    "solver", "physics", "mesh", "output", "boundary", "initial"})
                h, m = calcul(c)
                cite = any(re.search(rf"\b({court})\b", x) for x in m if x not in vus)
                if h.startswith("refus"):
                    etat = "X"
                elif h != h0:
                    etat = "E"
                else:
                    etat = "W" if cite else "!"
                if etat == "!":
                    muets.append((nom, k))
                if etat in "!X":
                    print(f"  {etat} {k} = {val!r}" + (f" -> {h[8:]}" if etat == "X" else ""),
                          flush=True)
    print(f"\n{len(muets)} clé(s) sans effet ni message")
    par_cle = {}
    for nom, k in muets:
        par_cle.setdefault(k, []).append(nom)
    for k, v in par_cle.items():
        print(f"  {k:36s} {', '.join(v)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
