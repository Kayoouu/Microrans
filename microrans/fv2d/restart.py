"""Sauvegarde et reprise d'un calcul 2D ou 3D (fichier `checkpoint.npz`).

- Même maillage : reprise EXACTE (champs, flux aux faces, temps, niveaux de temps
  précédents pour BDF2 / AB2, historique des résidus ou des efforts) — comme les
  répertoires de temps d'OpenFOAM ou les fichiers .dat de Fluent.
- Maillage différent : les champs aux cellules sont interpolés (linéaire par triangulation
  des centres, plus proche voisin hors de l'enveloppe), les flux sont recalculés — comme
  `mapFields` (OpenFOAM) ou « Interpolate » (Fluent). Sert à démarrer un maillage fin depuis
  un calcul grossier, ou un autre modèle depuis une solution laminaire.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import numpy as np

FORMAT = 1


def _host(solver, a):
    return solver.backend.to_host(a)


def save_checkpoint(solver, path, history=None) -> Path:
    """Écrit l'état du solveur. Écriture atomique : un fichier plus ancien n'est jamais
    remplacé par un fichier incomplet (arrêt brutal pendant l'écriture)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    h = lambda a: _host(solver, a)                                        # noqa: E731
    # sauvegarde pendant un calcul stationnaire : iterations_total n'est mis à jour qu'à la
    # fin ; l'itération en cours est celle du dernier relevé (avant : compteur périmé, la
    # reprise après une coupure renumérotait depuis le début du calcul interrompu)
    iteration = getattr(solver, "iterations_total", 0)
    if solver.steady and solver.history:
        iteration = max(iteration, int(solver.history[-1]["iteration"]))
    data = {
        "format": np.array(FORMAT),
        "cell_centers": np.asarray(solver.mesh.cell_centers),
        "n_faces": np.array([solver.fvm.ni, solver.fvm.nb]),
        "U": h(solver.U), "p": h(solver.p), "F_i": h(solver.F_i), "F_b": h(solver.F_b),
        "time": np.array(solver.time), "dt": np.array(solver.dt),
        "iteration": np.array(iteration),
        "meta": np.array(json.dumps({
            "model": solver.model_name, "steady": bool(solver.steady),
            "time_scheme": solver.settings.time_scheme,
            "state": list(solver.state), "energy": solver.energy is not None,
            "history": history if history is not None else solver.history,
            # sous-relaxations baissées par _watch_cycle
            "relax": ([solver.relax_cuts, solver.settings.relax_U, solver.settings.relax_turb]
                      if solver.relax_cuts else None),
        }, default=float)),
    }
    for k, v in solver.state.items():
        data["state_" + k] = h(v)
    if solver.energy is not None:
        data["T"] = h(solver.T)
    for k, v in solver.scalars.items():
        data["scalar_" + k] = h(v)
    if not isinstance(solver.nu_lam, float):
        data["nu_lam"] = h(solver.nu_lam)
        data["nu_wall"], data["nu_face"] = h(solver.nu_wall), h(solver.nu_face)
        for k, (w, d) in solver.nu_relax.items():              # sous-relaxation locale de ν
            data["nu_relax_" + k], data["nu_delta_" + k] = h(w), h(d)
    hist = getattr(solver, "_hist", None) or {}
    if hist.get("steps"):
        data["hist_steps"] = np.array(hist["steps"])
    for lvl, U in enumerate(hist.get("U", [])[:2]):           # niveaux n et n-1 (BDF2)
        data[f"hist{lvl}_U"] = h(U)
        data[f"hist{lvl}_F"] = h(hist["F"][lvl])
        data[f"hist{lvl}_Fb"] = h(hist["Fb"][lvl])
        data[f"hist{lvl}_dt"] = np.array(hist["dt"][lvl])
        for k, v in hist["state"][lvl].items():
            data[f"hist{lvl}_state_{k}"] = h(v)
        if hist["T"][lvl] is not None:
            data[f"hist{lvl}_T"] = h(hist["T"][lvl])
        sc = hist.get("scalars") or []
        for k, v in (sc[lvl] if lvl < len(sc) else {}).items():
            data[f"hist{lvl}_scalar_{k}"] = h(v)
    if solver.far is not None:                                # champ lointain (C59)
        data["far_field"] = np.array([solver.far.circulation, solver.far.flow_rate])
    lin = getattr(solver, "_coupled_lin", None)               # couplé : matrice factorisée (C42)
    if lin:
        data["coupled_pivot"] = np.array(lin["pivot"])
        if lin["M"] is not None:
            data["coupled_data"] = lin["data"]
    if solver.steady and solver.force_history:                # garde-fou forces_check (C31)
        data["force_history"] = np.stack(solver.force_history)
    if getattr(solver, "averager", None) is not None:        # moyennes temporelles
        data.update(solver.averager.state())
    if hist.get("R"):                                         # AB2
        for k, r in zip(("histR", "histR_ci", "histR_cb"), hist["R"][0]):
            data[k] = h(r)
        data["histR_dt"] = np.array(hist["dt"][0])
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "wb") as fh:
        np.savez_compressed(fh, **data)
    os.replace(tmp, path)
    return path


def read_checkpoint(path) -> dict:
    with np.load(Path(path), allow_pickle=False) as z:
        d = {k: z[k] for k in z.files}
    if int(d.get("format", 0)) > FORMAT:
        raise ValueError(f"{path} : fichier de reprise d'une version plus récente de microrans.")
    d["meta"] = json.loads(str(d["meta"]))
    return d


def same_mesh(solver, d) -> bool:
    C = np.asarray(solver.mesh.cell_centers)
    return (d["cell_centers"].shape == C.shape
            and tuple(d["n_faces"]) == (solver.fvm.ni, solver.fvm.nb)
            and np.allclose(d["cell_centers"], C, rtol=0, atol=1e-9 * _size(C)))


def _size(C):
    return float(np.max(np.ptp(C, axis=0))) if len(C) else 1.0


def _interpolator(src, dst):
    """Interpolation linéaire (triangulation de Delaunay des centres source), plus proche
    voisin en dehors de l'enveloppe convexe ; renvoie f(valeurs) -> valeurs sur dst.

    Direction où les centres source n'ont qu'une valeur (3D extrudé sur une couche : niveau
    grossier du multigrille, maillage source d'une reprise) : écartée, interpolation dans
    le plan, champ constant selon elle. Avant : triangulation 3D de points coplanaires,
    erreur de Qhull (« initial simplex is flat », ~25 lignes en anglais, C23)."""
    from scipy.interpolate import LinearNDInterpolator
    from scipy.spatial import Delaunay, cKDTree

    src, dst = np.asarray(src, float), np.asarray(dst, float)
    if src.shape[1] == 3:
        ext = np.ptp(src, axis=0)
        keep = ext > 1e-9 * max(float(ext.max()), 1e-300)
        if not keep.all():
            src, dst = src[:, keep], dst[:, keep]
    c = src.mean(axis=0)                           # C35 : qhull perd des points loin de 0
    src, dst = src - c, dst - c
    tri = Delaunay(src)
    near = cKDTree(src).query(dst)[1]

    def f(v):
        out = LinearNDInterpolator(tri, v)(dst)
        bad = ~np.all(np.isfinite(out.reshape(len(dst), -1)), axis=1)
        out[bad] = v[near[bad]]
        return out
    return f


def load_checkpoint(solver, path, fields_only=False, shift_U=None) -> dict:
    """Initialise `solver` depuis un fichier de reprise ; renvoie un résumé de l'opération
    ({"mode": "exact" | "champs" | "interpolé", ...}).

    fields_only : seuls les champs aux cellules servent d'état initial (nouveau calcul :
    temps, historique et flux repartent de zéro) — continuation d'un balayage de paramètres,
    ou conditions aux limites modifiées. shift_U : vitesse uniforme ajoutée au champ lu
    (continuation en incidence : variation de U∞ entre deux points)."""
    d = read_checkpoint(path)
    meta = d["meta"]
    dim = solver.U.shape[1]
    if d["cell_centers"].shape[1] != dim:
        raise ValueError(f"{path} : reprise d'un calcul {d['cell_centers'].shape[1]}D sur un "
                         f"maillage {dim}D impossible (même dimension attendue).")
    xp = solver.xp
    A = solver.backend.asarray
    same = same_mesh(solver, d)
    exact = same and not fields_only
    # arrêt stationnaire : sans l'historique des efforts, fenêtre entière exigée (C31)
    solver.warm_start = not (exact and "force_history" in d)
    info = {"file": str(path),
            "mode": "exact" if exact else ("champs" if same else "interpolé"),
            "time": float(d["time"]), "iteration": int(d["iteration"]), "ignored": []}
    if same:
        conv = lambda v: v                                               # noqa: E731
    else:
        conv = _interpolator(d["cell_centers"], np.asarray(solver.mesh.cell_centers))
    U = conv(d["U"]).reshape(-1, dim).copy()
    if shift_U is not None:
        U += np.asarray(shift_U, float)
    solver.U = A(U)
    solver.p = A(conv(d["p"]).copy())
    for k in solver.state:
        if "state_" + k in d:
            v = conv(d["state_" + k])
            if k in ("k", "eps", "omega"):                # grandeurs positives
                v = np.maximum(v, 1e-12 * np.max(np.abs(v)) + 1e-300)
            solver.state[k] = A(v.copy())
        else:
            info["ignored"].append(k)           # autre modèle : valeur amont conservée
    if solver.energy is not None and "T" in d:
        solver.T = A(conv(d["T"]).copy())
    for k in solver.scalars:
        if "scalar_" + k in d:
            solver.scalars[k] = A(conv(d["scalar_" + k]).copy())
        else:
            info["ignored"].append(k)
    if solver.rheology is not None and "nu_lam" in d:
        solver.nu_lam, solver.nu_started = A(conv(d["nu_lam"]).copy()), True
        solver.nu_face = solver.fvm.interp(solver.nu_lam)     # autre maillage, ancien fichier
        if same:
            solver.nu_wall = A(d["nu_wall"].copy())
            if "nu_face" in d:
                solver.nu_face = A(d["nu_face"].copy())
            solver.nu_relax = {k: (A(d["nu_relax_" + k].copy()), A(d["nu_delta_" + k].copy()))
                               for k in ("cells", "faces", "walls") if "nu_relax_" + k in d}
    if solver.far is not None and "far_field" in d:
        solver.far.circulation, solver.far.flow_rate = map(float, d["far_field"])
    if exact:
        solver.F_i, solver.F_b = A(d["F_i"].copy()), A(d["F_b"].copy())
        if "coupled_pivot" in d:
            solver.coupled_restart = d.get("coupled_data"), bool(d["coupled_pivot"])
        solver.time, solver.dt = float(d["time"]), float(d["dt"])
        solver.iterations_total = int(d["iteration"])
        solver.history = list(meta.get("history") or []) if meta.get("steady") else []
        if meta.get("steady") and "force_history" in d:
            solver.force_history = list(d["force_history"])
        if meta.get("steady") and meta.get("relax"):
            solver.relax_cuts, a_U, a_turb = meta["relax"]
            if solver._auto_relax_U:
                solver.settings.relax_U = a_U
            if solver._auto_relax_turb:
                solver.settings.relax_turb = a_turb
        solver.series_restart = [] if meta.get("steady") else list(meta.get("history") or [])
        def empty():
            return {k: [] for k in ("U", "F", "Fb", "state", "dt", "R", "T", "scalars")}
        hist = empty()
        lvl = 0
        while f"hist{lvl}_U" in d:
            hist["U"].append(A(d[f"hist{lvl}_U"].copy()))
            hist["F"].append(A(d[f"hist{lvl}_F"].copy()))
            # absent d'une sauvegarde d'avant C54 : débits actuels
            hist["Fb"].append(A(d.get(f"hist{lvl}_Fb", d["F_b"]).copy()))
            hist["dt"].append(float(d[f"hist{lvl}_dt"]))
            hist["state"].append({k: A(d[f"hist{lvl}_state_{k}"].copy())
                                  for k in solver.state if f"hist{lvl}_state_{k}" in d})
            hist["T"].append(A(d[f"hist{lvl}_T"].copy()) if f"hist{lvl}_T" in d else None)
            hist["scalars"].append({k: A(d[f"hist{lvl}_scalar_{k}"].copy())
                                    for k in solver.scalars
                                    if f"hist{lvl}_scalar_{k}" in d})
            lvl += 1
        if any(len(s) != len(solver.state) for s in hist["state"]) or any(
                len(s) != len(solver.scalars) for s in hist["scalars"]):
            hist = empty()
        if "histR_ci" in d:                       # sauvegarde d'avant C54 : 1er pas Euler
            hist["R"] = [tuple(A(d[k].copy()) for k in ("histR", "histR_ci", "histR_cb"))]
            if not hist["dt"]:
                hist["dt"] = [float(d["histR_dt"])]
        if hist["U"]:                             # rang du pas (départ de Crank-Nicolson, C61)
            hist["steps"] = int(d.get("hist_steps", 3))
            hist["scheme"] = meta.get("time_scheme")
        # toujours transmis (même vide, schémas RK sans historique) : le pas adaptatif
        # reprend alors sa croissance lissée depuis le dernier Δt, comme sans arrêt
        solver._restart_hist = hist
        if "avg_weight" in d:
            solver._restart_avg = {k: v for k, v in d.items() if k.startswith("avg_")}
    else:
        # flux recalculés depuis la vitesse interpolée ; le 1er pas de pression les rend
        # conservatifs
        fvm = solver.fvm
        solver.F_i = solver.face_flux(solver.U)
        solver.F_b = xp.sum(solver.boundary_U(solver.U) * fvm.Sb, axis=1)
        if not same:
            solver.time = float(d["time"])
    solver.update_nut()
    solver._update_open_pressure()          # sortie p_mean, entrée p0 : profil de pression du calcul relu
    return info
