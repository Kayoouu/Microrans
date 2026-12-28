"""Recalcule les valeurs des tableaux du README (§ 5.5 et § 6) qui n'ont pas déjà leur script
(GCI : gci_maillage.py ; domaine et maillages du NACA : naca_domaine.py, naca_o_c.py ; de Vahl
Davis : vahl_davis.py ; tétraèdres : tetraedres.py ; ordres : tools/audit/c21, c23).

    python tools/validation/tableaux_readme.py <dossier> [groupe ...]

Groupes : ecoulements, plaques, axi, scalaires, transition, trois_d, polaire, algorithmes
(défaut : tous). Les cas simples sont ceux des tests (dossier tests/).
"""
import contextlib
import copy
import io
import sys
import time
import warnings
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO), str(REPO / "tests")]
warnings.simplefilter("ignore")

from microrans.cli import examples_dir  # noqa: E402
from microrans.fv2d import Settings, Solver2D  # noqa: E402
from microrans.fv2d.case import run_case  # noqa: E402
from microrans.mesh2d.builder import load_config  # noqa: E402

OUT = Path(sys.argv[1]).resolve()


def say(what, *values):
    print(f"{what:58s}", *values, flush=True)


def example(name, tag="", prep=None, **sections):
    """Exemple fourni, sections modifiées (puis prep(cas)) ; renvoie le résumé et la durée."""
    c = copy.deepcopy(load_config(examples_dir() / f"{name}.toml"))
    for sec, kv in sections.items():
        c.setdefault(sec, {}).update(kv)
    if prep is not None:
        prep(c)
    c["output"] = {**c.get("output", {}), "vtk": False, "checkpoint": False, "plots": False}
    t0 = time.perf_counter()
    with contextlib.redirect_stdout(io.StringIO()):
        s = run_case(c, out_dir=OUT / f"{name}{tag}", verbose=False, plot=False)
    s["duree"] = time.perf_counter() - t0
    return s


def wall_csv(name, patch):
    """Colonnes de paroi_<frontière>.csv d'un exemple déjà calculé."""
    f = next((OUT / name).glob(f"*{patch}*.csv"))
    d = np.genfromtxt(f, delimiter=",", names=True, comments=None)
    return d[np.argsort(d["x"])]


def orders(e):
    return " ".join(f"{o:.2f}" for o in np.log2(np.array(e[:-1]) / e[1:]))


def ecoulements():
    from test_fv2d import poiseuille_error
    from test_time_schemes import _tgv_exact, _tgv_solver
    e = [poiseuille_error(n) for n in (8, 16, 32)]
    say("Poiseuille périodique, erreurs 8/16/32", e, "ordres", orders(e))
    for sch in ("rk3", "backward", "crankNicolson"):
        s = _tgv_solver(32, time_scheme=sch)
        s.run_transient(0.08, 2.0)
        say(f"Taylor-Green advecté 32², {sch}",
            f"{np.max(np.abs(s.U - _tgv_exact(s.mesh.cell_centers, 2.0, 0.01))):.3e}")
    for a in (0.0, 30.0):
        s = example("cylindre_re20", f"_{a:g}", physics={"angle_of_attack": a})
        say(f"cylindre Re = 20, incidence {a:g}°", f"{s['cylinder']['Cd']:.5f}")
    from microrans.mesh2d import rectangle_mesh
    for nx, ny in ((50, 10), (100, 20)):
        m = rectangle_mesh(0, 5.0, 0, 1.0, nx, ny, names={"left": "i", "right": "o",
                                                          "bottom": "w", "top": "w"})
        s = Solver2D(m, 0.05, {"i": {"type": "pressure_inlet", "p0": 0.1},
                               "o": {"type": "outlet", "p": 0.0}, "w": {"type": "wall"}})
        s.run_steady(max_iter=3000, tol=1e-9)
        q = s.F_b[s.patch_slices["o"]].sum()
        say(f"pression totale {nx}×{ny}, Re faible", f"{100 * (q / (0.1 / (12 * .05 * 5)) - 1):+.2f} %")


def plaques():
    def cf(name, x0=0.97):
        d = wall_csv(name, "plate")
        k = next(c for c in d.dtype.names if c.lower().startswith("cf"))
        return float(np.interp(x0, d["x"], np.abs(d[k])))
    for model in ("sa", "sst"):
        s = example("plaque_plane_sa", f"_{model}", physics={"model": model})
        say(f"plaque résolue {model}, C_f(0.97)", f"{cf('plaque_plane_sa_' + model):.5f}",
            f"it {s['iterations']} {s['converged']}")
    for model in ("sa", "sst", "kw"):
        s = example("plaque_plane_loi_de_paroi", f"_{model}", physics={"model": model})
        say(f"plaque, lois de paroi {model}, C_f(0.97)",
            f"{cf('plaque_plane_loi_de_paroi_' + model):.5f}", f"it {s['iterations']} {s['converged']}")


def axi():
    from scipy.optimize import brentq
    from test_axisymmetric import _pipe
    from microrans.mesh2d.blocks import grading_for_first_cell
    e = []
    for ny in (8, 16, 32):
        m = _pipe(ny)
        s = Solver2D(m, 0.1, {"axis": {"type": "axis"}, "wall": {"type": "wall"}},
                     body_force=(1.0, 0.0), settings=Settings(relax_U=1.0), axisymmetric=True)
        s.run_steady(max_iter=300, tol=1e-11)
        ex = 2.5 * (1 - m.cell_centers[:, 1] ** 2)
        e.append(np.max(np.abs(s.U[:, 0] - ex)) / 2.5)
        q = 2 * np.pi * np.sum(s.U[:, 0] * s.fvm.V) / (np.pi / 0.8) - 1
        say(f"Hagen-Poiseuille {ny}", f"erreur {e[-1]:.2e}, débit {q:+.2e}")
    say("  ordres", orders(e))
    for n, f in ((32, 2), (64, 1), (128, 0.5), (192, 1 / 3)):
        c = load_config(examples_dir() / "sphere_re100_axisym.toml")["mesh"]
        for re in ((100, 20) if n == 64 else (100,)):
            s = example("sphere_re100_axisym", f"_{n}_{re}",
                        mesh={"n_around": round(c["n_around"] / f), "n_radial": round(
                            c["n_radial"] / f), "first_height": c["first_height"] * f},
                        physics={"reynolds": re})
            say(f"sphère Re = {re}, {s['n_cells']} cellules", f"C_d {s['sphere']['Cd']:.4f}",
                f"{s['converged']} {s['duree']:.1f} s")
    for ny in (12, 24, 48):
        m = _pipe(ny, 120, 10.0, 0.5, periodic=False)
        s = Solver2D(m, 0.02, {"inlet": {"type": "inlet", "U": ["2*(1-(y/0.5)**2)", 0.0],
                                         "T": 0.0}, "outlet": {"type": "outlet"},
                               "axis": {"type": "axis"}, "wall": {"type": "wall", "q": 1.0}},
                     energy={"Pr": 1.0}, axisymmetric=True, reference_velocity=1.0,
                     settings=Settings(relax_T=1.0))
        s.run_steady(max_iter=2000, tol=1e-8)
        C, V = m.cell_centers, s.fvm.V
        col = np.isclose(C[:, 0], C[np.argmin(np.abs(C[:, 0] - 8.0)), 0])
        Tb = np.sum(s.U[col, 0] * s.T[col] * V[col]) / np.sum(s.U[col, 0] * V[col])
        Tw, q = s.wall_heat_flux("wall")
        xf = m.face_centers[m.n_internal:][s.patch_slices["wall"]][:, 0]
        say(f"tuyau chauffé, N_r = {ny}", f"Nu {q.mean() / (0.02 * (np.interp(C[col, 0][0], xf, Tw) - Tb)):.4f}")
    for re_tau in (550.0, 2000.0):
        for model in ("sa", "sst", "kw", "ke"):
            ny = 48 if re_tau < 1000 else 64
            m = _pipe(ny, grading=1.0 / grading_for_first_cell(ny, 0.5 / re_tau))
            s = Solver2D(m, 1 / re_tau, {"axis": {"type": "axis"}, "wall": {"type": "wall"}},
                         model=model, body_force=(2.0, 0.0), initial_U=(15.0, 0.0),
                         reference_velocity=15.0, axisymmetric=True,
                         turbulence_inflow={"intensity": 0.05, "viscosity_ratio": 50.0})
            ok = s.run_steady(max_iter=6000, tol=1e-7)
            ub = np.sum(s.U[:, 0] * s.fvm.V) / np.sum(s.fvm.V)
            ref = brentq(lambda x: 1 / x - (2.0 * np.log10(2 * ub * re_tau * x) - 0.8), 1e-3, 1.0) ** 2
            say(f"tuyau Re_τ = {re_tau:g}, {model}", f"λ {100 * (8 / ub ** 2 / ref - 1):+.1f} %", ok)


def scalaires():
    from test_porous import channel_mesh
    from test_scalars_rheology import _channel_run
    from test_swirl import _couette, _disk_case
    for n in (0.5, 1.5):
        um = n / (n + 1) * 10.0 ** (1 / n)
        e = []
        for ny in (16, 32, 64):
            s, eta = _channel_run({"model": "power_law", "K": 0.1, "n": n}, ny, um)
            e.append(np.max(np.abs(s.U[:, 0] / um - 1 + eta ** ((n + 1) / n))))
        say(f"canal, loi puissance n = {n}", " ".join(f"{x:.2e}" for x in e), "ordres", orders(e))
    e = []
    for ny in (64, 128, 256):
        s, eta = _channel_run({"model": "bingham", "tau_y": 0.3, "K": 0.1, "nu_max": 100.0}, ny, 2.0)
        ex = np.where(eta < 0.3, 2.45, 5.0 * (1 - eta ** 2) - 3.0 * (1 - eta))
        e.append(np.max(np.abs(s.U[:, 0] - ex)) / 2.45)
    say("canal, Bingham 64/128/256", " ".join(f"{x:.2e}" for x in e), "ordres", orders(e))
    e = []
    for ny in (16, 32, 64):
        m = channel_mesh(1.0, 2.0, 2, ny)
        s = Solver2D(m, 0.1, {"bottom": {"type": "wall"}, "top": {"type": "wall"}},
                     body_force=(1.0, 0.0), reference_velocity=0.4, settings=Settings(relax_U=1.0),
                     porous=[{"region": "expression", "expression": "x > -1", "darcy": 25.0}])
        s.run_steady(max_iter=500, tol=1e-11)
        ex = 0.4 * (1 - np.cosh(5 * (m.cell_centers[:, 1] - 1)) / np.cosh(5))
        e.append(np.max(np.abs(s.U[:, 0] - ex)) / ex.max())
    say("Brinkman 16/32/64", " ".join(f"{x:.2e}" for x in e), "ordres", orders(e))
    T = -4 * np.pi * 0.5 * 4 / 3 * 0.2
    e = []
    for ny in (8, 16, 32):
        m = _couette(ny)
        s = Solver2D(m, 0.5, {"inner": {"type": "wall", "omega": 1.0}, "outer": {"type": "wall"}},
                     axisymmetric=True, swirl=True, reference_velocity=1.0)
        s.run_steady(max_iter=1500, tol=1e-9)
        r = m.cell_centers[:, 1]
        e.append(np.max(np.abs(s.scalars["U_theta"] - (-r / 3 + 4 / (3 * r)))))
        say(f"Taylor-Couette {ny}", f"u_θ {e[-1]:.2e}, couples {s.torque('inner') / T - 1:+.2e} "
            f"{-s.torque('outer') / T - 1:+.2e}")
    say("  ordres", orders(e))
    a = (1 - np.sqrt(0.5)) / 2
    for nx, ny in ((120, 60), (240, 120)):
        _, s = _disk_case(nx, ny, thrust_coefficient=0.5, mode="turbine")
        s.run_steady(max_iter=2000, tol=1e-7)
        d = s.disk_report()[0]
        say(f"disque actuateur {nx}×{ny}", f"U {100 * (d['U_disk'] / (1 - a) - 1):+.2f} %, P "
            f"{100 * (d['power'] / (2 * np.pi * a * (1 - a) ** 2) - 1):+.2f} %")
    for name in ("sang_carreau_artere", "melange_deux_courants", "filtre_poreux_conduite"):
        s = example(name)
        say(name, {k: v for k, v in s.items() if k in ("scalars", "porous", "iterations", "converged")})


def transition():
    ref = "plaque_plane_transition_t3a"

    def fine(c):
        for b in c["mesh"]["blocks"]:
            b["cells"] = [round(1.4 * b["cells"][0]), 114]
    for tag, U, tu, ratio, prep in (("T3A", 5.4, 0.037, 12.4, None), ("T3A-", 19.8, 0.00874, 8.72, None),
                                    ("T3B", 9.4, 0.065, 100.0, None), ("T3A fin", 5.4, 0.037, 12.4, fine),
                                    ("T3A- fin", 19.8, 0.00874, 8.72, fine)):
        s = example(ref, "_" + tag, prep, initial={"U": [U, 0.0]},
                    turbulence={"intensity": tu, "viscosity_ratio": ratio},
                    physics={"reference_velocity": U},
                    boundary={"inlet": {"type": "inlet", "U": [U, 0.0]}})
        d = wall_csv(f"{ref}_{tag}", "plate")
        k = next(c for c in d.dtype.names if c.lower().startswith("cf"))
        rex, c = U * d["x"] / 1.5e-5, np.abs(d[k])
        i = np.flatnonzero((rex > 3e4) & (d["x"] < 1.55))
        imax = i[np.argmax(np.where(rex[i] > 1e5, c[i], 0))]
        imin = i[np.argmin(np.where(i < imax, c[i], 9))]

        def at(f):
            v = c[imin] + f * (c[imax] - c[imin])
            return float(np.interp(v, c[imin:imax + 1], rex[imin:imax + 1]))
        lam = (rex > 3e4) & (rex < 0.95 * rex[imin])
        bl = c[lam] / (0.664 / np.sqrt(rex[lam]))
        say(tag, f"min {rex[imin]:.3e} ({c[imin]:.5f}) mi {at(.5):.3e} 90 % {at(.9):.3e} max "
            f"{rex[imax]:.3e} ({c[imax]:.5f}) C_f(1.495) {np.interp(1.495, d['x'], c):.5f} "
            f"Blasius {bl.min():.2f}-{bl.max():.2f} it {s['iterations']} {s['converged']} "
            f"{s['duree']:.0f} s")


def trois_d():
    from test_solver3d import _abc, _duct
    k = sum(np.tanh(n * np.pi / 2) / n ** 5 for n in range(1, 200, 2))
    um = 4 * 0.5 ** 4 / (3 * 0.01) * (1 - 192 / np.pi ** 5 * k)
    e = []
    for n in (8, 16, 32):
        s, err = _duct(n)
        e.append(err)
        q = np.sum(s.U[:, 0] * s.mesh.cell_volumes) / s.mesh.cell_volumes.sum() / um - 1
        say(f"conduite carrée {n}²", f"erreur {err:.3e}, débit {100 * q:+.3f} %")
    say("  ordres", orders(e))
    for n, sch in ((8, "backward"), (16, "backward"), (32, "backward"), (16, "rk3"),
                   (16, "crankNicolson")):
        say(f"ABC {n}³ {sch}", "U {:.3e} p {:.3e}".format(*_abc(n, sch)))


def polaire():
    al, cl, cd, cm = np.arange(-4, 15, 2), [], [], []
    for a in al:
        s = example("naca0012_polaire", f"_{a}", physics={"angle_of_attack": float(a)})
        f = s["airfoil"]
        cl.append(f["Cl"])
        cd.append(f["Cd"])
        cm.append(f.get("Cm", np.nan))
        say(f"NACA 0012 α = {a}", f"C_l {cl[-1]:.5f} C_d {cd[-1]:.5f} C_m {cm[-1]:.4f}",
            f"it {s['iterations']} {s['converged']}")
    say("pente -4..4", f"{np.polyfit(al[:5], cl[:5], 1)[0]:.4f} /°")


def algorithmes():
    for name in ("cavite_re100", "cylindre_re20", "sphere_re100_axisym", "tuyau_thermique",
                 "eolienne_disque_actuateur", "filtre_poreux_conduite", "melange_deux_courants",
                 "sang_carreau_artere", "tuyau_turbulent_sst", "naca0012_sa",
                 "plaque_plane_loi_de_paroi", "plaque_plane_sa", "plaque_plane_transition_t3a",
                 "convection_naturelle_ra1e5"):
        r = [example(name, "_" + a, solver={"algorithm": a}) for a in ("SIMPLEC", "coupled")]
        t = [s["wall_time_s"] for s in r]
        say(f"{name} ({r[0]['n_cells']})", " | ".join(
            f"{s['iterations']} it., {x:.1f} s{'' if s['converged'] else ' NON CONVERGÉ'}"
            for s, x in zip(r, t)), f"| ×{t[0] / t[1]:.1f}")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    groups = dict(ecoulements=ecoulements, plaques=plaques, axi=axi, scalaires=scalaires,
                  transition=transition, trois_d=trois_d, polaire=polaire, algorithmes=algorithmes)
    for g in sys.argv[2:] or groups:
        print(f"== {g}", flush=True)
        groups[g]()
