"""Tableaux de docs/compressible.md qui ne sortent pas de microrans.fv2d.compressible_validation :
NACA 0012 en fluide parfait (O et C, M = 0.8 et 0.5), faibles Mach, champ lointain, corps épais.

    PYTHONPATH=. python tools/validation/compressible_tableaux.py [m08] [m05] [faible_mach] [domaine] [epais]

Le plus long : m08, dont les deux maillages de 384 (plus de 10 min chacun, 1 cœur)."""
import sys
import tempfile
import time
import warnings
from pathlib import Path

import numpy as np

import microrans
from microrans import tomlio
from microrans.fv2d.case import run_case
from microrans.fv2d.compressible_case import build_compressible_solver

EX = Path(microrans.__file__).parent / "examples"
CIRCLE = {"type": "circle", "center": [0.0, 0.0], "radius": 0.5, "name": "corps"}
NACA = {"type": "naca", "code": "0012", "chord": 1.0, "name": "corps"}


def show(tag, cfg):
    t0 = time.perf_counter()
    with tempfile.TemporaryDirectory() as d:
        try:
            s = run_case(cfg, out_dir=d, verbose=False, plot=False)
        except FloatingPointError as e:
            return print(f"{tag:46s} échec : {str(e)[:70]}", flush=True)
    f = s.get("corps") or s["airfoil"]
    print(f"{tag:46s} C_l {f['Cl']:8.5f}  C_d {f['Cd']:8.5f}  {s.get('iterations')} it, "
          f"convergé {s.get('converged')}, {time.perf_counter() - t0:.0f} s", flush=True)


def euler(kind, n, mach, **solver):
    """Exemple compressible_naca0012_transsonique, autre maillage, autre Mach."""
    c = tomlio.loads((EX / "compressible_naca0012_transsonique.toml").read_text(encoding="utf-8"))
    c["mesh"].update(type=kind, n_around=n, n_radial=n // 3, first_height=2e-3 * 192 / n)
    if kind == "cgrid":
        c["mesh"]["n_wake"] = n // 3
    c["flow"]["mach"] = mach
    c["solver"].pop("monitor_tol")
    c["solver"].update({"max_iter": 4000, "tol": 1e-7, **solver})
    c["output"] = {"vtk": False, "checkpoint": False, "forces": ["airfoil"]}
    return c


def viscous(body, n, reynolds, alpha, mach=None, radius=40.0, **solver):
    """O de n × 2n/3 mailles ; mach = None : solveur incompressible."""
    c = {"mesh": {"type": "ogrid", "n_around": n, "n_radial": 2 * n // 3, "farfield_radius": radius,
                  "first_height": (0.96 if body is CIRCLE else 0.192) / n},
         "bodies": [body], "output": {"vtk": False, "checkpoint": False, "forces": ["corps"]}}
    if mach is None:
        c.update(physics={"reynolds": reynolds, "reference_velocity": 1.0, "reference_length": 1.0,
                          "model": "laminar", "angle_of_attack": alpha},
                 initial={"U": [1.0, 0.0]}, solver={"max_iter": 2000, "tol": 1e-7},
                 boundary={"corps": {"type": "wall"},
                           "farfield": {"type": "farfield", "U": [1.0, 0.0]}})
        return c
    c.update(physics={"compressible": True, "reference_length": 1.0, "angle_of_attack": alpha},
             flow={"mach": mach, "pressure": 101325.0, "temperature": 288.15,
                   "viscosity": "constant", "reynolds": reynolds, "prandtl": 0.72},
             boundary={"corps": {"type": "wall"}, "farfield": {"type": "farfield"}},
             solver={"mode": "steady", "steady_scheme": "implicit", "cfl": 5.0, "cfl_max": 1000.0,
                     "max_iter": 3000, "tol": 1e-7, **solver})
    return c


def m08():
    for kind in ("ogrid", "cgrid"):
        for n in (96, 192, 384):
            show(f"M 0.8, {kind} {n} × {n // 3}", euler(kind, n, 0.8))


def m05():
    for kind, n in (("ogrid", 96), ("ogrid", 192), ("cgrid", 96), ("cgrid", 192)):
        show(f"M 0.5, {kind} {n} × {n // 3}, K 0.3", euler(kind, n, 0.5))
    for n in (96, 192):
        show(f"M 0.5, ogrid {n}, K 0.05", euler("ogrid", n, 0.5, venkat_k=0.05))
        show(f"M 0.5, ogrid {n}, sans limiteur", euler("ogrid", n, 0.5, limiter="none"))


def faible_mach():
    for low in (False, True):
        for mach in (0.5, 0.3, 0.2, 0.1, 0.05):
            show(f"fluide parfait, O 96 × 32, M {mach}, low_mach {low}",
                 euler("ogrid", 96, mach, low_mach=low))
    for n in (48, 96):
        for body, re, al, name in ((NACA, 1000.0, 4.0, "NACA Re 1000 4°"),
                                   (CIRCLE, 20.0, 0.0, "cylindre Re 20")):
            show(f"{name}, {n}, incompressible", viscous(body, n, re, al))
            for low in (False, True):
                for mach in (0.3, 0.1, 0.05):
                    show(f"{name}, {n}, M {mach}, low_mach {low}",
                         viscous(body, n, re, al, mach, low_mach=low))


def domaine():
    for mach in (None, 0.1, 0.4):
        for radius in (20.0, 40.0, 80.0):
            c = viscous(CIRCLE, 64, 20.0, 0.0, mach, radius)
            c["mesh"]["n_radial"] = {20.0: 38, 40.0: 42, 80.0: 46}[radius]
            show(f"cylindre Re 20, M {mach}, R {radius:g}", c)


def epais(n=64):
    """Cylindre complet en fluide parfait : pression d'arrêt (Rayleigh) et distance du choc."""
    g = 1.4
    for mach in (2.0, 3.0, 6.0):
        ray = ((g + 1) ** 2 * mach ** 2 / (4 * g * mach ** 2 - 2 * (g - 1))) ** (g / (g - 1)) * (
            1 - g + 2 * g * mach ** 2) / (g + 1)
        jump = 1 + 2 * g / (g + 1) * (mach ** 2 - 1)
        for flux in ("roe", "hllc"):
            s = build_compressible_solver({
                "mesh": {"type": "ogrid", "n_around": n, "n_radial": n // 2, "farfield_radius": 6.0,
                         "first_height": 1.28 / n}, "bodies": [CIRCLE],
                "physics": {"compressible": True, "reference_length": 1.0},
                "flow": {"mach": mach, "pressure": 101325.0, "temperature": 288.15,
                         "viscosity": "inviscid"},
                "boundary": {"corps": {"type": "slip_wall"}, "farfield": {"type": "farfield"}},
                "solver": {"mode": "steady", "flux": flux, "steady_scheme": "implicit", "cfl": 2.0,
                           "cfl_max": 50.0, "max_iter": 2000, "tol": 1e-6}}, ".")
            try:
                ok = s.run_steady()
            except FloatingPointError as e:
                print(f"M {mach} {flux} échec : {str(e)[:70]}", flush=True)
                continue
            x, p = s.mesh.cell_centers, s.primitive()[3] / s.fs.p
            front = (x[:, 0] < 0) & (np.abs(x[:, 1]) < 1.05 * np.pi / n * np.abs(x[:, 0]))
            o = np.argsort(x[front, 0])
            xs, ps = x[front, 0][o], p[front][o]
            i = int(np.argmax(ps > 0.5 * (1 + jump)))
            shock = np.interp(0.5 * (1 + jump), ps[i - 1:i + 1], xs[i - 1:i + 1])
            F = sum(f["total"] for f in s.forces().values()) / (0.5 * s.fs.rho * s.fs.speed ** 2)
            print(f"M {mach} {flux:5s} p d'arrêt {s.boundary_p()[s.is_wall].max() / s.fs.p:7.3f} "
                  f"(exact {ray:7.3f})  choc à {-2 * shock - 1:.3f} R (Billig "
                  f"{0.386 * np.exp(4.67 / mach ** 2):.3f})  C_d {F[0]:.4f}  C_l {F[1]:+.1e}  "
                  f"{s.iterations} it, convergé {ok}", flush=True)


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    for name in sys.argv[1:] or ["m08", "m05", "faible_mach", "domaine", "epais"]:
        print(f"# {name}", flush=True)
        globals()[name]()
