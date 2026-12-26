"""Tableaux de docs/repere_tournant.md : repère tournant contre solutions exactes et repère fixe.

    PYTHONPATH=. python tools/validation/repere_tournant.py [solide] [ekman] [couette] [cavite] [inertie] [disque]

Sans argument : tout (quelques minutes, 1 cœur). disque : le plus long."""
import sys
import time
import warnings

import numpy as np

from microrans.fv2d.solver import Settings, Solver2D
from microrans.mesh2d.builder import build_mesh

SIDES = (["left", "right"], ["bottom", "top"], ["back", "front"])


def solve(mesh, nu, b, tol=1e-9, it=4000, **k):
    settings = Settings(**{"tol": tol, "max_iter": it, **k.pop("settings", {})})
    dim = getattr(mesh, "dim", 2)
    s = Solver2D(mesh, nu, b, body_force=k.pop("force", (0.0,) * dim), initial_U=(0.0,) * dim,
                 settings=settings, **k)
    t0 = time.perf_counter()
    ok = s.run_steady()
    s.note = f"{'convergé' if ok else 'NON convergé'}, {s.iterations} it, {time.perf_counter() - t0:.0f} s"
    return s


def box(n, periodic=(), size=(1.0, 1.0, 1.0)):
    m = {"type": "box", "periodic": [SIDES[a] for a in periodic]}
    for c, k, h in zip("xyz", n, size):
        m.update({f"{c}0": 0.0, f"{c}1": h, f"n{c}": k})
    return build_mesh({"mesh": m})


def rect(n):
    return build_mesh({"mesh": {"type": "rectangle", "x0": 0.0, "x1": 1.0, "y0": 0.0, "y1": 1.0,
                                "nx": n, "ny": n}})


def solide():
    print("Rotation solide : boîte tournant avec le fluide (U relative = 0), puis fluide au repos dans le "
          "repère absolu (parois absolues, U relative = −Ω×r)")
    for mesh, om, tag in ((rect(16), 20.0, "2D 16²"), (box((8, 8, 8)), [1.0, 2.0, -1.0], "3D 8³")):
        names = [p.name for p in mesh.patches]
        c = [0.5, 0.3, 0.1][:getattr(mesh, "dim", 2)]
        s = solve(mesh, 0.05, {n: {"type": "wall"} for n in names}, it=20, rotation={"omega": om, "center": c},
                  reference_velocity=1.0)
        V = s.rot.frame_velocity(mesh.cell_centers)
        p = 0.5 * np.sum(V ** 2, axis=1)
        print(f"  {tag} Ω {om} : |U| max {np.abs(s.U).max():.0e}, p − ½|Ω×r|² : "
              f"{np.abs(s.static_p() - p).max() / p.max():.0e}")
    for n in (8, 16, 32):
        mesh = rect(n)
        s = solve(mesh, 0.05, {p.name: {"type": "wall", "frame": "absolute"} for p in mesh.patches},
                  rotation={"omega": 1.0, "center": [0.5, 0.3]}, reference_velocity=1.0)
        V = s.rot.frame_velocity(mesh.cell_centers)
        print(f"  2D {n}² Ω 1, parois absolues : écart U {np.abs(s.U + V).max() / np.abs(V).max():.2e} ({s.note})")


def ekman():
    print("Couche d'Ekman (paroi, symétrie à 6 δ, ν = Ω = G = 1) : erreur max de vitesse / G, frottement")
    q = np.sqrt(2j)
    old = None
    for n, axis in ((12, 2), (24, 2), (48, 2), (96, 2), (48, 0), (48, 1)):
        i, j = (axis + 1) % 3, (axis + 2) % 3
        size, h = [2, 2, 2], [1.0, 1.0, 1.0]
        size[axis], h[axis] = n, 6.0
        mesh = box(size, [a for a in range(3) if a != axis], h)
        lo, hi = SIDES[axis]
        s = solve(mesh, 1.0, {lo: {"type": "wall"}, hi: {"type": "symmetry"}}, tol=1e-8, it=3000,
                  settings={"pseudo_dt": 100.0}, rotation={"omega": list(np.eye(3)[axis])},
                  force=tuple(2.0 * np.eye(3)[j]), reference_velocity=1.0)
        W = 1.0 - np.cosh(q * (6.0 - mesh.cell_centers[:, axis])) / np.cosh(6.0 * q)
        e = np.abs(s.U[:, i] + 1j * s.U[:, j] - W).max()
        F = s.forces()[lo]["viscous"]
        f = (F[i] + 1j * F[j]) / (q * np.tanh(6.0 * q)) - 1.0
        o = f", ordre {np.log2(old / e):.2f}" if old and axis == 2 else ""
        old = e
        print(f"  axe {'xyz'[axis]}, {n} mailles : U {e:.2e}{o}, frottement {100 * abs(f):.3f} % ({s.note})")


def couette():
    print("Taylor-Couette : cylindre intérieur (r = 0.5) à Ω = 1, extérieur (r = 1) fixe, ν = 0.1")
    c = [0.3, -0.2]
    for n in (32, 64, 128):
        mesh = build_mesh({"mesh": {"type": "ogrid", "n_around": n, "n_radial": n // 4, "farfield_radius": 1.0,
                                    "first_height": 2.0 / n},
                           "bodies": [{"type": "circle", "center": c, "radius": 0.5, "name": "int"}]})
        ext = next(p.name for p in mesh.patches if p.name != "int")
        X = mesh.cell_centers - c
        r = np.hypot(*X.T)
        p = (r ** 2 / 2.0 - 2.0 * np.log(r) - 0.5 / r ** 2) / 9.0
        for tag, b, k in (
                ("fixe", {"int": {"type": "wall", "U": ["-(y + 0.2)", "x - 0.3"]}, ext: {"type": "wall"}}, {}),
                ("tournant", {"int": {"type": "wall"}, ext: {"type": "wall", "frame": "absolute"}},
                 {"rotation": {"omega": 1.0, "center": c}})):
            s = solve(mesh, 0.1, b, reference_velocity=0.5, **k)
            U = s.U + (s.rot.frame_velocity(mesh.cell_centers) if k else 0.0)
            d = s.static_p() - p
            d -= np.average(d, weights=mesh.cell_volumes)
            v = np.stack([-X[:, 1], X[:, 0]], axis=1) * ((1.0 / r ** 2 - 1.0) / 3.0)[:, None]
            print(f"  {n} × {n // 4}, repère {tag:8s} : U {np.abs(U - v).max() / 0.5:.2e}, p "
                  f"{np.abs(d).max() / np.ptp(p):.2e}, couple "
                  f"{100 * (s.moment('int', c) / (0.4 * np.pi / 3.0) - 1):+.2f} % ({s.note})")


def cavite():
    print("Cavité entraînée 2D, Re = 100, centre en son milieu : écart max de vitesse avec Ω = 0 (exact : 0)")
    for om in (1.0, 10.0, 100.0):
        out = []
        for n in (16, 32, 64):
            mesh = rect(n)
            b = {p.name: {"type": "wall", "U": [float(p.name == "top"), 0.0]} for p in mesh.patches}
            r, s = solve(mesh, 0.01, b), solve(mesh, 0.01, b, rotation={"omega": om, "center": [0.5, 0.5]})
            out.append(f"{n}² {np.abs(s.U - r.U).max():.1e} ({s.iterations} it)")
        print(f"  Ω = {om:g} : " + " ; ".join(out))


def inertie():
    print("Oscillation d'inertie, 3D périodique, axe (1, 2, 2)/3, t = 2 : erreur max pour 10, 20, 40 pas")
    w = np.array([1.0, 2.0, 2.0]) / 3.0
    u0 = np.cross(w, [1.0, 0.0, 0.0])
    u0 /= np.linalg.norm(u0)
    exact = u0 * np.cos(4.0) - np.cross(w, u0) * np.sin(4.0)
    for scheme in ("euler", "backward", "crankNicolson", "rk2", "rk3", "rk4", "ab2"):
        err = []
        for n in (10, 20, 40):
            s = Solver2D(box((3, 3, 3), (0, 1, 2)), 0.01, {}, body_force=(0.0,) * 3, initial_U=tuple(u0),
                         rotation={"omega": list(w)}, reference_velocity=1.0,
                         settings=Settings(time_scheme=scheme))
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                s.run_transient(2.0 / n, 2.0)
            err.append(np.abs(s.U - exact).max())
        print(f"  {scheme:14s} " + " ".join(f"{e:.1e}" for e in err)
              + f" ; ordre {np.log2(err[1] / err[2]):.2f}")


def disque():
    """Cylindre fermé (R = H = 1), disque z = 0 tournant à Ω = 1, Re = 100 : 3D contre 2D axisymétrique."""
    from scipy.interpolate import griddata
    g = [[[0.5, 0.5, 3.0], [0.5, 0.5, 1 / 3]], [[1, 1, 1 / 3]]]
    axi = build_mesh({"mesh": {"type": "rectangle", "x0": 0.0, "x1": 1.0, "y0": 0.0, "y1": 1.0, "nx": 64,
                               "ny": 64, "grading": g}})
    a = solve(axi, 0.01, {"left": {"type": "wall", "omega": 1.0}, "right": {"type": "wall"},
                          "top": {"type": "wall"}, "bottom": {"type": "axis"}}, tol=1e-8, axisymmetric=True,
              swirl=True, reference_velocity=1.0)
    print(f"Disque tournant dans un cylindre fermé, Re = 100. Axisymétrique 64² : {a.note}")
    for h, nz in ((0.12, 12), (0.08, 18)):
        mesh = build_mesh({"mesh": {"type": "unstructured", "h_max": h,
                                    "extrude": {"z0": 0.0, "z1": 1.0, "nz": nz, "grading": g[0]}},
                           "domain": {"type": "circle", "center": [0, 0], "radius": 1.0, "name": "cote"}})
        X = mesh.cell_centers
        r = np.hypot(X[:, 0], X[:, 1])
        ref = [griddata(axi.cell_centers, f, np.stack([X[:, 2], r], axis=1)) for f in (
            a.U[:, 0], a.U[:, 1], a.scalars["U_theta"], a.p)]
        ok = np.isfinite(ref[0]) & (r > 0.05)
        still, fixed = {"type": "wall"}, {"type": "wall", "frame": "absolute"}
        for tag, b, k in (("fixe", {"cote": still, "front": still, "back": {"type": "wall", "U": ["-y", "x", 0.0]}},
                           {}),
                          ("tournant", {"cote": fixed, "front": fixed, "back": still},
                           {"rotation": {"omega": [0.0, 0.0, 1.0]}})):
            s = solve(mesh, 0.01, b, tol=1e-7, reference_velocity=1.0, **k)
            U = s.U + (s.rot.frame_velocity(X) if k else 0.0)
            er = X[:, :2] / r[:, None]
            v = [U[:, 2], np.sum(U[:, :2] * er, axis=1), U[:, 1] * er[:, 0] - U[:, 0] * er[:, 1], s.static_p()]
            d = [(x - y)[ok] for x, y in zip(v, ref)]
            d[3] = d[3] - d[3].mean()
            sl = s.patch_slices["back"]
            F, xf = s.wall_traction(sl), mesh.face_centers[mesh.n_internal:][sl]
            print(f"  {mesh.n_cells} mailles, repère {tag:8s} : écart quadratique moyen u_z, u_r, u_θ, p : "
                  + ", ".join(f"{np.sqrt(np.mean(e ** 2)):.1e}" for e in d)
                  + f" ; couple du disque {np.sum(xf[:, 0] * F[:, 1] - xf[:, 1] * F[:, 0]):.5f} ({s.note})")
    print("  amplitudes (axisymétrique) u_z, u_r, p : " + ", ".join(
        f"{np.ptp(f[ok]):.3f}" for f in (ref[0], ref[1], ref[3])))


if __name__ == "__main__":
    warnings.simplefilter("ignore", UserWarning)
    for name in sys.argv[1:] or ("solide", "ekman", "couette", "cavite", "inertie", "disque"):
        globals()[name]()
