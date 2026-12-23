"""Tétraèdres : ordre des opérateurs, écoulement de Poiseuille plan, traînée de la sphère à
Re = 100, avec le gradient corrigé (auto) et celui de Green-Gauss (gauss). Chiffres de
docs/maillage_3d_gmsh.md, § 9.

Deux étapes, car microrans ne dépend pas de Gmsh :

    <python avec le module gmsh> tools/validation/tetraedres.py mailler <dossier>
    python tools/validation/tetraedres.py calculer <dossier> [ordre] [canal] [sphere]

Durée des calculs (1 cœur d'une machine virtuelle partagée, 23 décembre 2026) : ordre 11 s,
canal 22 min, sphère 15 min.
La variable MAX_CELLULES limite la taille des maillages calculés (défaut : 50 000).
"""
import os
import sys
import warnings
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
CUBE, CANAL, SPHERE = (5, 10, 20), (6, 12, 20), (0.09, 0.055, 0.035)


def mailler(out):
    import gmsh
    gmsh.initialize()
    opt, m = gmsh.option.setNumber, gmsh.model
    opt("General.Verbosity", 1)
    opt("Mesh.MshFileVersion", 4.1)

    def boite(name, L, h):
        """Pavé [0, L] ; frontières x0, x1, y0…"""
        gmsh.clear()
        b = m.occ.addBox(0, 0, 0, *L)
        m.occ.synchronize()
        for _, s in m.getEntities(2):
            c = m.occ.getCenterOfMass(2, s)
            k = next("xyz"[a] + str(j) for a in range(3) for j in (0, 1)
                     if abs(c[a] - j * L[a]) < 1e-9)
            m.addPhysicalGroup(2, [s], name=k)
        m.addPhysicalGroup(3, [b], name="fluide")
        opt("Mesh.MeshSizeMin", h)
        opt("Mesh.MeshSizeMax", h)
        m.mesh.generate(3)
        gmsh.write(str(out / f"{name}.msh"))

    for n in CUBE:
        boite(f"cube{n}", (1, 1, 1), 1 / n)
    for n in CANAL:
        boite(f"canal{n}", (2, 1, 0.5), 1 / n)
    # quart de sphère (diamètre 1) dans un pavé 24 × 8 × 8, sillage raffiné
    opt("Mesh.MeshSizeExtendFromBoundary", 0)
    opt("Mesh.MeshSizeFromPoints", 0)
    opt("Mesh.MeshSizeMin", 0)
    opt("Mesh.MeshSizeMax", 2.5)
    for h in SPHERE:
        gmsh.clear()
        m.occ.cut([(3, m.occ.addBox(-8, 0, 0, 24, 8, 8))], [(3, m.occ.addSphere(0, 0, 0, 0.5))])
        m.occ.synchronize()
        g = {}
        for _, s in m.getEntities(2):
            x, y, z = m.occ.getCenterOfMass(2, s)
            k = ("sphere" if x * x + y * y + z * z < 0.3 else "entree" if x < -7.99 else
                 "sortie" if x > 15.99 else "sym" if min(y, z) < 1e-9 else "loin")
            g.setdefault(k, []).append(s)
        for k, s in g.items():
            m.addPhysicalGroup(2, s, name=k)
        m.addPhysicalGroup(3, [t for _, t in m.getEntities(3)], name="fluide")
        f = m.mesh.field
        a, b, c = f.add("MathEval"), f.add("Box"), f.add("Min")
        f.setString(a, "F", f"{h}+0.13*Max(0,Sqrt(x*x+y*y+z*z)-0.5)")
        for k, v in dict(VIn=2.5 * h, VOut=2.5, XMin=0, XMax=4, YMin=0, YMax=0.8, ZMin=0,
                         ZMax=0.8, Thickness=6).items():
            f.setNumber(b, k, v)
        f.setNumbers(c, "FieldsList", [a, b])
        f.setAsBackgroundMesh(c)
        m.mesh.generate(3)
        m.mesh.optimize("Netgen")
        gmsh.write(str(out / f"sphere{h}.msh"))
    gmsh.finalize()


def lire(out, name):
    from microrans.mesh2d.io import read_mesh
    m = read_mesh(out / f"{name}.msh")
    return m if m.n_cells <= int(os.environ.get("MAX_CELLULES", 50_000)) else None


def ordre(out):
    sys.path.insert(0, str(REPO / "tests"))
    from test_gmsh3d import _errors
    for g in ("gauss", "auto"):
        for n in CUBE:
            m = lire(out, f"cube{n}")
            if m is not None:
                _, gr, lap = _errors(m, g)
                print(f"cube   {g:5s} {m.n_cells:6d} cellules : gradient {gr:.2e}, "
                      f"laplacien {lap:.2e}", flush=True)


def canal(out):
    import numpy as np

    from microrans.fv2d.solver import Settings, Solver2D
    w, s = {"type": "wall"}, {"type": "symmetry"}
    bc = {"x0": {"type": "inlet", "U": ["6*y*(1-y)", 0.0, 0.0]}, "x1": {"type": "outlet", "p": 0.0},
          "y0": w, "y1": w, "z0": s, "z1": s}
    for g, reynolds in (("auto", 10), ("auto", 100), ("auto", 1000), ("gauss", 100)):
        for n in CANAL:
            m = lire(out, f"canal{n}")
            if m is None:
                continue
            S = Solver2D(m, 1 / reynolds, bc, initial_U=(1.0, 0, 0),
                         settings=Settings(max_iter=800, tol=1e-5, gradient=g))
            ok = S.run_steady()
            C, V = m.cell_centers, m.cell_volumes
            ue = 6 * C[:, 1] * (1 - C[:, 1])
            e = np.sqrt(V @ np.sum((S.U - np.outer(ue, [1, 0, 0])) ** 2, axis=1) / (V @ ue ** 2))
            i = (C[:, 0] > 0.5) & (C[:, 0] < 1.5)
            dp = -np.polyfit(C[i, 0], S.p[i], 1)[0] * reynolds / 12 - 1
            print(f"canal  {g:5s} {m.n_cells:6d} cellules, Re = {reynolds} : erreur U {e:.2e}, "
                  f"dp/dx {100 * dp:+.1f} %, {S.iterations} it, convergé : {ok}", flush=True)


def sphere(out):
    from microrans.fv2d.case import run_case
    for g, sizes in (("auto", SPHERE), ("gauss", SPHERE[1:2])):
        for h in sizes:
            if lire(out, f"sphere{h}") is None:
                continue
            cfg = {"mesh": {"type": "file", "path": str(out / f"sphere{h}.msh")},
                   "physics": {"nu": 0.01, "reference_velocity": 1.0,
                               "reference_area": 0.19634954},
                   "initial": {"U": [1.0, 0.0, 0.0]},
                   "boundary": {"entree": {"type": "inlet", "U": [1.0, 0.0, 0.0]},
                                "sortie": {"type": "outlet"}, "loin": {"type": "symmetry"},
                                "sym": {"type": "symmetry"}, "sphere": {"type": "wall"}},
                   "solver": {"max_iter": 600, "tol": 1e-5, "gradient": g}}
            r = run_case(cfg, out_dir=out / f"sphere_{g}_{h}", verbose=False, plot=False)
            print(f"sphère {g:5s} {r['n_cells']:6d} cellules : C_d {r['sphere']['Cd']:.4f} "
                  f"(Fornberg 1988 : 1.085), {r['iterations']} it, convergé : {r['converged']}",
                  flush=True)


if __name__ == "__main__":
    if len(sys.argv) < 3 or sys.argv[1] not in ("mailler", "calculer"):
        sys.exit(__doc__)
    dossier = Path(sys.argv[2]).resolve()
    dossier.mkdir(parents=True, exist_ok=True)
    if sys.argv[1] == "mailler":
        mailler(dossier)
    else:
        sys.path.insert(0, str(REPO))
        warnings.simplefilter("ignore")
        for nom in sys.argv[3:] or ("ordre", "canal", "sphere"):
            {"ordre": ordre, "canal": canal, "sphere": sphere}[nom](dossier)
