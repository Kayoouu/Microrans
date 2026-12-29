"""Campagne 26 (C71) : gradient de vitesse d'ordre 1 au bord et sur triangles, et ce qu'il change.

    python tools/audit/c26_gradient_triangles.py gradient
        ordre du gradient de vitesse et de S² (production de k = ν_t S²) sur le champ exact de c24, mailles de bord
        et intérieures, quatre maillages de 16² à 128² ;
    python tools/audit/c26_gradient_triangles.py canal [Re_τ, défaut 395] [modèles sa,kw,sst] [niveaux 0,1,2] [facteur_x 1]
        demi-canal établi (paroi, symétrie, périodique) en rectangles, triangles (rectangles coupés en deux, allongés de
        20 fois à la paroi, 5 fois avec facteur_x = 4) et hybride (triangles au-dessus de y⁺ = 30) : vitesse débitante, avec
        S du solveur puis S tiré d'un gradient d'ordre 2 partout (moindres carrés quadratiques sur deux couronnes).
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import scipy.sparse as sp

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO), str(Path(__file__).resolve().parent)]
from c24_manufacturees_turbulence_3d import d, make_mesh, model_terms  # noqa: E402

from microrans.fv2d.solver import FlowField2D, Settings, Solver2D  # noqa: E402
from microrans.mesh2d import Mesh2D  # noqa: E402
from microrans.mesh2d.blocks import grading_distribution, grading_for_first_cell  # noqa: E402


def quadratic_gradient(m, wall):
    """(Gx, Gy) sur (valeurs des mailles, valeurs des faces frontières) ; wall : faces frontières utilisées."""
    ni, nc = m.n_internal, m.n_cells
    P, N, C = m.owner[:ni], m.neighbour, m.cell_centers
    to = C[N] - np.broadcast_to(m.shift, (ni, 2)) - C[P]
    adj, bnd = [[] for _ in range(nc)], [[] for _ in range(nc)]
    for f in range(ni):
        adj[P[f]].append((N[f], to[f]))
        adj[N[f]].append((P[f], -to[f]))
    for b, c in enumerate(m.owner[ni:]):
        if wall[b]:
            bnd[c].append((nc + b, m.face_centers[ni + b] - C[c]))
    rows, cols, gx, gy = [], [], [], []
    for c in range(nc):
        pts = {(j, *np.round(v, 12)): v for j, v in bnd[c] + adj[c]}
        for j, v in adj[c]:
            for k, w in bnd[j] + adj[j]:
                if np.hypot(*(v + w)) > 1e-13:
                    pts.setdefault((k, *np.round(v + w, 12)), v + w)
        v = np.array(list(pts.values()))
        size = np.abs(v).max(axis=0)
        x, y = (v / size).T
        w = 1.0 / np.hypot(x, y)
        g = (np.linalg.pinv(np.column_stack([x, y, x * x, x * y, y * y]) * w[:, None], rcond=1e-8) * w)[:2] / size[:, None]
        rows += [c] * (len(v) + 1)
        cols += [k[0] for k in pts] + [c]
        gx += [*g[0], -g[0].sum()]
        gy += [*g[1], -g[1].sum()]
    return [sp.csr_matrix((g, (rows, cols)), (nc, nc + len(wall))) for g in (gx, gy)]


def second_order_strain(s):
    """Production et ν_t du solveur s calculés avec le gradient quadratique ; le reste est inchangé."""
    G = quadratic_gradient(s.mesh, np.asarray(s.kindU) == 0)

    def flow():
        Ub = s.boundary_U(s.U)
        return FlowField2D(s, s.U, np.stack([np.column_stack([g @ np.r_[s.U[:, c], Ub[:, c]] for g in G])
                                             for c in range(2)], axis=1))
    s.flow = flow


def gradient():
    for wall in (False, True):
        (_, u, v, uv), _, _ = model_terms("sa_paroi" if wall else "kw", wall)
        for kind in ("rect", "courbe", "hasard", "tri"):
            last = None
            for n in (16, 32, 64, 128):
                m = make_mesh(kind, n, y0=0.0 if wall else 0.5)
                s = Solver2D(m, 1e-3, {q.name: {"type": "wall"} if wall and q.name == "bas" else {"type": "inlet", "U": uv}
                                       for q in m.patches}, model="sa", reference_velocity=1.0, initial_U=(1.0, 0.0))
                C, V = m.cell_centers, np.asarray(s.fvm.V)
                s.U = np.column_stack([u(C), v(C)])
                exact = np.stack([np.column_stack([d(q, 0)(C), d(q, 1)(C)]) for q in (u, v)], axis=1)
                S2 = 0.5 * ((exact + exact.swapaxes(1, 2)) ** 2).sum((1, 2))
                e = [((s.grad_U(s.U) - exact) ** 2).sum((1, 2)), (s.flow().strain ** 2 - S2) ** 2]
                edge = np.zeros(m.n_cells, bool)
                edge[m.owner[m.n_internal:]] = True
                err = np.array([np.sqrt((V * a)[k].sum() / (V * b)[k].sum()) for a, b in zip(
                    e, ((exact ** 2).sum((1, 2)), S2 ** 2)) for k in (edge, ~edge)])
                print(f"{'paroi' if wall else 'sans paroi':10} {kind:7} {n:4}² erreur L2 : ∇U bord, intérieur ; S² bord, "
                      "intérieur " + " ".join(f"{x:.2e}" for x in err) + ("" if last is None else "  ordres " + " ".join(
                          f"{x:.2f}" for x in np.log2(last / err))), flush=True)
                last = err


def channel_mesh(kind, level, re, fx):
    ny, y1, nx = ((16, 1.0, 4), (24, 0.7, 6), (36, 0.45, 10), (54, 0.3, 16))[level]
    y = grading_distribution(ny, grading_for_first_cell(ny, 2 * y1 / re))
    X, Y = np.meshgrid(np.linspace(0, 0.4, nx * fx + 1), y, indexing="ij")
    k, cells = np.arange(X.size).reshape(X.shape), []
    for i in range(nx * fx):
        for j in range(ny):
            a, b, c, e = k[i, j], k[i + 1, j], k[i + 1, j + 1], k[i, j + 1]
            if kind == "quad" or (kind == "hyb" and 0.5 * (y[j] + y[j + 1]) * re < 30):
                cells.append([a, b, c, e])
            else:
                cells += [[a, b, c], [a, c, e]] if (i + j) % 2 == 0 else [[a, b, e], [b, c, e]]
    sides = {"wall": (k[:-1, 0], k[1:, 0]), "sym": (k[:-1, -1], k[1:, -1]), "in": (k[0, :-1], k[0, 1:]),
             "out": (k[-1, :-1], k[-1, 1:])}
    return Mesh2D(np.column_stack([X.ravel(), Y.ravel()]), cells, {n: np.column_stack(p) for n, p in sides.items()},
                  {"wall": "wall", "sym": "symmetry"}, periodic=[("in", "out")])


def channel(re=395.0, models="sa,kw,sst", levels="0,1,2", fx=1):
    for model in models.split(","):
        for level in map(int, levels.split(",")):
            for kind in ("quad", "tri", "hyb"):
                m = channel_mesh(kind, level, re, fx)
                for order2 in (False, True):
                    s = Solver2D(m, 1 / re, {"wall": {"type": "wall"}, "sym": {"type": "symmetry"}}, model=model,
                                 body_force=(1.0, 0.0), reference_velocity=17.0, initial_U=(17.0, 0.0),
                                 settings=Settings(max_iter=1500, tol=1e-6))
                    if order2:
                        second_order_strain(s)
                    ok, V = s.run_steady(), np.asarray(s.fvm.V)
                    print(f"{model:4} {kind:4} niveau {level} {m.n_cells:5} mailles, S {'ordre 2' if order2 else 'solveur'} : "
                          f"U_b⁺ {V @ s.U[:, 0] / V.sum():.3f}, convergé {ok}, {s.iterations} it.", flush=True)


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    if sys.argv[1:2] == ["canal"]:
        a = sys.argv[2:]
        channel(*[f(x) for f, x in zip((float, str, str, int), a)])
    else:
        gradient()
