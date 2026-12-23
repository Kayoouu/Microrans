"""Campagne 21 : solutions manufacturées, une par physique, sur quatre familles de maillage.

Un champ analytique (U, p, u_θ, scalaire) est choisi ; la force et la source qui en font une
solution exacte sont calculées avec sympy (dépendance de cette campagne seulement) et données au
solveur. L'erreur doit décroître à l'ordre attendu : vitesse et scalaire 2, pression 1 à 2 (la
condition ∂p/∂n = f·n aux frontières est d'ordre 1). Un terme manquant dans une équation donne une
erreur qui ne décroît pas : c'est ce que la campagne cherche.

  physiques  plan, loi puissance, poreux, axisymétrique, axi + loi puissance, rotation propre
             (newtonien, loi puissance), scalaire dans chaque cas
  maillages  rect (régulier), courbe (lignes sinueuses), hasard (sommets déplacés au hasard),
             tri (triangles issus de « hasard »)

    python tools/audit/c21_solutions_manufacturees.py [physique ...] [n=16,32,64] [SIMPLEC]
           [maillage=rect,courbe,hasard,tri] [gradient=auto|gauss|corrected]
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import sympy as sp

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from microrans.fv2d import Settings, Solver2D  # noqa: E402
from microrans.mesh2d import Mesh2D  # noqa: E402

warnings.simplefilter("ignore")
X, Y = sp.symbols("x y", real=True)
PI = sp.pi


def make_mesh(kind, n, seed=1, y0=0.5):
    xi, et = np.meshgrid(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1), indexing="ij")
    x, y = xi.copy(), et.copy()
    if kind == "courbe":
        d = 0.06 * np.sin(2 * np.pi * xi) * np.sin(2 * np.pi * et)
        x, y = xi + d, et - d
    elif kind in ("hasard", "tri"):
        r = np.random.default_rng(seed).uniform(-0.2, 0.2, (2, n + 1, n + 1)) / n
        r[:, [0, -1], :] = 0.0
        r[:, :, [0, -1]] = 0.0
        x, y = xi + r[0], et + r[1]
    P = np.column_stack([x.ravel(), y.ravel() + y0])
    k = np.arange((n + 1) ** 2).reshape(n + 1, n + 1)
    q = np.stack([k[:-1, :-1], k[1:, :-1], k[1:, 1:], k[:-1, 1:]], axis=-1)
    if kind == "tri":
        i, j = np.indices((n, n))
        alt = ((i + j) % 2 == 0)[..., None]
        t1 = np.where(alt, q[..., [0, 1, 2]], q[..., [0, 1, 3]])
        t2 = np.where(alt, q[..., [0, 2, 3]], q[..., [1, 2, 3]])
        cells = np.concatenate([t1.reshape(-1, 3), t2.reshape(-1, 3)])
    else:
        cells = q.reshape(-1, 4)
    e = {"bas": np.column_stack([k[:-1, 0], k[1:, 0]]),
         "haut": np.column_stack([k[:-1, -1], k[1:, -1]]),
         "gauche": np.column_stack([k[0, :-1], k[0, 1:]]),
         "droite": np.column_stack([k[-1, :-1], k[-1, 1:]])}
    return Mesh2D(P, cells, e, {m: "patch" for m in e})


NU = sp.Rational(1, 20)
CASES = {
    "plan": {}, "loi_puissance": {"n": sp.Rational(1, 2)}, "poreux": {"d": 40, "f": 6},
    "axi": {"axi": True}, "axi_loi_puissance": {"axi": True, "n": sp.Rational(1, 2)},
    "swirl": {"axi": True, "swirl": True},
    "swirl_loi_puissance": {"axi": True, "swirl": True, "n": sp.Rational(3, 2)},
}


def exact(opt):
    axi, sw = opt.get("axi", False), opt.get("swirl", False)
    wave = sp.sin(PI * X) * sp.cos(PI * Y)
    if axi:
        psi = Y ** 2 / 2 + Y ** 3 / 3 + Y * wave / 10
        u, v = sp.diff(psi, Y) / Y, -sp.diff(psi, X) / Y
    else:
        psi = Y ** 2 + sp.Rational(3, 20) * wave
        u, v = sp.diff(psi, Y), -sp.diff(psi, X)
    w = Y + sp.Rational(1, 2) * sp.sin(PI * Y) * sp.cos(PI * X) if sw else sp.Integer(0)
    p = sp.cos(PI * X) * sp.sin(PI * Y)
    c = 1 + sp.sin(PI * X) * sp.sin(PI * (Y - sp.Rational(1, 4)))
    r = Y if axi else sp.Integer(1)
    ux, uy, vx, vy = (sp.diff(f, z) for f in (u, v) for z in (X, Y))
    g2 = 2 * (ux ** 2 + vy ** 2) + (uy + vx) ** 2
    if axi:
        g2 += 2 * (v / Y) ** 2 + sp.diff(w, X) ** 2 + (sp.diff(w, Y) - w / Y) ** 2
    nu = NU * g2 ** ((opt["n"] - 1) / 2) if "n" in opt else NU
    fx = (u * ux + v * uy + sp.diff(p, X) - sp.diff(2 * nu * ux, X)
          - sp.diff(r * nu * (uy + vx), Y) / r)
    fy = (u * vx + v * vy + sp.diff(p, Y) - sp.diff(nu * (uy + vx), X)
          - sp.diff(r * 2 * nu * vy, Y) / r)
    fw = sp.Integer(0)
    if axi:
        fy += 2 * nu * v / Y ** 2 - w ** 2 / Y
        fw = (u * sp.diff(w, X) + v * sp.diff(w, Y) + v * w / Y - sp.diff(nu * sp.diff(w, X), X)
              - sp.diff(Y ** 2 * nu * (sp.diff(w, Y) - w / Y), Y) / Y ** 2)
    if "d" in opt:
        k = NU * opt["d"] + sp.Rational(opt["f"], 2) * sp.sqrt(u ** 2 + v ** 2)
        fx, fy = fx + k * u, fy + k * v
    D = sp.Rational(1, 30)
    fc = u * sp.diff(c, X) + v * sp.diff(c, Y) - D * (
        sp.diff(c, X, 2) + sp.diff(r * sp.diff(c, Y), Y) / r)
    sym = {"psi": psi, "u": u, "v": v, "w": w, "p": p, "c": c, "fx": fx, "fy": fy, "fw": fw,
           "fc": fc}
    fun = {}
    for name, e in sym.items():
        f = sp.lambdify((X, Y), e, "numpy", cse=True)
        fun[name] = lambda q, f=f: np.broadcast_to(np.asarray(f(q[:, 0], q[:, 1]), float),
                                                   (len(q),)).copy()
    return fun, sym


def solve(opt, fun, sym, m, algorithm, gradient="auto"):
    txt = {k: str(sp.N(sym[k], 17)).replace("**", "**") for k in ("u", "v", "w", "c")}
    spec = {"type": "inlet", "U": [txt["u"], txt["v"]], "scalars": {"c": txt["c"]}}
    kw = {}
    if opt.get("swirl"):
        spec["U_theta"] = txt["w"]
        kw["swirl"] = True
    if "n" in opt:
        kw["viscosity"] = {"model": "power_law", "K": float(NU), "n": float(opt["n"])}
    if "d" in opt:
        kw["porous"] = [{"x0": -1, "x1": 2, "y0": -1, "y1": 3, "darcy": float(opt["d"]),
                         "forchheimer": float(opt["f"])}]
    s = Solver2D(m, float(NU), {q.name: dict(spec) for q in m.patches}, reference_velocity=1.0,
                 axisymmetric=bool(opt.get("axi")), initial_U=(1.0, 0.0),
                 scalars={"c": {"diffusivity": 1 / 30, "scheme": "linearUpwind"}},
                 settings=Settings(algorithm=algorithm, gradient=gradient), **kw)
    C = m.cell_centers
    ni = m.n_internal
    # débit exact de chaque face frontière : U·S = ψ(b) − ψ(a), bilan nul au bit près
    nodes = m.face_nodes[ni:]
    F = fun["psi"](m.points[nodes[:, 1]]) - fun["psi"](m.points[nodes[:, 0]])
    Sb = np.asarray(s.fvm.Sb)
    F = np.where(np.sum(s.U_fixed * Sb, axis=1) * F < 0, -F, F)
    mag = np.sum(Sb * Sb, axis=1)
    s.U_fixed += Sb * ((F - np.sum(s.U_fixed * Sb, axis=1)) / mag)[:, None]
    fc = np.column_stack([fun["fx"](C), fun["fy"](C)])
    ff = np.column_stack([fun["fx"](m.face_centers[:ni]), fun["fy"](m.face_centers[:ni])])
    s.cell_force = lambda face=False: ff if face else fc
    s._has_force = lambda: True
    s.scalar_source["c"] = fun["fc"](C)
    if opt.get("swirl"):
        s.disks = {"ftheta": fun["fw"](C), "fx": np.zeros(m.n_cells)}
    ok = s.run_steady(max_iter=2000, tol=1e-9)
    V = np.asarray(s.fvm.V)
    L2 = lambda e: float(np.sqrt(np.sum(V * e ** 2) / V.sum()))     # noqa: E731
    out = {"U": L2(np.hypot(s.U[:, 0] - fun["u"](C), s.U[:, 1] - fun["v"](C)))}
    dp = s.p - fun["p"](C)
    out["p"] = L2(dp - np.sum(V * dp) / V.sum())
    if opt.get("swirl"):
        out["u_θ"] = L2(s.scalars["U_theta"] - fun["w"](C))
    out["c"] = L2(s.scalars["c"] - fun["c"](C))
    return ok, s.iterations, out


def main():
    args = sys.argv[1:]
    ns = next(([int(k) for k in a[2:].split(",")] for a in args if a.startswith("n=")),
              [16, 32, 64])
    alg = "SIMPLEC" if "SIMPLEC" in args else "coupled"
    grad = next((a[9:] for a in args if a.startswith("gradient=")), "auto")
    kinds = next((a[9:].split(",") for a in args if a.startswith("maillage=")),
                 ["rect", "courbe", "hasard", "tri"])
    names = [a for a in args if a in CASES] or list(CASES)
    for name in names:
        fun, sym = exact(CASES[name])
        for kind in kinds:
            prev, pn = None, None
            for n in ns:
                try:
                    ok, it, e = solve(CASES[name], fun, sym, make_mesh(kind, n), alg, grad)
                except Exception as exc:                              # noqa: BLE001
                    print(f"{name:20s} {kind:7s} n={n:4d} ERREUR {type(exc).__name__} {exc}")
                    break
                o = "" if prev is None else "  ordres " + " ".join(
                    f"{k} {np.log(prev[k] / e[k]) / np.log(n / pn):.2f}" for k in e)
                print(f"{name:20s} {kind:7s} n={n:4d} {'' if ok else 'NON CONV. '}it {it:4d}  "
                      + " ".join(f"{k} {v:.2e}" for k, v in e.items()) + o, flush=True)
                prev, pn = e, n


if __name__ == "__main__":
    main()
