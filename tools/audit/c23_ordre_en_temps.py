"""Campagne 23 : ordre en temps de chaque schéma, champ par champ, physiques couplées.

Cavité fermée forcée par un tourbillon. État stationnaire à t = 0 (départ sans choc), puis force
modulée par 1 + (1 − cos 2πt)/2 jusqu'à t = 0.5, avec Δt, Δt/2, Δt/4, … sur le même maillage :
l'erreur d'espace s'élimine, l'écart entre deux pas de temps successifs donne l'ordre observé
(p = log2 des écarts successifs). Un terme pris à l'instant précédent (viscosité turbulente,
flottabilité, viscosité non newtonienne…) ramène un schéma d'ordre 2 à l'ordre 1 : c'est ce que la
campagne cherche.

    python tools/audit/c23_ordre_en_temps.py [cas ...] [schemas=backward,crankNicolson,euler,rk3]
           [pas=10,20,40,80] [maillage=rect|tri|...] [n=16] [n_outer=2] [cle=valeur de Settings]
"""
import ast
import sys
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from c21_solutions_manufacturees import make_mesh  # noqa: E402

from microrans.fv2d import Settings, Solver2D  # noqa: E402

warnings.simplefilter("ignore")
AXI = {"axisymmetric": True}
CASES = {
    "laminaire": {},
    "flottabilite": {"energy": {"Pr": 0.7, "beta": 1.0, "T_ref": 0.5, "gravity": (0.0, -1.0)}},
    "loi_puissance": {"viscosity": {"model": "power_law", "K": 0.01, "n": 0.6}},
    "poreux": {"porous": [{"x0": 0.3, "x1": 0.7, "y0": 0.8, "y1": 1.2, "darcy": 100.0,
                           "forchheimer": 5.0}]},
    "axi": dict(AXI), "rotation": {**AXI, "swirl": True},
    "sa": {"model": "sa", "nu": 1e-3}, "sst": {"model": "sst", "nu": 1e-3},
    "kw": {"model": "kw", "nu": 1e-3}, "ke": {"model": "ke", "nu": 1e-3},
}


def solver(name, m, **st):
    kw = dict(CASES[name])
    nu = kw.pop("nu", 0.01)
    lo = {"type": "wall", "scalars": {"c": 0.0}}
    hi = {"type": "wall", "scalars": {"c": 1.0}}
    if name == "flottabilite":                       # stratification stable
        lo["T"], hi["T"] = 0.0, 1.0
    side = {"type": "wall"}
    if name == "rotation":
        lo["omega"] = hi["omega"] = side["omega"] = 1.0
    s = Solver2D(m, nu, {"bas": lo, "haut": hi, "gauche": side, "droite": side},
                 reference_velocity=1.0, scalars={"c": {"diffusivity": 0.01, "initial": "y - 0.5"}},
                 settings=Settings(**st), **kw)
    base = s.cell_force

    def force(face=False):
        X = m.face_centers[:m.n_internal] if face else m.cell_centers
        x, e = X[:, 0], X[:, 1] - 0.5
        a = 2.0 + 0.5 * (1.0 - np.cos(2.0 * np.pi * getattr(s, "_t_eval", 0.0)))
        f = a * np.column_stack([np.sin(np.pi * x) ** 2 * np.sin(2 * np.pi * e),
                                 -np.sin(2 * np.pi * x) * np.sin(np.pi * e) ** 2])
        return f + (base(face) if s_has() else 0.0)
    s_has = s._has_force
    s.cell_force, s._has_force = force, lambda: True
    return s


def run(name, scheme, steps, kind, n, start, **st):
    s = solver(name, make_mesh(kind, n), time_scheme=scheme, **st)
    for k, v in start.items():
        setattr(s, k, {q: a.copy() for q, a in v.items()} if isinstance(v, dict) else v.copy())
    s.run_transient(0.5 / steps, 0.5)
    out = {"U": s.U, "p": s.p - np.average(s.p, weights=s.fvm.V), **s.state, **s.scalars}
    if s.energy is not None:
        out["T"] = s.T
    return {k: np.array(v) for k, v in out.items()}, np.asarray(s.fvm.V)


def main():
    args = sys.argv[1:]
    opt = dict(a.split("=", 1) for a in args if "=" in a)
    schemes = opt.pop("schemas", "backward,crankNicolson,euler").split(",")
    steps = [int(k) for k in opt.pop("pas", "10,20,40,80").split(",")]
    kind, n = opt.pop("maillage", "rect"), int(opt.pop("n", 16))
    st = {}
    for k, v in opt.items():
        try:
            st[k] = ast.literal_eval(v)
        except (ValueError, SyntaxError):
            st[k] = v
    for name in [a for a in args if a in CASES] or list(CASES):
        s0 = solver(name, make_mesh(kind, n))
        s0.run_steady(max_iter=3000, tol=1e-9)
        start = {k: getattr(s0, k) for k in ("U", "p", "F_i", "F_b", "state", "scalars", "nut")}
        if s0.energy is not None:
            start["T"] = s0.T
        print(f"{name} (départ : {'convergé' if s0.converged else 'NON convergé'}, "
              f"{s0.iterations} it., |U|max {np.abs(s0.U).max():.3g})", flush=True)
        for sch in schemes:
            try:
                sols = [run(name, sch, k, kind, n, start, **st) for k in steps]
            except Exception as exc:                                  # noqa: BLE001
                print(f"  {sch:14s} ERREUR {type(exc).__name__} {str(exc)[:150]}")
                continue
            V = sols[0][1]
            for f in sols[0][0]:
                d = []
                for (a, _), (b, _) in zip(sols, sols[1:]):
                    e = (a[f] - b[f]).reshape(len(V), -1)
                    ref = max(np.abs(b[f]).max(), 1e-300)
                    d.append(float(np.sqrt(np.sum(V[:, None] * e ** 2) / V.sum())) / ref)
                o = " ".join(f"{np.log2(p / q):5.2f}" if q > 0 else "  -  "
                             for p, q in zip(d, d[1:]))
                print(f"  {sch:14s} {f:9s} écarts " + " ".join(f"{q:.1e}" for q in d)
                      + f"   ordres {o}", flush=True)


if __name__ == "__main__":
    main()
