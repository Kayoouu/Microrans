"""Campagne 22 : solutions manufacturées pour le solveur compressible (2D, Euler et laminaire).

Même principe que la campagne 21 : champs ρ, u, v, p choisis, source calculée avec sympy (sympy est
une dépendance de cette campagne seulement), erreur attendue d'ordre 2. Chaque cas exerce des
conditions aux limites différentes ; avec des parois, le frottement et le flux de chaleur affichés
sont comparés aux valeurs exactes (ordre 1 à 2).

  cas  euler_ouvert     champ lointain partout, M ≈ 0.5
       euler_supersonique  entrée et sortie supersoniques, M ≈ 2.5
       euler_glissement parois à glissement en bas et en haut
       paroi_T          enceinte fermée, parois mobiles (vitesse variable), T variable imposée, μ
                        constante ; sutherland : idem, loi de Sutherland
       paroi_adiabatique  idem, haut et bas adiabatiques

Pas de cas visqueux avec champ lointain : cette condition n'impose rien au cisaillement (elle
suppose les effets visqueux négligeables à la frontière), la solution choisie n'y est pas la seule.

    python tools/audit/c22_manufacturees_compressible.py [cas ...] [n=16,32,64]
           [maillage=rect,courbe,hasard,tri] [gradient=auto|gauss|corrected] [flux=roe|hllc]
           [limiteur=none|venkatakrishnan|barth_jespersen]
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
from c21_solutions_manufacturees import PI, X, Y, make_mesh  # noqa: E402

from microrans.fv2d.compressible import (CompressibleSettings, CompressibleSolver2D,  # noqa: E402
                                         Gas, make_state)

warnings.simplefilter("ignore")
GAMMA, PR, MU = sp.Rational(7, 5), sp.Rational(18, 25), sp.Rational(1, 50)
E = Y - sp.Rational(1, 2)                        # ordonnée de 0 à 1 (domaine : y de 0.5 à 1.5)
FAR = {"type": "farfield"}
CASES = {
    "euler_ouvert": {}, "euler_supersonique": {"mach": 2}, "euler_glissement": {"walls": "slip"},
    "paroi_T": {"visc": "constant", "walls": "T"}, "sutherland": {"visc": "sutherland",
                                                                 "walls": "T"},
    "paroi_adiabatique": {"visc": "constant", "walls": "q"},
}


def exact(o):
    """Champs exacts et sources des quatre équations (R = 1 : p = ρ T)."""
    walls, sup = o.get("walls"), o.get("mach") == 2
    p = 1 + sp.cos(PI * X + 0.3) * sp.sin(1.3 * PI * E + 0.2) / 10
    T = 1 + sp.sin(PI * X + 0.4) * (sp.cos(PI * E) if walls == "q" else sp.cos(1.2 * PI * E)) / 10
    u = (2.4 if sup else 0.5) + 0.15 * sp.sin(PI * X) * sp.cos(1.2 * PI * E + 0.3)
    v = (0.12 * sp.sin(PI * E) * sp.cos(0.9 * PI * X) if walls
         else (1.7 if sup else 0.1) + 0.12 * sp.sin(PI * E + 0.4) * sp.cos(0.9 * PI * X))
    if o.get("visc"):                                     # enceinte : u = 0 à gauche et à droite
        u, v = 0.4 * sp.sin(PI * X) * sp.cos(1.2 * PI * E + 0.3), 3 * v
    r = p / T
    cp = GAMMA / (GAMMA - 1)
    H = cp * T + (u * u + v * v) / 2
    F = [r * u, r * u * u + p, r * u * v, r * u * H]
    G = [r * v, r * u * v, r * v * v + p, r * v * H]
    visc = o.get("visc")
    tau, mu = None, 0
    if visc:
        mu = MU if visc == "constant" else MU * T ** sp.Rational(3, 2) * 1.4 / (T + 0.4)
        ux, uy, vx, vy = (sp.diff(a, b) for a in (u, v) for b in (X, Y))
        div = ux + vy
        txx, tyy, txy = (mu * (2 * ux - 2 * div / 3), mu * (2 * vy - 2 * div / 3), mu * (uy + vx))
        k = mu * cp / PR
        tau = txy, k * sp.diff(T, Y)
        F = [F[0], F[1] - txx, F[2] - txy, F[3] - u * txx - v * txy - k * sp.diff(T, X)]
        G = [G[0], G[1] - txy, G[2] - tyy, G[3] - u * txy - v * tyy - k * sp.diff(T, Y)]
    out = {"W": (r, u, v, p), "S": [sp.diff(f, X) + sp.diff(g, Y) for f, g in zip(F, G)]}
    if tau:
        out["tau"] = tau
    fun = {k: [sp.lambdify((X, Y), e, "numpy") for e in v] for k, v in out.items()}
    return {k: (lambda C, f=f: np.stack([np.broadcast_to(g(C[:, 0], C[:, 1]), (len(C),))
                                         for g in f])) for k, f in fun.items()}, (u, v, T)


class Forced(CompressibleSolver2D):
    """Le solveur, avec une source imposée par cellule."""
    source = 0.0

    def residual(self, *a, **k):
        return super().residual(*a, **k) - self.source


def solve(o, fun, sym, m, gradient="auto", flux="roe", limiter="none", tol=1e-9):
    C, Cf = m.cell_centers, m.face_centers[m.n_internal:]
    gas = Gas(gamma=float(GAMMA), R=1.0, Pr=float(PR), viscosity=o.get("visc", "inviscid"),
              mu=float(MU), T_ref=1.0, S=0.4)
    bc = {n: dict(FAR) for n in ("bas", "haut", "gauche", "droite")}
    if o.get("mach") == 2:
        bc = {"gauche": {"type": "supersonic_inlet"}, "bas": {"type": "supersonic_inlet"},
              "droite": {"type": "supersonic_outlet"}, "haut": {"type": "supersonic_outlet"}}
    for name, at in (("bas", (Y, 0.5)), ("haut", (Y, 1.5)), ("gauche", (X, 0)), ("droite", (X, 1))):
        if o.get("walls") == "slip" and at[0] is Y:
            bc[name] = {"type": "slip_wall"}
        elif o.get("visc"):
            uw, vw, Tw = (sp.sstr(sp.N(e.subs(*at))) for e in sym)
            bc[name] = {"type": "wall", "U": [uw, 0.0] if at[0] is Y else [0.0, vw], "T": Tw}
            if o["walls"] == "q" and at[0] is Y:
                del bc[name]["T"]
    st = CompressibleSettings(steady_scheme="implicit", gradient=gradient, flux=flux,
                              limiter=limiter, cfl=5.0, forces_check=0.0)
    s = Forced(m, gas, make_state(gas, mach=0.5, pressure=1.0, density=1.0), bc, st)
    s.bc_state[:] = fun["W"](Cf)
    s.source = fun["S"](C) * m.cell_volumes
    W0 = np.stack([np.full(m.n_cells, a) for a in fun["W"](C).mean(axis=1)])
    if o.get("visc"):       # enceinte : masse fixée par le départ, source de masse de somme nulle
        W0[0] = np.sum(fun["W"](C)[0] * m.cell_volumes) / m.cell_volumes.sum()
        W0[1:3] = 0.0
        s.source[0] -= s.source[0].sum() * m.cell_volumes / m.cell_volumes.sum()
    s.Q = s.conservative(W0)
    s.run_steady(max_iter=600, tol=tol)
    W, V = s.primitive(), m.cell_volumes / m.cell_volumes.sum()
    e = W - fun["W"](C)
    out = {k: float(np.sqrt(np.sum(V * d ** 2))) for k, d in zip(("ρ", "u", "v", "p"), e)}
    if o.get("walls") in ("T", "q"):
        tau, q = fun["tau"](Cf)
        sl = s.patch_slices["bas"]
        a = m.face_areas[m.n_internal:][sl] if hasattr(m, "face_areas") else s.magSb[sl]
        a = a / a.sum()
        out["τ"] = float(np.sqrt(np.sum(a * (np.abs(s.wall_shear("bas")[1]) - np.abs(tau[sl]))
                                        ** 2)))
        if o["walls"] == "T":
            out["q"] = float(np.sqrt(np.sum(a * (np.abs(s.wall_heat_flux("bas")[1])
                                                 - np.abs(q[sl])) ** 2)))
    return s.converged, s.iterations, out


def main():
    args = sys.argv[1:]

    def opt(key, default):
        return next((a.split("=", 1)[1] for a in args if a.startswith(key + "=")), default)
    ns = [int(k) for k in opt("n", "16,32,64").split(",")]
    kinds = opt("maillage", "rect,courbe,hasard,tri").split(",")
    kw = {"gradient": opt("gradient", "auto"), "flux": opt("flux", "roe"),
          "limiter": opt("limiteur", "none")}
    for name in [a for a in args if a in CASES] or list(CASES):
        fun, sym = exact(CASES[name])
        for kind in kinds:
            prev, pn = None, None
            for n in ns:
                try:
                    ok, it, e = solve(CASES[name], fun, sym, make_mesh(kind, n), **kw)
                except FloatingPointError as exc:
                    print(f"{name:18s} {kind:7s} n={n:4d} ERREUR {exc}")
                    break
                o = "" if prev is None else "  ordres " + " ".join(
                    f"{k} {np.log(prev[k] / e[k]) / np.log(n / pn):.2f}" for k in e)
                print(f"{name:18s} {kind:7s} n={n:4d} {'' if ok else 'NON CONV. '}it {it:4d}  "
                      + " ".join(f"{k} {v:.2e}" for k, v in e.items()) + o, flush=True)
                prev, pn = e, n


if __name__ == "__main__":
    main()
