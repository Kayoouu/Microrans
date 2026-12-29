"""Campagne 24 : solutions manufacturées avec modèle de turbulence (2D) et en 3D.

Turbulence : U, p et les variables du modèle (ν̃, k, ω, ε) sont choisis ; les sources qui en font une
solution exacte sont calculées ici, à partir des équations publiées (NASA TMR : SA-noft2, k-ω 2006,
SST 2003, Launder-Sharma), recodées indépendamment du solveur, dérivées par différences finies
d'ordre 8. Un terme faux ou oublié dans le solveur donne une erreur qui ne diminue pas.

  sa_paroi          paroi en y = 0 (U = 0, ν̃ = 0), valeurs imposées ailleurs
  ke_paroi          idem, k ∝ y² et ε̃ ∝ y à la paroi (C69)
  sa, kw, sst, ke   sans paroi, distance à la paroi d = y imposée (0.5 à 1.5)
  kw_lim, sst_lim   idem, limiteur de contrainte actif partout
  3d                laminaire + scalaire : hexaèdres réguliers et déplacés au hasard, prismes

    python tools/audit/c24_manufacturees_turbulence_3d.py [cas ...] [n=16,32,64]
           [maillage=rect,courbe,hasard,tri] [conv=linearUpwind]
"""
import sys
import warnings
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO), str(Path(__file__).resolve().parent)]
from c21_solutions_manufacturees import make_mesh  # noqa: E402

from microrans.fv2d import Settings, Solver2D  # noqa: E402
from microrans.fv2d.solver import Step2D  # noqa: E402

warnings.simplefilter("ignore")
H = 5e-4
W8 = {1: 4 / 5, 2: -1 / 5, 3: 4 / 105, 4: -1 / 280}


def d(f, axis):
    """Dérivée partielle d'une fonction de points (n, dim) : différences centrées d'ordre 8."""
    def g(q):
        e = np.zeros(q.shape[1])
        e[axis] = H
        return sum(w * (f(q + k * e) - f(q - k * e)) for k, w in W8.items()) / H
    return g


def flow_2d(wall):
    pi = np.pi
    if wall:                                      # ψ = y² (...) : U = 0 en y = 0
        def psi(q):
            x, y = q.T
            return y ** 2 * (0.6 + 0.12 * np.sin(pi * x) * np.cos(pi * y))

        def u(q):
            x, y = q.T
            s, c, z = np.sin(pi * x), np.cos(pi * y), np.sin(pi * y)
            return 2 * y * (0.6 + 0.12 * s * c) - 0.12 * pi * y ** 2 * s * z

        def v(q):
            x, y = q.T
            return -0.12 * pi * y ** 2 * np.cos(pi * x) * np.cos(pi * y)
        uv = ["2*y*(0.6+0.12*sin(pi*x)*cos(pi*y))-0.12*pi*y**2*sin(pi*x)*sin(pi*y)",
              "-0.12*pi*y**2*cos(pi*x)*cos(pi*y)"]
    else:
        def psi(q):
            x, y = q.T
            return y ** 2 / 2 + 0.15 * np.sin(pi * x) * np.cos(pi * y)

        def u(q):
            x, y = q.T
            return y - 0.15 * pi * np.sin(pi * x) * np.sin(pi * y)

        def v(q):
            x, y = q.T
            return -0.15 * pi * np.cos(pi * x) * np.cos(pi * y)
        uv = ["y-0.15*pi*sin(pi*x)*sin(pi*y)", "-0.15*pi*cos(pi*x)*cos(pi*y)"]
    return psi, u, v, uv


NU = 1e-3


def model_terms(name, wall):
    """Champs exacts, ν_t, et pour chaque variable (Γ, source nette) des équations publiées."""
    psi, u, v, uv = flow_2d(wall)
    ux, uy, vx, vy = d(u, 0), d(u, 1), d(v, 0), d(v, 1)

    def strain(q):
        return np.sqrt(2 * ux(q) ** 2 + 2 * vy(q) ** 2 + (uy(q) + vx(q)) ** 2)

    def rot(q):
        return np.abs(vx(q) - uy(q))

    def dot(a, b):
        return lambda q: d(a, 0)(q) * d(b, 0)(q) + d(a, 1)(q) * d(b, 1)(q)

    def wave(q, a):
        return 1 + a * np.sin(np.pi * q[:, 0]) * np.sin(np.pi * q[:, 1])
    base = name.split("_")[0]
    if base == "sa":
        cb1, cb2, sig, kap, cw2, cw3 = 0.1355, 0.622, 2 / 3, 0.41, 0.3, 2.0
        cw1 = cb1 / kap ** 2 + (1 + cb2) / sig

        def nt(q):
            return (10 if wall else 25) * NU * q[:, 1] * wave(q, 0.3)

        def fv1(q):
            c3 = (nt(q) / NU) ** 3
            return c3 / (c3 + 7.1 ** 3)

        def src(q):
            chi, y, om = nt(q) / NU, q[:, 1], rot(q)
            sbar = nt(q) / (kap * y) ** 2 * (1 - chi / (1 + chi * fv1(q)))
            assert np.all(sbar > -0.7 * om), "S̃ limité : choisir un autre champ"
            st = om + sbar
            r = np.minimum(nt(q) / (st * (kap * y) ** 2), 10)
            g = r + cw2 * (r ** 6 - r)
            fw = g * ((1 + cw3 ** 6) / (g ** 6 + cw3 ** 6)) ** (1 / 6)
            return (cb1 * st * nt(q) - cw1 * fw * (nt(q) / y) ** 2
                    + cb2 / sig * dot(nt, nt)(q))
        return (psi, u, v, uv), lambda q: nt(q) * fv1(q), {
            "nu_tilde": (nt, lambda q: (NU + nt(q)) / sig, src)}
    w0 = 2.5 if name.endswith("_lim") else 12.0

    def k(q):
        return 0.0125 * w0 * wave(q, 0.3)

    def w(q):
        return w0 * (1 + 0.15 * np.cos(np.pi * q[:, 0]) + 0.15 * np.sin(np.pi * q[:, 1]))
    if base == "kw":
        bs = 0.09

        def wt(q):
            return np.maximum(w(q), 7 / 8 * strain(q) / np.sqrt(bs))

        def nut(q):
            return k(q) / wt(q)

        def sw(q):
            c = dot(k, w)(q)
            return (0.52 * w(q) / k(q) * nut(q) * strain(q) ** 2 - 0.0708 * w(q) ** 2
                    + np.where(c > 0, c / 8, 0) / w(q))
        return (psi, u, v, uv), nut, {
            "k": (k, lambda q: NU + 0.6 * k(q) / w(q),
                  lambda q: nut(q) * strain(q) ** 2 - bs * k(q) * w(q)),
            "omega": (w, lambda q: NU + 0.5 * k(q) / w(q), sw)}
    if base == "sst":
        bs, a1 = 0.09, 0.31

        def f1(q):
            y = q[:, 1]
            cd = np.maximum(2 * 0.856 / w(q) * dot(k, w)(q), 1e-10)
            a = np.maximum(np.sqrt(k(q)) / (bs * w(q) * y), 500 * NU / (y ** 2 * w(q)))
            return np.tanh(np.minimum(a, 4 * 0.856 * k(q) / (cd * y ** 2)) ** 4)

        def nut(q):
            y = q[:, 1]
            a = np.maximum(2 * np.sqrt(k(q)) / (bs * w(q) * y), 500 * NU / (y ** 2 * w(q)))
            return a1 * k(q) / np.maximum(a1 * w(q), strain(q) * np.tanh(a ** 2))

        def mix(q, c1, c2):
            return f1(q) * c1 + (1 - f1(q)) * c2

        def sw(q):
            return (mix(q, 5 / 9, 0.44) * strain(q) ** 2 - mix(q, 0.075, 0.0828) * w(q) ** 2
                    + 2 * (1 - f1(q)) * 0.856 / w(q) * dot(k, w)(q))
        return (psi, u, v, uv), nut, {
            "k": (k, lambda q: NU + mix(q, 0.85, 1.0) * nut(q),
                  lambda q: np.minimum(nut(q) * strain(q) ** 2, 10 * bs * k(q) * w(q))
                  - bs * k(q) * w(q)),
            "omega": (w, lambda q: NU + mix(q, 0.5, 0.856) * nut(q), sw)}

    if wall:                                      # comportement de Launder-Sharma à la paroi : k ∝ y², ε̃ ∝ y
        def k(q):
            return 0.3 * q[:, 1] ** 2 * wave(q, 0.3)

    def eps(q):
        return 0.5 * q[:, 1] * (1 + 0.15 * np.cos(np.pi * q[:, 0])) if wall else 0.09 * k(q) * w(q)

    def ret(q):
        return k(q) ** 2 / (NU * eps(q))

    def nut(q):
        return 0.09 * np.exp(-3.4 / (1 + ret(q) / 50) ** 2) * k(q) ** 2 / eps(q)

    def rk(q):
        return np.sqrt(k(q))

    def se(q):
        dd = sum(d(g, a)(q) ** 2 for g in (ux, uy, vx, vy) for a in (0, 1))
        return (1.44 * eps(q) / k(q) * nut(q) * strain(q) ** 2
                - 1.92 * (1 - 0.3 * np.exp(-ret(q) ** 2)) * eps(q) ** 2 / k(q)
                + 2 * NU * nut(q) * dd)
    return (psi, u, v, uv), nut, {
        "k": (k, lambda q: NU + nut(q), lambda q: nut(q) * strain(q) ** 2 - eps(q)
              - 2 * NU * dot(rk, rk)(q)),
        "eps": (eps, lambda q: NU + nut(q) / 1.3, se)}


def turbulent(name, kind, n, conv):
    wall = name.endswith("_paroi")
    base = name.split("_")[0]
    (psi, u, v, uv), nut, eqs = model_terms(name, wall)
    m = make_mesh(kind, n, y0=0.0 if wall else 0.5)

    def p(q):
        return np.cos(np.pi * q[:, 0]) * np.sin(np.pi * q[:, 1])

    def tau(a, b):
        return lambda q: (NU + nut(q)) * (a(q) + b(q))
    ux, uy, vx, vy = d(u, 0), d(u, 1), d(v, 0), d(v, 1)

    def fx(q):
        return (u(q) * ux(q) + v(q) * uy(q) + d(p, 0)(q) - d(tau(ux, ux), 0)(q)
                - d(tau(uy, vx), 1)(q))

    def fy(q):
        return (u(q) * vx(q) + v(q) * vy(q) + d(p, 1)(q) - d(tau(uy, vx), 0)(q)
                - d(tau(vy, vy), 1)(q))
    spec = {"type": "inlet", "U": uv}
    bcs = {q.name: {"type": "wall"} if wall and q.name == "bas" else dict(spec)
           for q in m.patches}
    s = Solver2D(m, NU, bcs, model=base, reference_velocity=1.0, initial_U=(1.0, 0.0),
                 settings=Settings(algorithm="coupled", convection_turb=conv))
    C, ni = m.cell_centers, m.n_internal
    xf = m.face_centers
    if not wall:
        s.model.d = C[:, 1].copy()
    nodes = m.face_nodes[ni:]
    F = psi(m.points[nodes[:, 1]]) - psi(m.points[nodes[:, 0]])
    Sb = np.asarray(s.fvm.Sb)
    F = np.where(np.sum(s.U_fixed * Sb, axis=1) * F < 0, -F, F)
    s.U_fixed += Sb * ((F - np.sum(s.U_fixed * Sb, axis=1)) / np.sum(Sb * Sb, axis=1))[:, None]
    fc = np.column_stack([fx(C), fy(C)])
    ff = np.column_stack([fx(xf[:ni]), fy(xf[:ni])])
    s.cell_force = lambda face=False: ff if face else fc
    s._has_force = lambda: True
    src, former = {}, s.scalar_bc
    for var, (phi, gam, q) in eqs.items():
        def flux(a, phi=phi, gam=gam):
            return lambda x: gam(x) * d(phi, a)(x)
        src[var] = (u(C) * d(phi, 0)(C) + v(C) * d(phi, 1)(C) - d(flux(0), 0)(C)
                    - d(flux(1), 1)(C) - q(C))

    def scalar_bc(var):
        a, b, g, e = former(var)
        fx_ = np.asarray(s.kindT) == 0
        val = eqs[var][0](xf[ni:])[fx_]
        b[fx_], e[fx_] = val, val / np.asarray(s.fvm.dperp)[fx_]
        return a, b, g, e
    s.scalar_bc = scalar_bc
    solve = Step2D.solve

    def with_source(self, var, gamma, source, sink, model=None, **kw):
        f = src[var]
        return solve(self, var, gamma, source + np.maximum(f, 0),
                     sink + np.maximum(-f, 0) / np.maximum(s.state[var], 1e-12), model, **kw)
    Step2D.solve = with_source
    try:
        s.U = np.column_stack([u(C), v(C)])
        s.p = p(C)
        s.state = {var: e[0](C) for var, e in eqs.items()}
        s.F_i = s.face_flux(s.U)
        s.update_nut()
        s._started = True
        ok = s.run_steady(max_iter=1500, tol=1e-9)
    finally:
        Step2D.solve = solve
    V = np.asarray(s.fvm.V)

    def l2(e, ref=1.0):
        return float(np.sqrt(np.sum(V * e ** 2) / V.sum())) / ref
    dp = s.p - p(C)
    out = {"U": l2(np.hypot(s.U[:, 0] - u(C), s.U[:, 1] - v(C))),
           "p": l2(dp - np.sum(V * dp) / V.sum()), "ν_t": l2(s.nut - nut(C), l2(nut(C)))}
    for var, e in eqs.items():
        out[var] = l2(s.state[var] - e[0](C), l2(e[0](C)))
    return ok, s.iterations, out


def mesh_3d(kind, n):
    from microrans.mesh3d import Mesh3D, box_mesh, extrude
    if kind == "prismes":
        return extrude(make_mesh("tri", n, y0=0.0), 0.0, 1.0, n)
    m = box_mesh(0, 1, 0, 1, 0, 1, n, n, n)
    if kind == "hasard":
        P = m.points.copy()
        inside = np.all((P > 1e-9) & (P < 1 - 1e-9), axis=1)
        P[inside] += np.random.default_rng(1).uniform(-0.15, 0.15, (inside.sum(), 3)) / n
        m = Mesh3D(P, [c for _, c in m._cells], {q.name: m.patch_face_nodes(q.name)
                                                 for q in m.patches})
    return m


def laminar_3d(kind, n):
    pi, nu = np.pi, 0.05
    txt = ["1+0.5*sin(pi*y)*cos(pi*z)", "0.5*sin(pi*z)*cos(pi*x)", "0.5*sin(pi*x)*cos(pi*y)"]

    def comp(i):
        a, b = [(1, 2), (2, 0), (0, 1)][i]
        return lambda q: (i == 0) + 0.5 * np.sin(pi * q[:, a]) * np.cos(pi * q[:, b])
    U = [comp(i) for i in range(3)]

    def p(q):
        return np.cos(pi * q[:, 0]) * np.sin(pi * q[:, 1]) * np.cos(pi * q[:, 2])

    def c(q):
        return 1 + np.sin(pi * q[:, 0]) * np.sin(pi * (q[:, 1] - 0.25)) * np.cos(pi * q[:, 2])

    def lap(f):
        return lambda q: sum(d(d(f, a), a)(q) for a in range(3))

    def force(q):
        return np.column_stack([sum(U[a](q) * d(U[i], a)(q) for a in range(3)) + d(p, i)(q)
                                - nu * lap(U[i])(q) for i in range(3)])
    m = mesh_3d(kind, n)
    spec = {"type": "inlet", "U": txt, "scalars": {
        "c": "1+sin(pi*x)*sin(pi*(y-0.25))*cos(pi*z)"}}
    s = Solver2D(m, nu, {q.name: dict(spec) for q in m.patches}, reference_velocity=1.0,
                 initial_U=(1.0, 0.0, 0.0), settings=Settings(algorithm="SIMPLEC"),
                 scalars={"c": {"diffusivity": 1 / 30, "scheme": "kappa"}})
    C, ni = m.cell_centers, m.n_internal
    Sb = np.asarray(s.fvm.Sb)
    # bilan de masse nul : défaut de quadrature réparti sur les frontières
    s.U_fixed -= Sb * (np.sum(s.U_fixed * Sb) / np.sum(Sb * Sb))
    fc, ff = force(C), force(m.face_centers[:ni])
    s.cell_force = lambda face=False: ff if face else fc
    s._has_force = lambda: True
    s.scalar_source["c"] = sum(U[a](C) * d(c, a)(C) for a in range(3)) - lap(c)(C) / 30
    s.U, s.p = np.column_stack([U[a](C) for a in range(3)]), p(C)
    s.F_i = s.face_flux(s.U)
    s._started = True
    ok = s.run_steady(max_iter=1500, tol=1e-8)
    V = np.asarray(s.fvm.V)

    def l2(e):
        return float(np.sqrt(np.sum(V * e ** 2) / V.sum()))
    dp = s.p - p(C)
    return ok, s.iterations, {
        "U": l2(np.sqrt(sum((s.U[:, i] - U[i](C)) ** 2 for i in range(3)))),
        "p": l2(dp - np.sum(V * dp) / V.sum()), "c": l2(s.scalars["c"] - c(C))}


CASES = ("sa_paroi", "sa", "kw", "kw_lim", "sst", "sst_lim", "ke", "ke_paroi", "3d")


def main():
    args = sys.argv[1:]

    def opt(key, default):
        return next((a[len(key) + 1:] for a in args if a.startswith(key + "=")), default)
    conv = opt("conv", "linearUpwind")
    for name in [a for a in args if a in CASES] or CASES:
        three = name == "3d"
        kinds = opt("maillage", "rect,hasard,prismes" if three else "rect,courbe,hasard,tri")
        for kind in kinds.split(","):
            prev, pn = None, None
            for n in (int(k) for k in opt("n", "12,24" if three else "16,32,64").split(",")):
                try:
                    ok, it, e = laminar_3d(kind, n) if three else turbulent(name, kind, n, conv)
                except Exception as exc:                              # noqa: BLE001
                    print(f"{name:9s} {kind:7s} n={n:4d} ERREUR {type(exc).__name__} {exc}")
                    break
                o = "" if prev is None else "  ordres " + " ".join(
                    f"{k} {np.log(prev[k] / e[k]) / np.log(n / pn):.2f}" for k in e)
                print(f"{name:9s} {kind:7s} n={n:4d} {'' if ok else 'NON CONV. '}it {it:4d}  "
                      + " ".join(f"{k} {x:.2e}" for k, x in e.items()) + o, flush=True)
                prev, pn = e, n


if __name__ == "__main__":
    main()
