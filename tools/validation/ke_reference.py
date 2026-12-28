"""k-ε de Launder-Sharma, canal plan et tuyau établis : solution exacte des équations du modèle, puis
écart de microrans (1D, et 2D plan ou axisymétrique) quand on raffine. Chiffres du README, § 6 et § 8 point 5.

    python tools/validation/ke_reference.py exact [Re_τ …]        U_b, frottement, comportement à la paroi
    python tools/validation/ke_reference.py ecarts [Re_τ …]       2D : 48 (64) mailles dans le rayon, ×2, ×4, ×8
    python tools/validation/ke_reference.py un_d [Re_τ …]         solveur 1D
    python tools/validation/ke_reference.py profil [mailles]      NACA 0012 : une solution par départ

La solution exacte est écrite à part de microrans : équations différentielles du modèle (Launder et Sharma,
1974), collocation d'ordre 4 (`scipy.integrate.solve_bvp`, tolérance 1e-6) entre
y⁺ = 0.001 et l'axe ; longueurs en h ou R, vitesses en u_τ, ν = 1/Re_τ.
Inconnues : s = √k et son flux, ε̃ et son flux, U, débit ; à la paroi s ∝ y et ε̃ ∝ y.

exact et un_d prennent quelques secondes, ecarts quelques minutes par Re_τ."""
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import brentq

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

C_MU, C1, C2, S_K, S_E = 0.09, 1.44, 1.92, 1.0, 1.3


def nu_t(nu, s, e):
    """(ν_t, Re_t, dν_t/dRe_t)"""
    rt = s ** 4 / (nu * e)
    f = np.exp(-3.4 / (1 + rt / 50) ** 2)
    return C_MU * nu * f * rt, rt, C_MU * nu * (f + rt * f * 6.8 / 50 / (1 + rt / 50) ** 3)


def exact(re_tau, n, start, tol=1e-6, y0=1e-3):
    """Solution du modèle, divergence r⁻ⁿ d(rⁿ·)/dr (n = 0 : canal ; 1 : tuyau) : (fonction y ↦ (√k, ε̃, U),
    vitesse débitante). start : (y, √k, ε̃, U) de départ."""
    nu = 1.0 / re_tau
    shift, ya, yb = 5.0 * nu, y0 * nu, 1.0 - 1e-5          # variable x = ln(y + shift)

    def slopes(s, js, e, je, r):
        nt, rt, dnt = nu_t(nu, s, e)
        return js / (r ** n * (nu + nt / S_K)), je / (r ** n * (nu + nt / S_E)), nt, rt, dnt

    def rhs(x, v):
        y = np.exp(x) - shift
        r = 1.0 - y
        s, js, e, je, _, _ = np.maximum(v, [[1e-12], [-np.inf], [1e-12], [-np.inf], [0.0], [0.0]])
        ds, de, nt, rt, dnt = slopes(s, js, e, je, r)
        dU = r / (nu + nt)                                  # contrainte totale (ν + ν_t) U' = 1 − y
        d2U = -1.0 / (nu + nt) - r * dnt * rt * (4 * ds / s - de / e) / (nu + nt) ** 2
        f2 = 1 - 0.3 * np.exp(-np.minimum(rt ** 2, 700.0))
        prod = nt * dU ** 2
        # k = s² : l'équation de k divisée par 2s ; D = 2ν s'² s'y élimine, il reste ν_t s'²/(σ_k s)
        qs = (prod - e) / (2 * s) + nt / S_K * ds ** 2 / s
        qe = C1 * prod * e / s ** 2 - C2 * f2 * e ** 2 / s ** 2 + 2 * nu * nt * d2U ** 2
        return np.vstack([ds, -r ** n * qs, de, -r ** n * qe, dU, v[4] * r ** n]) * (y + shift)

    def bc(a, b):
        r = 1.0 - ya
        ds, de, *_ = slopes(a[0], a[1], a[2], a[3], r)
        d2s = a[2] / (2 * nu * a[0]) + n * ds / r
        return np.array([a[0] - ya * ds + 0.5 * d2s * ya ** 2, a[2] - ya * de, a[4] - ya / nu, a[5], b[1], b[3]])

    x = np.linspace(np.log(ya + shift), np.log(yb + shift), 600)
    y = np.exp(x) - shift
    r = 1.0 - y
    s, e, U = (np.interp(y, np.r_[0, start[0], 1], np.r_[0, q, q[-1]]) for q in start[1:])
    nt = nu_t(nu, s, e)[0]
    q = np.r_[0, np.cumsum(0.5 * (U[1:] * r[1:] ** n + U[:-1] * r[:-1] ** n) * np.diff(y))]
    guess = np.vstack([s, r ** n * (nu + nt / S_K) * np.gradient(s, y), e,
                       r ** n * (nu + nt / S_E) * np.gradient(e, y), U, q])
    for step in (1e-3, tol):                                # grossier d'abord : départ sûr
        sol = solve_bvp(rhs, bc, x, guess, tol=step, max_nodes=50000)
        if sol.status != 0:
            raise RuntimeError(f"Re_τ = {re_tau:g} : {sol.message}")
        x, guess = sol.x, sol.y
    return lambda z: sol.sol(np.log(np.asarray(z) + shift))[[0, 2, 4]], (n + 1) * sol.y[5, -1]


def reference(re_tau, pipe=True):
    """`exact` de proche en proche : canal à Re_τ = 395 (solveur 1D), puis Re_τ par paliers de 1.3, puis
    n = 1 pour le tuyau. Le dernier calcul, seul rendu, ne dépend pas du départ."""
    from microrans.cases import run_rans_channel
    r = run_rans_channel("ke", re_tau=395.0, n_cells=192, y1_plus=0.2).solution
    i = slice(1, r.grid.n // 2)
    v, old = (r.grid.y[i], np.sqrt(r.state["k"][i]), r.state["eps"][i], r.U[i]), 395.0
    steps = max(1, int(np.ceil(abs(np.log(re_tau / old)) / np.log(1.3))))
    path = [(old * (re_tau / old) ** (m / steps), 0.0) for m in range(steps + 1)]
    path += [(re_tau, 1.0)] if pipe else []
    for re, n in path:
        # départ : profil précédent comprimé vers la paroi dans le rapport des Re_τ, inchangé sur l'axe
        shrink = old / re + (1 - old / re) * v[0]
        f, ub = exact(re, n, (v[0] * shrink, v[1], v[2] / shrink, v[3]))
        y, old = np.r_[np.geomspace(1e-3 / re, 0.1, 400), np.linspace(0.1, 0.99999, 401)[1:]], re
        v = (y, *f(y))
    return f, ub


def friction_gap(ub, re_tau):
    """Écart (%) de λ à la loi de Prandtl des tuyaux lisses, au même nombre de Reynolds."""
    lam = brentq(lambda x: 1 / x - (2.0 * np.log10(2 * ub * re_tau * x) - 0.8), 1e-3, 1.0) ** 2
    return 100 * (8 / ub ** 2 / lam - 1)


def pipe_2d(re_tau, n, first, model="ke", pipe=True, tol=1e-8, max_iter=30000):
    """Tuyau ou demi-canal périodique, n mailles dans le rayon, 1re maille de hauteur `first` (unités de paroi)."""
    from microrans.fv2d import Settings, Solver2D
    from microrans.mesh2d import rectangle_mesh
    from microrans.mesh2d.blocks import grading_for_first_cell
    m = rectangle_mesh(0, 1, 0, 1, 2, n, grading=(1.0, 1.0 / grading_for_first_cell(n, first / re_tau)),
                       names={"left": "inlet", "right": "outlet", "bottom": "axis", "top": "wall"},
                       types={"top": "wall"}, periodic=[("inlet", "outlet")])
    s = Solver2D(m, 1 / re_tau, {"axis": {"type": "axis" if pipe else "symmetry"}, "wall": {"type": "wall"}},
                 model=model, body_force=(1.0 + pipe, 0.0), initial_U=(15.0, 0.0), reference_velocity=15.0,
                 axisymmetric=pipe, turbulence_inflow={"intensity": 0.05, "viscosity_ratio": 50.0},
                 settings=Settings())
    ok = s.run_steady(max_iter=max_iter, tol=tol)
    return s, float(np.sum(s.U[:, 0] * s.fvm.V) / np.sum(s.fvm.V)), ok


def airfoil(n, off):
    """Exemple naca0012_sa en k-ε, n mailles autour du profil ; départ habituel (SST), puis turbulence ramenée
    à celle de l'amont pour x < off cordes. Rend (C_d, itérations, convergé, x où C_f saute sur chaque face)."""
    import warnings

    from microrans.cli import examples_dir
    from microrans.fv2d.case import build_solver
    from microrans.mesh2d.builder import load_config
    c = load_config(examples_dir() / "naca0012_sa.toml")
    c["mesh"].update(n_around=n, n_radial=n // 2, first_height=2e-5 * 128 / n)
    c["physics"]["model"] = "ke"
    c["solver"].pop("monitor_tol", None)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        s = build_solver(c, examples_dir(), verbose=False)
    start = s.start_from_sst

    def extinguished(*args, **kw):
        start(*args, **kw)
        if off == 0.0:
            return
        for k, v in s.model.freestream_values(s.U_ref).items():
            s.state[k][s.mesh.cell_centers[:, 0] < off] = v
        s.update_nut()
    s.start_from_sst = extinguished
    ok = s.run_steady(max_iter=1500, tol=1e-6)
    sl = s.patch_slices["airfoil"]
    xy = s.mesh.face_centers[s.mesh.n_internal:][sl]
    te = xy[np.argmax(xy[:, 0])]
    cf, jumps = np.abs(s.wall_shear("airfoil")[1]), []
    for sign in (1, -1):
        j = np.where((np.sign(te[0] * xy[:, 1] - te[1] * xy[:, 0]) == sign) & (xy[:, 0] > 0.01) & (xy[:, 0] < 0.9))[0]
        j = j[np.argsort(xy[j, 0])]
        jumps.append(xy[j[np.argmax(cf[j][1:] / cf[j][:-1]) + 1], 0])
    return 2 * s.forces(["airfoil"])["airfoil"]["total"][0], s.iterations, ok, jumps


def main():
    what = sys.argv[1] if len(sys.argv) > 1 else "exact"
    args = [float(a) for a in sys.argv[2:]]
    if what == "exact":
        for re_tau in args or (395.0, 550.0, 2000.0, 5200.0):
            for pipe in (False, True):
                f, ub = reference(re_tau, pipe)
                s, e, _ = f(np.array([0.5 / re_tau]))
                print(f"Re_τ {re_tau:6g} {'tuyau' if pipe else 'canal'}  U_b {ub:.5f}  "
                      f"k⁺/y⁺² {s[0] ** 2 / 0.25:.5f}  ε̃⁺/y⁺ {e[0] / re_tau / 0.5:.5f}"
                      + (f"  λ {friction_gap(ub, re_tau):+.2f} % de Prandtl" if pipe else ""), flush=True)
    elif what == "ecarts":
        for re_tau in args or (550.0, 2000.0):
            _, ub = reference(re_tau)
            print(f"tuyau Re_τ {re_tau:g} : exact U_b {ub:.5f}, λ {friction_gap(ub, re_tau):+.2f} % de Prandtl")
            for f in (1, 2, 4, 8):
                n = (48 if re_tau < 1000 else 64) * f
                s, u, ok = pipe_2d(re_tau, n, 0.5 / f)
                print(f"  {n:4d} mailles, y1⁺ {0.5 / f:<6g} U_b {100 * (u / ub - 1):+.3f} %  "
                      f"λ {friction_gap(u, re_tau):+.2f} % de Prandtl  it {s.iterations} {ok}", flush=True)
    elif what == "un_d":
        from microrans.cases import run_rans_channel
        for re_tau in args or (395.0, 5200.0):
            _, ub = reference(re_tau, pipe=False)
            print(f"canal Re_τ {re_tau:g} : exact U_b {ub:.5f}")
            for n, y1 in ((96, 0.4), (192, 0.2), (384, 0.1), (768, 0.05)):
                r = run_rans_channel("ke", re_tau=re_tau, n_cells=n, y1_plus=y1).summary
                print(f"  {n:4d} mailles, y1⁺ {y1:<5g} U_b {r['Ub_plus']:.4f} "
                      f"({100 * (r['Ub_plus'] / ub - 1):+.3f} %)", flush=True)
    elif what == "profil":
        for off in (0.0, 0.2, 0.4, 0.6):
            cd, it, ok, x = airfoil(int(args[0]) if args else 96, off)
            print((f"départ éteint pour x < {off:g}" if off else "départ habituel") + f" : C_d {cd:.5f}  C_f saute à x = {x[0]:.2f} (extrados), "
                  f"{x[1]:.2f} (intrados)  it {it} {ok}", flush=True)
    else:
        sys.exit(__doc__)


if __name__ == "__main__":
    main()
