"""Campagne 20 : bilans globaux refaits à partir des flux aux frontières, sur chaque exemple.

Un résultat « convergé » peut être faux si un terme manque dans un effort ou un flux AFFICHÉ
(C45 : couple d'un cylindre tournant −36 %, C47 : chaleur ÷ 3.5 en loi de paroi). Contrôle :
ce qui entre par les frontières ouvertes doit égaler ce que le résumé attribue aux parois, plus
les sources de volume. Les efforts et flux de paroi viennent des fonctions du résumé (forces,
wall_heat_flux, scalar_fluxes) ; tout le reste est refait ici.

  masse       Σ F_b = 0                                        (relatif au débit entrant)
  mouvement   Σ_parois F + Σ_ouvertes [p S + F_b U − ν_eff (∂U/∂n + (∇U)ᵀ·n) |S|] − ∫ f = 0
              (relatif au plus grand des termes)
  chaleur     Σ_parois q − Σ_ouvertes [F_b T − α_eff ∂T/∂n |S|] + ∫ Q = 0
  scalaires   Σ flux − ∫ S = 0
  compressible : Σ des quatre flux de frontière, efforts et chaleur du résumé dedans.

    python tools/audit/c20_bilans.py DOSSIER [exemple ...]
"""
import sys
import warnings
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
from microrans.cli import examples_dir  # noqa: E402
from microrans.fv2d.case import run_case  # noqa: E402
from microrans.fv2d.turbulent_prandtl import eddy_diffusivity  # noqa: E402
from microrans.mesh2d.builder import load_config  # noqa: E402

warnings.simplefilter("ignore")
OUT = Path(sys.argv[1]).resolve()


def rel(total, terms):
    """|somme| / plus grand terme ; total et termes vectoriels ou scalaires."""
    ref = max(float(np.max(np.abs(t))) for t in terms)
    return float(np.max(np.abs(total))) / ref if ref > 0 else 0.0


def incompressible(s):
    f, V = s.fvm, s.fvm.V
    ext = [p for p in s.mesh.patches if p.type not in ("periodic", "empty")]
    walls = [p for p in ext if p.type == "wall"]
    out = {}
    Fb = s.F_b
    open_ = np.concatenate([[0.0]] + [np.abs(Fb[s.patch_slices[p.name]]) for p in ext
                                       if p.type != "wall"])
    qin = max(float(open_.sum()) / 2, 1e-3 * s.u_scale * float(np.sum(f.magSb)))
    out["masse"] = abs(float(Fb.sum())) / qin if qin > 0 else 0.0
    # quantité de mouvement
    Ub, pb = s.boundary_U(s.U), s.boundary_p(s.p)
    nu = s.nu_lam + s.nut
    G = s.grad_U(s.U)
    parts = [np.sum(s.cell_force() * V[:, None], axis=0) * -1.0]
    if s.porous is not None:
        parts.append(np.einsum("ijk,ik,i->j", s.porous_coefficients(), s.U, V))
    forces = s.forces([p.name for p in walls]) if walls else {}
    parts += [forces[p.name]["total"] for p in walls]
    # ∂U/∂n de l'équation (0 en sortie ; complément des faces obliques où U varie en entrée)
    bcs = [s.vector_bc(c, s.U) for c in range(s.dim)]
    dn = np.stack([b[2] * s.U[f.Pb, c] + b[3] + f.tangent_dn(b, G[:, c, :])
                   for c, b in enumerate(bcs)], axis=1)
    for p in ext:
        if p.type == "wall":
            sl = s.patch_slices[p.name]                         # paroi traversée : F_b U_w
            parts.append(np.sum(Fb[sl, None] * Ub[sl], axis=0))
            continue
        sl = s.patch_slices[p.name]
        Pb, mS, n = f.Pb[sl], f.magSb[sl], f.nb_hat[sl]
        gn = dn[sl]
        gt = np.einsum("ijk,ij->ik", G[Pb], n)                   # (∇U)ᵀ·n
        nb = np.broadcast_to(nu, (f.nc,))[Pb]
        parts.append(np.sum(pb[sl, None] * f.Sb[sl] + Fb[sl, None] * Ub[sl]
                            - (nb * mS)[:, None] * (gn + gt), axis=0))
    k = 1 if s.axisymmetric else s.dim                           # axisymétrique : x seul
    parts = [np.asarray(q)[:k] for q in parts]
    ref = [np.asarray(q) for q in parts]
    out["mouvement"] = rel(sum(parts), ref)
    out["_parts"] = [q.round(8).tolist() for q in parts]
    if s.energy is not None:
        e = s.energy
        a = s.nu / float(e["Pr"]) + eddy_diffusivity(s.nut, e["Pr_t"], s.nu / float(e["Pr"]), np)
        Tb = s.boundary_T(s.T)
        terms = [np.sum(V) * float(e.get("source") or 0.0)]
        for p in ext:
            sl = s.patch_slices[p.name]
            if p.type == "wall":
                terms.append(float(np.sum(s.wall_heat_flux(p.name)[1] * f.magSb[sl])))
                terms.append(-float(np.sum(Fb[sl] * Tb[sl])))
            else:
                Pb = f.Pb[sl]
                aa = np.broadcast_to(a, (f.nc,))[Pb]
                terms.append(float(np.sum(-Fb[sl] * Tb[sl] + aa * f.magSb[sl]
                                          * (Tb[sl] - s.T[Pb]) / f.dperp[sl])))
        gross = [np.sum(np.abs(s.wall_heat_flux(p.name)[1]) * f.magSb[s.patch_slices[p.name]])
                 for p in walls]
        out["chaleur"] = rel(sum(terms), terms + gross)
    for name, sp in s.scalar_specs.items():
        if sp.get("swirl"):
            r = f.radius
            nb = s.boundary_scalar(name)
            terms = [s.torque(p.name) / (2 * np.pi) for p in walls]
            rb = np.asarray(s.mesh.face_centers)[s.mesh.n_internal:, 1]
            for p in ext:
                sl = s.patch_slices[p.name]
                terms.append(float(np.sum(Fb[sl] * rb[sl] * nb[sl])))
            if s.disks is not None:
                terms.append(-float(np.sum(s.scalar_source[name] * r * V)))
            out["moment cinétique"] = rel(sum(terms), terms)
            continue
        fl = s.scalar_fluxes(name)
        terms = [v["flux"] for q, v in fl.items() if isinstance(v, dict)]
        out[name] = rel(sum(terms) - fl["source_total"], terms + [fl["source_total"]])
    return out


def compressible(s, summary):
    s.residual(s.Q, s.settings.order, None, store=True)
    Fb = s._last["Fb"]
    sl = s.patch_slices
    ext = [p for p in s.mesh.patches if p.type not in ("periodic", "empty")]
    walls = [p for p in ext if p.type == "wall"]
    op = [p for p in ext if p.type != "wall"]
    out = {}
    m = [Fb[0, sl[p.name]].sum() for p in ext]
    gross = np.abs(Fb[0]).sum() / 2
    a = float(np.max(np.abs(s.W[1:3]))) * float(np.max(s.rho)) * float(np.sum(s.magSb))
    out["masse"] = abs(sum(m)) / max(gross, 1e-3 * a) if a > 0 else 0.0
    # efforts affichés avec p − p∞ : p∞ S rajouté (nul sur un corps fermé)
    Sb = s.mesh.Sf[s.ni:]
    parts = [s.forces([p.name])[p.name]["total"] + s.fs.p * Sb[sl[p.name]].sum(axis=0)
             for p in walls]
    parts += [Fb[1:3, sl[p.name]].sum(axis=1) for p in op]
    # référence : poussée brute (les faces opposées se compensent)
    ref = [np.abs(Fb[1:3]).sum(axis=1) / 2]
    out["mouvement"] = rel(sum(parts), ref)
    out["_parts"] = [np.asarray(q).round(4).tolist() for q in parts]
    heat = [-float(np.sum(s.wall_heat_flux(p.name)[1] * s.magSb[sl[p.name]])) for p in walls]
    e = heat + [Fb[3, sl[p.name]].sum() for p in op]
    out["énergie"] = abs(sum(e)) / (np.abs(Fb[3]).sum() / 2)
    return out


def main():
    names = sys.argv[2:] or sorted(p.stem for p in examples_dir().glob("*.toml"))
    for name in names:
        path = examples_dir() / f"{name}.toml"
        cfg = load_config(path)
        if "mesh" not in cfg:
            continue
        s = cfg.setdefault("solver", {})
        comp = bool(cfg.get("physics", {}).get("compressible"))
        steady = str(s.get("mode", "steady")).lower() == "steady"
        if steady and not comp:
            s["tol"] = 1e-9
            s["max_iter"] = max(3000, int(s.get("max_iter", 3000)))
        try:
            summary, sol = run_case(cfg, path.parent, OUT / name, verbose=False, plot=False,
                                    return_solver=True)
            r = compressible(sol, summary) if comp else incompressible(sol)
        except Exception as exc:                                  # noqa: BLE001
            print(f"{name:34s} ERREUR {type(exc).__name__} {exc}", flush=True)
            continue
        if not steady:
            r = {k: v for k, v in r.items() if k == "masse"}
        parts = r.pop("_parts", None)
        state = "convergé" if summary.get("converged") else "NON CONV." if steady else "instat."
        print(f"{name:34s} {state:9s} " + "  ".join(f"{k} {v:.1e}" for k, v in r.items()), flush=True)
        if parts and r["mouvement"] > 1e-3:
            print("      termes :", parts, flush=True)


if __name__ == "__main__":
    main()
