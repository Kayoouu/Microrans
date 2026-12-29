"""Convection naturelle turbulente entre deux parois verticales (Ra = 2e7, Pr = 0.709), SST avec et sans G_k.

    PYTHONPATH=. python tools/validation/convection_naturelle.py          (≈ 20 s)

Écoulement établi, parois à deux températures. DNS de Ng et al. (2015) : Nu = 16.64 (valeur lue dans arXiv 2104.01842,
tableau 1, pas dans l'article d'origine).
"""
import warnings

import numpy as np

from microrans.fv2d.solver import Settings, Solver2D
from microrans.mesh2d.blocks import channel_mesh

RA, PR, DNS = 2e7, 0.709, 16.64


def nusselt(gk, pr_t, n=96):
    m, nu = channel_mesh(0.1, 2.0, 1, n, first_height=0.192 / n), np.sqrt(8.0 * PR / RA)
    s = Solver2D(m, nu, {"bottom": {"type": "wall", "T": 0.0}, "top": {"type": "wall", "T": 1.0}}, model="sst",
                 model_options={"buoyancy_production": gk}, reference_velocity=1.0, settings=Settings(
                     algorithm="SIMPLEC", max_iter=6000, tol=1e-8),
                 energy={"Pr": PR, "beta": 1.0, "T_ref": 0.5, "gravity": [-1.0, 0.0], "T0": 0.5} | (
                     {"Pr_t": pr_t} if pr_t else {}), turbulence_inflow={"intensity": 0.1, "viscosity_ratio": 50.0})
    y = m.cell_centers[:, 1] - 1.0
    s.U[:, 0], s.T = 0.3 * np.sin(np.pi * y), 0.5 + 0.5 * y
    ok = s.run_steady()
    return 2.0 * np.abs(s.wall_heat_flux("top")[1]).mean() / (nu / PR), ok, s.iterations


if __name__ == "__main__":
    warnings.simplefilter("ignore")
    for pr_t in (0.85, None):
        for gk in (False, True):
            nu, ok, it = nusselt(gk, pr_t)
            print(f"Pr_t {pr_t or 'par défaut'}, {'avec' if gk else 'sans'} G_k : Nu {nu:.2f} ({100 * (nu / DNS - 1):+.0f} % de la "
                  f"DNS), {'convergé' if ok else 'NON convergé'}, {it} it", flush=True)
