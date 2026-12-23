"""NACA 0012 pointu, α = 10°, Re = 6e6, Spalart-Allmaras, champ lointain à 200 cordes : conditions
de la page « NACA 0012, SA » du site TMR de la NASA (à M = 0.15 ; ici, incompressible).

Maillages : en C, n mailles sur le profil, n/2 dans la direction normale, n/3 le long du
sillage ; en O, n et 5n/8 ; première maille 4e-6 corde (y⁺ ≤ 1.6). Solveur couplé, arrêt sur les
résidus (réglage de l'exemple naca0012_sa).

    python tools/validation/naca_nasa.py <dossier> C128 C192 C256 C360 O128 O192 O256
"""
import copy
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))

from microrans.cli import examples_dir  # noqa: E402
from microrans.fv2d.case import run_case  # noqa: E402
from microrans.mesh2d.builder import load_config  # noqa: E402

for name in sys.argv[2:]:
    kind, n = name[0].upper(), int(name[1:])
    c = copy.deepcopy(load_config(examples_dir() / "naca0012_sa.toml"))
    c["bodies"][0].update(trailing_edge="sharp", incidence=0.0)
    c["physics"].update(reynolds=6e6, angle_of_attack=10.0)
    c["mesh"] = {"type": "ogrid", "n_around": n, "n_radial": n * 5 // 8, "farfield_radius": 200.0,
                 "first_height": 4e-6}
    if kind == "C":
        c["mesh"].update(type="cgrid", n_radial=n // 2, n_wake=round(n / 3))
    c["solver"].update(algorithm="coupled", max_iter=800)
    t = time.perf_counter()
    s = run_case(c, out_dir=Path(sys.argv[1]) / name, verbose=False, plot=False)
    a = s["airfoil"]
    print(f"{name} {s['n_cells']} cellules : C_l {a['Cl']:.4f}  C_d {a['Cd']:.5f} (pression "
          f"{a['Cd_pressure']:.5f})  y+ {a['yplus_max']:.2f}  convergé {s['converged']} en "
          f"{s['iterations']} it., {time.perf_counter() - t:.0f} s", flush=True)
