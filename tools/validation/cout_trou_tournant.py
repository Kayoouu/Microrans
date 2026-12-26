"""Temps et mémoire de l'exemple trou_radial_tournant_3d selon la finesse du maillage (docs/repere_tournant.md § 5).

    PYTHONPATH=. python tools/validation/cout_trou_tournant.py [--facteurs 1,1.5,2,3] [--complet 1,1.5] [--numba]

Une commande `microrans run2d` par mesure, à la suite, machine libre. facteur : mailles f fois plus fines dans les trois
directions. Facteurs de --complet : calcul mené à convergence ; les autres : --iterations (20), pour le temps par itération et
le pic mémoire. Temps par itération : celui du solveur seul (summary.json) ; total : commande entière, figures et VTK compris."""
import argparse
import json
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "tools" / "dev"), str(ROOT)]
from _commun import env_microrans, executer_mesure  # noqa: E402

from microrans.cli import examples_dir  # noqa: E402
from microrans.mesh2d.builder import load_config  # noqa: E402

NAME = "trou_radial_tournant_3d"


def run(f, iterations=None, numba=False):
    m = load_config(examples_dir() / f"{NAME}.toml")["mesh"]
    sets = [f"mesh.{k}={2 * round(m[k] * f / 2)}" for k in ("n_side", "n_radial", "nz", "n_chamber", "nz_chamber")]
    sets += [f"mesh.{k}={m[k] / f}" for k in ("first_height", "first_dz")]
    sets += ([f"solver.max_iter={iterations}"] if iterations else []) + (["solver.numba=true"] if numba else [])
    with tempfile.TemporaryDirectory() as d:
        cmd = [sys.executable, "-m", "microrans", "run2d", NAME, "-o", d, "-q"]
        for s in sets:
            cmd += ["--set", s]
        r = executer_mesure(cmd, d, env=env_microrans(ROOT))
        s = json.loads((Path(d) / "summary.json").read_text(encoding="utf-8"))
        size = sum(p.stat().st_size for p in Path(d).iterdir()) / 1e6
    it = s["iterations"]
    print(f"{f:5g}  {s['n_cells']:8d}  {'oui' if numba else 'non':>5}  {it:5d} {'conv.' if s['converged'] else '     '}  "
          f"{s['wall_time_s'] / it:7.2f}  {s['wall_time_s']:8.0f}  {r['mur_s']:8.0f}  {r['pic_mo'] / 1e3:6.2f}  {size:6.0f}",
          flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--facteurs", default="1,1.5,2,3")
    p.add_argument("--complet", default="1,1.5")
    p.add_argument("--iterations", type=int, default=20)
    p.add_argument("--numba", action="store_true", help="avec les noyaux Numba ([solver] numba = true)")
    a = p.parse_args()
    full = {float(x) for x in a.complet.split(",") if x}
    print("    f   mailles  Numba     it        s / it  solveur s   total s   pic Go  disque Mo")
    for x in a.facteurs.split(","):
        run(float(x), None if float(x) in full else a.iterations, a.numba)
