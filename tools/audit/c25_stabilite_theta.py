"""Audit 4, campagne c25 : stabilité des schémas implicites avec convection d'ordre 2 corrigée
explicitement (C61). Analyse de von Neumann, vitesse uniforme, maillage régulier 2D, κ-schéma.

    python tools/audit/c25_stabilite_theta.py

Imprime le facteur de croissance par pas (0 : stable) de Crank-Nicolson à θ = 0.5, puis avec le θ
automatique du solveur, puis de BDF2 et d'Euler ; Courant de 0.5 à 200, 1 à 3 itérations externes, tout
ν Δt/h². Constat du 23 décembre 2026 : à θ = 0.5, instable dès un Courant de 1.25 (une itération
externe ; 2 à 3 avec deux) ; θ automatique, BDF2 et Euler : stables partout (sauf κ = 1, centré, avec 2 ou 3 itérations)."""
from __future__ import annotations

import numpy as np

COURANTS = (0.5, 1, 1.25, 1.5, 2, 3, 5, 8, 15, 40, 200)


def growth(courant: float, kappa: float, n_outer: int, diffusion: float, scheme="theta",
           theta: float = 0.5, n: int = 91) -> float:
    """Plus grand |facteur d'amplification| − 1, sur toutes les ondes et trois directions de
    l'écoulement (et de l'étirement : diffusion en x, en y, dans les deux)."""
    k = np.linspace(-np.pi, np.pi, n)
    kx, ky = np.meshgrid(k, k)
    zx, zy = np.exp(1j * kx), np.exp(1j * ky)

    def face(z):                                       # valeur de face / valeur amont
        return 1 + (1 - kappa) / 4 * (1 - 1 / z) + (1 + kappa) / 4 * (z - 1)

    worst = 0.0
    for q in (1.0, 0.75, 0.5):
        up = courant * (q * (1 - 1 / zx) + (1 - q) * (1 - 1 / zy))
        corr = courant * (q * (1 - 1 / zx) * (face(zx) - 1) + (1 - q) * (1 - 1 / zy) * (face(zy) - 1))
        for r in (1.0, 0.5, 0.0):
            d = 2 * diffusion * (r * (1 - np.cos(kx)) + (1 - r) * (1 - np.cos(ky)))
            if scheme == "theta":
                g = np.ones_like(up)
                for _ in range(n_outer):
                    g = (1 - (1 - theta) * (up + corr + d) - theta * corr * g) / (
                        1 + theta * (up + d))
                worst = max(worst, np.abs(g).max())
                continue
            a0, b0, b1 = (1.5, 2.0, -0.5) if scheme == "backward" else (1.0, 1.0, 0.0)
            a, b = np.ones_like(up), np.zeros_like(up)          # uⁿ⁺¹ = a uⁿ + b uⁿ⁻¹
            for _ in range(n_outer):
                a, b = (b0 - corr * a) / (a0 + up + d), (b1 - corr * b) / (a0 + up + d)
            root = np.sqrt(a * a + 4 * b)
            worst = max(worst, np.abs((a + root) / 2).max(), np.abs((a - root) / 2).max())
    return float(worst - 1.0)


def solver_theta(courant: float, kappa: float) -> float:
    """θ choisi par le solveur pour un écoulement uniforme à ce Courant."""
    from microrans.fv2d.solver import Settings, Solver2D
    from microrans.mesh2d import rectangle_mesh
    m = rectangle_mesh(0, 1, 0, 1, 8, 8)
    s = Solver2D(m, 1e-3, {p.name: {"type": "symmetry"} for p in m.patches},
                 initial_U=(1.0, 0.0), settings=Settings(convection_kappa=kappa))
    s.F_i = s.face_flux(s.U)
    s.F_b = np.sum(s.U[s.fvm.Pb] * s.fvm.Sb, axis=1)
    return s._stable_cn_weight(courant / 8)


def main():
    print(f"{'croissance par pas, Courant :':36s}" + " ".join(f"{c:7g}" for c in COURANTS))
    for name, scheme in (("Crank-Nicolson θ = 0.5", "theta"), ("Crank-Nicolson θ auto", "auto"),
                         ("BDF2", "backward"), ("Euler", "euler")):
        for kappa in (1 / 3, 0.0, -1.0):
            for no in (1, 2, 3):
                row = []
                for c in COURANTS:
                    th = solver_theta(c, kappa) if scheme == "auto" else 0.5
                    row.append(max(growth(c, kappa, no, d, "theta" if scheme == "auto" else scheme,
                                          th) for d in (0.0, 1.0, 100.0)))
                print(f"{name:23s} κ {kappa:5.2f} n {no}  " + " ".join(
                    f"{x if x > 1e-9 else 0:7.0e}" for x in row))


if __name__ == "__main__":
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
    main()
