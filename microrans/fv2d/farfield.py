"""Champ lointain 2D (ou 2D extrudé) : vitesse et pression induites par le corps.

À distance r d'un corps (portance L′, traînée D′, par unité d'envergure et de masse volumique),
l'écoulement extérieur au sillage est, au premier ordre en 1/r, l'écoulement uniforme plus
    un tourbillon de circulation Γ = L′/U∞ (Kutta-Joukowski),
    une source de débit Q = D′/U∞ (déficit de débit du sillage ; Batchelor, « An Introduction to
    Fluid Dynamics », § 5.12),
soit  u′ = [Γ (y, −x) + Q (x, y)] / (2π r²)  (axes de l'écoulement, x selon U∞) et
      p′ = ½ (U∞² − |U∞ + u′|²)  (Bernoulli ; aussi dans le sillage, où p varie peu en travers).
Imposer U∞ et p = 0 à distance finie revient à annuler u′ : le corps voit une incidence faussée de
≈ Γ/(2πR), donc une traînée faussée de C_l Γ/(2πR), et un écoulement trop rapide de ≈ Q/(2πR).

Compressible subsonique (compressible.py) : mêmes termes, corrigés de Prandtl-Glauert
(induced_velocity)."""
from __future__ import annotations

import numpy as np


FAR_TEXT = ("Champ lointain : corrigé de la vitesse induite par le corps (tourbillon et source ; "
            "[boundary.<nom>] vortex = \"none\" : sans)")


def closed_body_center(mesh, kinds, spec=None):
    """Point d'application (x, y) si la correction s'applique, sinon None : domaine plan, frontières
    « farfield » (et « outlet ») seules autour de parois fermées. kinds : type par frontière.
    3D : maillage extrudé selon z, entre deux plans de symétrie ou périodique."""
    def faces(*kind):
        return np.concatenate([np.zeros(0, int)] + [np.arange(p.start, p.start + p.size)
                                                    for p in mesh.patches if kinds[p.name] in kind])
    types, walls = set(kinds.values()), faces("wall")
    if mesh.dim == 3:
        if np.any(np.abs(mesh.nf[faces("symmetry"), 2]) < 1.0 - 1e-9) or np.any(
                np.abs(mesh.nf[faces("wall", "farfield", "outlet"), 2]) > 1e-9):
            return None
        types -= {"symmetry"}
    if (spec == "none" or types - {"wall", "farfield", "outlet"}
            or not {"wall", "farfield"} <= types):
        return None
    S = mesh.Sf[walls, :2]
    L = np.hypot(S[:, 0], S[:, 1])
    if np.hypot(*S.sum(axis=0)) > 1e-6 * L.sum():           # paroi ouverte : pas un corps isolé
        return None
    if spec is not None and not isinstance(spec, str):
        return np.asarray(spec, float)
    return L @ mesh.face_centers[walls, :2] / L.sum()


def reference_length_note(ph, mesh, walls) -> list[str]:
    """Corps isolé dont la taille n'a rien à voir avec la longueur de référence par défaut (profil lu
    dans un fichier en mm ou en % de corde) : Re et coefficients faux sans que rien ne le dise."""
    if not walls or ph.get("reference_length") is not None or ph.get("reference_area") is not None:
        return []
    nodes = np.unique(np.concatenate([np.asarray(mesh.patch_face_nodes(n)).ravel() for n in walls]))
    size = float(np.ptp(mesh.points[nodes[nodes >= 0], :2], axis=0).max())
    if 0.5 <= size <= 2.0:
        return []
    return [f"le corps mesure {size:.4g}, mais la longueur de référence vaut 1 (défaut) : nombre de "
            f"Reynolds et coefficients sont rapportés à 1. Donner [physics] reference_length = "
            f"{size:.4g}, ou mettre le corps à l'échelle ([[bodies]] scale)"]


def body_center(mesh, boundaries, spec=None):
    """Idem, incompressible : vitesse amont unique en plus."""
    kinds = {p.name: boundaries[p.name]["type"] for p in mesh.patches}
    try:
        U = {tuple(map(float, boundaries[n]["U"])) for n, k in kinds.items() if k == "farfield"}
    except ValueError:                                       # formule en x, y
        return None
    if len(U) != 1 or not np.hypot(*next(iter(U))[:2]) > 0.0 or any(next(iter(U))[2:]):
        return None
    return closed_body_center(mesh, kinds, spec)


def induced_velocity(r, e, circulation, flow_rate, mach=0.0):
    """u′ (n, 2) aux points r (n, 2) relatifs au corps ; e : direction de l'écoulement. Potentiel
    linéarisé (1 − M²) φ_xx + φ_yy = 0 dans les axes de l'écoulement."""
    beta2 = 1.0 - mach ** 2
    x, y = r @ e, r[:, 1] * e[0] - r[:, 0] * e[1]
    d = 2.0 * np.pi * (x ** 2 + beta2 * y ** 2)
    beta = np.sqrt(beta2)
    u = (circulation * beta * y + flow_rate * x / beta) / d
    v = (-circulation * beta * x + flow_rate * beta * y) / d
    return np.column_stack([u * e[0] - v * e[1], u * e[1] + v * e[0]])


class FarField:
    """Valeurs imposées U_fixed, p_fixed des frontières lointaines, mises à jour avec les efforts."""

    def __init__(self, solver, center):
        m, xp = solver.mesh, solver.xp
        faces = np.concatenate([np.arange(p.start, p.start + p.size) for p in m.patches
                                if solver.boundaries[p.name]["type"] in ("farfield", "outlet")])
        r = m.face_centers[faces, :2] - center
        U = next(np.asarray(b["U"], float) for b in solver.boundaries.values()
                 if b["type"] == "farfield")[:2]
        bb = m.bbox()
        self.span = float(bb[5] - bb[2]) if m.dim == 3 else 1.0       # efforts par envergure
        A = solver.backend.asarray
        self.faces, self.U = A(faces - m.n_internal), float(np.hypot(*U))
        self.e = U / self.U                                  # direction de l'écoulement
        self.vortex = A(induced_velocity(r, self.e, 1.0, 0.0))
        self.source = A(induced_velocity(r, self.e, 0.0, 1.0))
        self.Uinf = A(U)
        self.U0, self.p0 = xp.array(solver.U_fixed[self.faces]), xp.array(
            solver.p_fixed[self.faces])
        self.circulation = self.flow_rate = 0.0
        self.crossing_time = float(np.sqrt(np.sum(r ** 2, axis=1).min())) / self.U

    def update(self, s, dt=None):
        """Stationnaire : efforts de l'itération précédente. Instationnaire (dt) : efforts filtrés
        sur la durée de traversée du domaine R/U∞ ; le champ lointain ne suit pas les oscillations
        (tourbillons alternés, somme nulle) et s'établit quand le sillage a traversé le domaine."""
        F = sum(np.asarray(s.backend.to_host(f["total"]), float)[:2]
                for f in s.forces().values()) / self.span
        w = 1.0 if dt is None else -np.expm1(-dt / self.crossing_time)
        self.circulation += w * (float(self.e[0] * F[1] - self.e[1] * F[0]) / self.U
                                 - self.circulation)
        self.flow_rate += w * (float(self.e @ F) / self.U - self.flow_rate)
        du = self.circulation * self.vortex + self.flow_rate * self.source
        # premières itérations : efforts sans rapport avec la solution
        peak = float(s.xp.max(s.xp.abs(du))) / (0.1 * self.U)
        du = du / max(peak, 1.0)
        s.U_fixed[self.faces, :2] = self.U0[:, :2] + du
        s.p_fixed[self.faces] = self.p0 - s.xp.sum(du * (self.Uinf + 0.5 * du), axis=1)
