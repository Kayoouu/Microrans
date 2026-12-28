"""C69 : k-ε de Launder-Sharma près d'une paroi. Valeurs exactes du modèle : tools/validation/ke_reference.py
(équations différentielles, à part de microrans)."""
import numpy as np
import pytest

from microrans.cases import run_rans_channel
from microrans.fv2d import Settings, Solver2D
from microrans.mesh2d import rectangle_mesh
from microrans.mesh2d.blocks import grading_for_first_cell
from microrans.mesh2d.mesh import Mesh2D
from microrans.mesh3d import extrude

RE_TAU = 550.0


def pipe(n=48, first=0.5, **options):
    """Tuyau établi, 1re maille de hauteur `first` en unités de paroi."""
    m = rectangle_mesh(0, 1, 0, 1, 2, n, grading=(1.0, 1.0 / grading_for_first_cell(n, first / RE_TAU)),
                       names={"left": "inlet", "right": "outlet", "bottom": "axis", "top": "wall"},
                       types={"top": "wall"}, periodic=[("inlet", "outlet")])
    s = Solver2D(m, 1 / RE_TAU, {"axis": {"type": "axis"}, "wall": {"type": "wall"}}, model="ke",
                 body_force=(2.0, 0.0), initial_U=(15.0, 0.0), reference_velocity=15.0, axisymmetric=True,
                 turbulence_inflow={"intensity": 0.05, "viscosity_ratio": 50.0}, settings=Settings(),
                 model_options=options)
    assert s.run_steady(max_iter=3000, tol=1e-7)
    j = np.argsort(-m.cell_centers[:, 1])[::2]
    y = 1 - m.cell_centers[j, 1]
    return np.sum(s.U[:, 0] * s.fvm.V) / np.sum(s.fvm.V), s.state["k"][j] / (y * RE_TAU) ** 2


def test_pipe_against_the_exact_solution_of_the_model():
    """k ∝ y² à la paroi : la 1re maille était 24 % trop basse (43 % sur un maillage deux fois plus fin)."""
    ub, k = pipe()
    assert ub == pytest.approx(18.28904, rel=0.017)                   # avant : −2.38 %
    assert k[:3] == pytest.approx([0.00687, 0.00764, 0.00859], rel=0.2)       # avant : −24, +15, +22 %
    assert k[0] / k[1] == pytest.approx(0.00687 / 0.00764, rel=0.03)          # avant : −34 %
    # avant C69, toujours disponible
    assert pipe(compact_terms=False)[0] == pytest.approx(18.28904 * (1 - 0.02384), rel=1e-4)


def test_channel_1d_against_the_exact_solution_of_the_model():
    ub = run_rans_channel("ke", re_tau=395.0, n_cells=192, y1_plus=0.2).summary["Ub_plus"]
    assert ub == pytest.approx(18.80864, rel=0.006)                   # avant : −0.67 %


def field(mesh, u, dim=2, **bc):
    """Champ d'écoulement du solveur, U = (u(y), 0)."""
    s = Solver2D(mesh, 1e-3, {"top": {"type": "wall"}, "bottom": {"type": "wall"}, **bc}, model="ke",
                 initial_U=(1.0,) + (0.0,) * (dim - 1), turbulence_inflow={"intensity": 0.05, "viscosity_ratio": 50.0})
    s.U[:] = 0.0
    s.U[:, 0] = u(mesh.cell_centers[:, 1])
    return s.flow().second_derivative_sq


def test_second_derivative_of_a_steep_profile():
    """Terme E : son intégrale sur la couche, 5 mailles dans l'épaisseur, était 7 % trop faible (1.8 % maintenant).
    Seule la 1re maille est moins bonne ; ν_t y varie comme y³ : sans effet."""
    def u(y):
        return np.tanh(y / 0.1) * np.tanh((1 - y) / 0.1)

    def exact(y, h=1e-4):
        return ((u(y + h) - 2 * u(y) + u(y - h)) / h ** 2) ** 2
    m = rectangle_mesh(0, 1, 0, 1, 4, 50, types={"top": "wall", "bottom": "wall"}, periodic=[("left", "right")])
    y = m.cell_centers[:, 1]
    d2 = field(m, u)
    assert d2.sum() == pytest.approx(exact(y).sum(), rel=0.025)
    # 3D : même valeur sur le maillage extrudé
    m3 = extrude(m, 0, 0.1, 2)
    d3 = field(m3, u, 3, back={"type": "symmetry"}, front={"type": "symmetry"})
    assert np.sort(d3)[::2] == pytest.approx(np.sort(d2), rel=1e-9)


def test_only_opposite_faces_are_compact():
    """Sans face en vis-à-vis (triangles), la pente entre deux mailles est fausse même sur maillage fin."""
    from microrans.fv2d.gradient import has_opposite
    quad = rectangle_mesh(0, 1, 0, 1, 3, 3)
    c = quad.cells_as_lists()
    tri = Mesh2D(quad.points, [t for q in c[1:] for t in ([q[0], q[1], q[2]], [q[0], q[2], q[3]])] + [c[0]],
                 {p.name: quad.face_nodes[p.faces] for p in quad.patches})
    assert has_opposite(quad).all()
    nodes = np.diff(np.r_[0, np.cumsum([len(x) for x in tri.cells_as_lists()])])
    of = np.where(nodes[tri.owner] == 4, 1.0, 0.0)
    of[:tri.n_internal] *= nodes[tri.neighbour] == 4
    assert np.array_equal(has_opposite(tri), of) and of.sum() == 2      # les deux faces frontières du quadrangle
    prisms = extrude(tri, 0, 1, 2)
    flat = np.abs(prisms.Sf[:, 2]) > 0.5 * prisms.magSf
    assert has_opposite(prisms)[flat].all()                            # bases, triangulaires ou non
    assert has_opposite(prisms)[~flat].sum() == 2 * of.sum()
