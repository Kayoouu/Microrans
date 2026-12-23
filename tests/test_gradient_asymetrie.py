"""Correction d'asymétrie du gradient (fv2d/gradient.py, C37) : maillages 2D. Tétraèdres et
pyramides : test_gmsh3d.py."""
import numpy as np
import pytest

from microrans.fv2d.fvm import FVM
from microrans.fv2d.solver import Settings, Solver2D
from microrans.mesh2d import Mesh2D, Rectangle, rectangle_mesh, triangulate


def _tuyau(h, haut):
    noms = dict(left="entree", right="sortie", top="paroi", bottom="bas")
    return triangulate(Rectangle(0, 0, 2.0, haut, names=noms), h, [])


@pytest.fixture(scope="module")
def triangles():
    return _tuyau(0.1, 1.0), _tuyau(0.06, 0.5)


def test_linear_field_on_triangles(triangles):
    """Champ linéaire : Green-Gauss se trompe (23 % au pire), le gradient corrigé non, sauf ce
    que la correction locale laisse exprès (moins de 1 à 3 % : local_weight)."""
    m = triangles[0]
    G = np.array([0.6, 0.8])
    phi, phib = m.cell_centers @ G, m.face_centers[m.n_internal:] @ G

    def erreur(f):
        e = np.linalg.norm(f.grad(phi, phib) - G, axis=1)
        return e.mean(), e.max()

    e, pire = erreur(FVM(m, gradient="gauss"))
    assert e > 0.02 and pire > 0.2
    e, pire = erreur(FVM(m))
    assert e < 3e-3 and pire < 0.015


def test_exact_on_a_linear_field_when_corrected_everywhere(triangles, monkeypatch):
    from microrans.fv2d import gradient
    monkeypatch.setattr(gradient, "ERROR_RANGE", (-1.0, 0.0))
    m = triangles[0]
    f = FVM(m)
    f.skew.passes = 60
    g = f.grad(m.cell_centers[:, 0], m.face_centers[m.n_internal:, 0])
    assert np.abs(g - [1.0, 0.0]).max() < 1e-13


def test_thin_curved_layers_left_to_green_gauss():
    """Couches minces et régulières autour d'un nez rond : l'asymétrie vient de la courbure des
    lignes, Green-Gauss y est juste et la correction ne doit rien changer (NACA 0012 à 10°,
    maillage en C de 256 mailles : traînée 6 % trop basse avec la correction partout)."""
    t, k = np.meshgrid(np.linspace(0, np.pi, 97), np.arange(41), indexing="ij")
    r = 0.0158 + 4e-6 * (1.15 ** k - 1) / 0.15
    b = rectangle_mesh(0, 1, 0, 1, 96, 40)
    i, j = np.rint(b.points * [96, 40]).astype(int).T
    P = np.column_stack([r[i, j] * np.cos(t[i, j]), -r[i, j] * np.sin(t[i, j])])
    m = Mesh2D(P, b.cell_nodes, {p.name: b.face_nodes[p.faces] for p in b.patches})
    x, xb = (np.tanh((np.hypot(*X.T) - 0.0158) / 1e-4)
             for X in (m.cell_centers, m.face_centers[m.n_internal:]))
    assert FVM(m).skew is None
    a, g = FVM(m, gradient="corrected"), FVM(m, gradient="gauss")
    assert np.array_equal(a.grad(x, xb), g.grad(x, xb))
    assert not np.any(a.skew.shift(g.grad(x, xb)))


@pytest.mark.parametrize("axi", [False, True], ids=["canal", "tuyau"])
def test_poiseuille_on_triangles_coupled_and_simplec(triangles, axi):
    """Mesuré, coupled et SIMPLEC : erreur L2 sur U 2.87e-3 en plan (Green-Gauss : 7.01e-3),
    2.60e-3 en axisymétrique (8.06e-3)."""
    m = triangles[int(axi)]
    bc = {"entree": {"type": "inlet", "U": ["2*(1-4*y*y)" if axi else "6*y*(1-y)", 0.0]},
          "sortie": {"type": "outlet", "p": 0.0}, "paroi": {"type": "wall"},
          "bas": {"type": "symmetry" if axi else "wall"}}
    y = m.cell_centers[:, 1]
    ue = 2 * (1 - 4 * y * y) if axi else 6 * y * (1 - y)

    def calcul(algo, gradient="auto"):
        s = Solver2D(m, 0.05, bc, initial_U=(1.0, 0.0), axisymmetric=axi,
                     settings=Settings(max_iter=500, tol=1e-8, algorithm=algo,
                                       gradient=gradient))
        assert s.run_steady()
        V = s.fvm.V
        return s, np.sqrt(V @ ((s.U[:, 0] - ue) ** 2 + s.U[:, 1] ** 2) / (V @ ue ** 2))

    a, ea = calcul("coupled")
    b, eb = calcul("SIMPLEC")
    assert ea < 3.2e-3 and calcul("coupled", "gauss")[1] > 2.2 * ea
    assert np.abs(a.U - b.U).max() < 1e-5 and np.abs(a.fvm.div(a.F_i, a.F_b)).max() < 1e-10


def test_automatic_choice(triangles):
    from microrans.mesh3d import extrude
    assert FVM(rectangle_mesh(0, 1, 0, 1, 8, 8)).skew is None       # inchangé au bit près
    assert FVM(extrude(triangles[0], 0.0, 0.2, 2)).skew is not None
    with pytest.raises(ValueError, match="auto, gauss ou corrected"):
        FVM(triangles[0], gradient="cubique")


@pytest.mark.parametrize("n, ecart, rayon", [(40, 0.3, 1.5), (60, 0.4, 2.0)])
def test_few_skewed_cells_in_a_regular_mesh(n, ecart, rayon):
    """Quelques mailles tordues dans un carré régulier : l'erreur moyenne est faible, mais ces
    mailles se trompent de 25 % ; 14 % si la correction s'arrête sans aucune passe."""
    b = rectangle_mesh(0, 1, 0, 1, n, n)
    P = b.points.copy()
    i = np.hypot(P[:, 0] - 0.5, P[:, 1] - 0.5) < rayon / n
    P[i] += np.random.default_rng(0).uniform(-ecart, ecart, (i.sum(), 2)) / n
    m = Mesh2D(P, b.cell_nodes, {p.name: b.face_nodes[p.faces] for p in b.patches})
    G = np.array([0.6, 0.8])
    phi, phib = m.cell_centers @ G, m.face_centers[m.n_internal:] @ G
    e = [np.linalg.norm(FVM(m, gradient=g).grad(phi, phib) - G, axis=1) for g in
         ("gauss", "auto")]
    assert e[0].max() > 0.2 and e[0].mean() < 2e-3
    assert e[1].max() < 0.02


def test_correction_bounded_on_stretched_trailing_edge():
    """Bord de fuite d'un maillage en O grossier : le point d'interpolation sort de la face
    (jusqu'à 15 épaisseurs de maille). Sans borne, divergence à la 12e itération."""
    from microrans.cli import examples_dir
    from microrans.fv2d.case import build_solver
    from microrans.fv2d.gradient import limited_skew_vectors, skew_vectors
    from microrans.mesh2d.builder import build_mesh, load_config
    c = load_config(str(examples_dir() / "naca0012_sa.toml"))
    c["mesh"].update(n_around=64, n_radial=32, first_height=4e-5)
    m = build_mesh(c)
    r, b = skew_vectors(m), limited_skew_vectors(m)
    d, e = np.linalg.norm(r, axis=1), np.linalg.norm(b, axis=1)
    assert np.all(e <= 0.5 * m.magSf[:m.n_internal] * (1 + 1e-12))
    assert np.all(e <= d * (1 + 1e-12)) and np.mean(e < 0.999 * d) > 0.02
    c["solver"]["algorithm"] = "coupled"                 # pas de repli sur SIMPLEC
    s = build_solver(c, mesh=m)
    s.settings.max_iter = 30
    s.run_steady()                                      # divergence : FloatingPointError
    assert s.fvm.skew is not None
    assert np.abs(s.U).max() < 2.5


def test_compressible_uses_the_corrected_gradient(triangles):
    """Tourbillon d'Euler transporté, triangles gradués (2 234) : erreur sur la vitesse 4.77e-3
    avec Green-Gauss, 2.68e-3 corrigé. Ici : même opérateur que l'incompressible."""
    from microrans.fv2d.compressible import (CompressibleSettings, CompressibleSolver2D, Gas,
                                             make_state)
    m, gas = triangles[0], Gas()
    fs = make_state(gas, 0.5, 1e5, 300.0)
    bc = {n: {"type": "farfield"} for n in ("entree", "sortie", "paroi", "bas")}
    G = np.array([[1.0, 2.0], [-3.0, 0.5]])
    X, Xb = G @ m.cell_centers.T, G @ m.face_centers[m.n_internal:].T

    def erreur(**k):
        s = CompressibleSolver2D(m, gas, fs, bc, CompressibleSettings(**k))
        gx, gy = s.gradient(X, Xb)
        return max(np.abs(gx - G[:, :1]).mean(), np.abs(gy - G[:, 1:]).mean())

    assert erreur() < 6e-3 < 0.03 < erreur(gradient="gauss")


def test_gradient_key_read_and_checked_for_both_solvers():
    from microrans.cli import examples_dir
    from microrans.fv2d.compressible_case import build_compressible_solver
    from microrans.fv2d.validate import check_case
    from microrans.mesh2d.builder import load_config
    for nom in ("naca0012_sa", "compressible_naca0012_transsonique"):
        c = load_config(str(examples_dir() / f"{nom}.toml"))
        c["solver"]["gradient"] = "least_squares"
        with pytest.raises(ValueError, match="gradient = 'least_squares'"):
            check_case(c)
    c["mesh"].update(n_around=48, n_radial=16)
    for choix in ("auto", "gauss"):
        c["solver"]["gradient"] = choix
        assert not any("gradient" in w for w in check_case(c))
        assert (build_compressible_solver(c).fvm.skew is None) == (choix == "gauss")


# ------------------------------------------------- lignes de maillage obliques aux frontières (C50)
def _oblique_channel(n, swirl=False):
    """Canal 3 × 1 en parallélogrammes à 45° : Green-Gauss est exact à l'intérieur (asymétrie
    nulle), mais le pied de la perpendiculaire est loin du centre des faces frontières."""
    from microrans.mesh2d import Mesh2D, rectangle_mesh
    m = rectangle_mesh(0, 3, 0, 1, 3 * n, n, names=dict(left="e", right="s", bottom="b", top="h"))
    P = m.points.copy()
    P[:, 0] += P[:, 1]
    if swirl:
        P[:, 1] += 1.0
    return Mesh2D(P, m.cells_as_lists(), {p.name: m.patch_face_nodes(p.name) for p in m.patches},
                  {p.name: p.type for p in m.patches})


def test_poiseuille_on_oblique_mesh_second_order():
    """Avant : « auto » ne corrigeait pas ce maillage ; ordre 0.9 en vitesse et 0.4 en pression."""
    err = []
    for n in (12, 24):
        m = _oblique_channel(n)
        prof = {"type": "inlet", "U": ["6*y*(1-y)", 0.0]}
        s = Solver2D(m, 0.02, {"e": prof, "s": prof, "b": {"type": "wall"}, "h": {"type": "wall"}})
        assert s.run_steady(max_iter=300, tol=1e-8)
        x, y = m.cell_centers.T
        dp = s.p + 12 * 0.02 * x
        err.append((np.sqrt(np.mean((s.U[:, 0] - 6 * y * (1 - y)) ** 2 + s.U[:, 1] ** 2)),
                    np.std(dp)))
    order = np.log2(np.array(err[0]) / np.array(err[1]))
    assert order[0] > 1.8 and order[1] > 1.6
    assert err[1][0] < 1.5e-3                                     # vitesse moyenne 1


def test_swirl_between_cylinders_on_oblique_mesh():
    """Taylor-Couette en rotation propre, u_θ imposée variable sur les frontières latérales
    obliques : mêmes compléments que la vitesse et les scalaires (oubliés pour u_θ)."""
    err = []
    for n in (16, 32):
        m = _oblique_channel(n, swirl=True)                       # rayons 1 et 2
        ut = "-y/3 + 4/(3*y)"
        side = {"type": "inlet", "U": [0.0, 0.0], "U_theta": ut}
        s = Solver2D(m, 0.1, {"e": side, "s": side, "b": {"type": "wall", "omega": 1.0},
                              "h": {"type": "wall"}}, axisymmetric=True, swirl=True)
        s.run_steady(max_iter=200, tol=1e-9)
        r = m.cell_centers[:, 1]
        err.append(np.sqrt(np.mean((s.scalars["U_theta"] - (-r / 3 + 4 / (3 * r))) ** 2)))
    assert np.log2(err[0] / err[1]) > 1.7


def test_rectangles_keep_plain_green_gauss():
    from microrans.fv2d.fvm import FVM
    from microrans.mesh2d import rectangle_mesh
    assert FVM(rectangle_mesh(0, 1, 0, 1, 8, 8, grading=(5.0, 20.0))).skew is None
    assert FVM(_oblique_channel(8)).skew is not None


def test_wall_friction_on_oblique_mesh_with_varying_wall_velocity():
    """Point d'arrêt U = (x, −y) au-dessus d'une paroi étirée U = (x, 0) : aucun frottement.
    (U_P − U_paroi)/d seul en affiche un de ν par unité de surface (mailles à 45°)."""
    m = _oblique_channel(12)
    out = {"type": "inlet", "U": ["x", "-y"]}
    s = Solver2D(m, 0.1, {"e": out, "s": out, "h": out, "b": {"type": "wall", "U": ["x", 0.0]}})
    assert s.run_steady(max_iter=300, tol=1e-8)
    assert abs(float(s.forces(["b"])["b"]["viscous"][0])) < 0.02 * 0.1 * 3.0
    assert np.median(np.abs(s.wall_shear("b")[1])) < 0.01 * 0.1       # coins exclus
