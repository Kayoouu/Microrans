"""ω transporté sous la forme g = 1/√ω et ν_t aux faces près des parois (C66)."""
import numpy as np
import pytest

from microrans.cli import examples_dir
from microrans.fv2d.case import build_solver
from microrans.fv2d.solver import Settings, Solver2D, Step2D
from microrans.mesh2d.blocks import grading_for_first_cell, rectangle_mesh
from microrans.mesh2d.builder import load_config
from microrans.mesh3d import box_mesh


def pipe(n, y1, model):
    """Tuyau établi, Re_τ = 265, chauffé, n mailles dans le rayon, y1 : y⁺ de la 1re maille (centre) ; débit, Nusselt."""
    nu, h = 1.0 / 265.0, 2.0 * y1 / 265.0
    m = rectangle_mesh(0, 0.2, 0, 1, 2, n, grading=(1.0, 1.0 / grading_for_first_cell(n, h)),
                       names={"left": "inlet", "right": "outlet", "bottom": "axis", "top": "wall"},
                       periodic=[("inlet", "outlet")])
    s = Solver2D(m, nu, {"axis": {"type": "axis"}, "wall": {"type": "wall", "T": 0.0}}, model=model,
                 axisymmetric=True, body_force=(2.0, 0.0), reference_velocity=14.0, initial_U=(14.0, 0.0),
                 energy={"Pr": 0.7, "source": 1.0}, settings=Settings(max_iter=2000, tol=1e-7))
    assert s.run_steady()
    V, U = np.asarray(s.fvm.V), s.U[:, 0]
    return V @ U / V.sum(), 0.7 / (nu * (V @ (U * s.T)) / (V @ U)), s


@pytest.mark.parametrize("model", ["sst", "kw"])
def test_flow_and_heat_do_not_depend_on_the_first_cell(model):
    """13 mailles à y⁺ = 1.4 : débit et Nusselt du maillage fin à 0.5 % (avant : + 5.5 % et − 5.0 %)."""
    fine, coarse = pipe(80, 0.2, model), pipe(13, 1.4, model)
    assert coarse[0] == pytest.approx(fine[0], rel=5e-3)
    assert coarse[1] == pytest.approx(fine[1], rel=5e-3)
    s = fine[2]                                   # sous-couche visqueuse : ω = 6ν/(β y²) (avant : + 39 % à y⁺ = 1)
    y, w = s.mesh.wall_distance, s.state["omega"]
    r = w * getattr(s.model, "beta1", 0.0708) * y ** 2 / (6.0 * s.nu)
    assert r[y * 265.0 < 2.0] == pytest.approx(1.0, abs=0.01)


def test_flat_plate_drag_does_not_depend_on_the_first_cell():
    """Plaque plane SST, 1re maille à y⁺ = 0.9 puis 0.11 : même traînée à 0.5 % (avant : 4.8 % d'écart). Le puits
    en |∇g|², explicite, faisait osciller ω sans fin au bord d'attaque du second maillage."""
    path = examples_dir() / "plaque_plane_sa.toml"
    drag = []
    for f, ny in ((0.5, 42), (4.0, 52)):
        c = load_config(path)
        c["physics"]["model"] = "sst"
        for b in c["mesh"]["blocks"]:
            b["cells"], b["grading"][1] = [b["cells"][0] // 2, ny], 30000.0 * f
        s = build_solver(c, path.parent, verbose=False)
        assert s.run_steady(max_iter=600)
        sl = s.patch_slices["plate"]
        drag.append(np.abs(s.wall_shear("plate")[1]) @ s.fvm.magSb[sl])
    assert drag[0] == pytest.approx(drag[1], rel=5e-3)


def test_sa_flow_with_a_first_cell_at_y_plus_3():
    """ν_t aux faces interpolée en puissance de y : débit à 1 % (linéaire : − 4.8 %)."""
    assert pipe(26, 3.0, "sa")[0] == pytest.approx(pipe(80, 0.2, "sa")[0], rel=1e-2)


@pytest.mark.parametrize("dim", [2, 3])
def test_omega_stays_below_its_neighbours(dim):
    """Sans source, la diffusion ne crée pas de maximum de ω. −3Γ|∇g|²/g calculé avec le gradient des faces,
    non nul à un minimum de g, vidait la maille : ω infini dans le sillage d'un NACA 0012 en k-ω."""
    if dim == 2:
        m = rectangle_mesh(0, 1, 0, 1, 16, 4, periodic=[("bottom", "top")])
    else:
        m = box_mesh(0, 1, 0, 1, 0, 1, 16, 4, 4, periodic=[("bottom", "top"), ("back", "front")])
    ends = {p.name: {"type": "outlet"} for p in m.patches}
    s = Solver2D(m, 1.0, ends, model="kw", reference_velocity=1.0, settings=Settings())
    i = np.floor(m.cell_centers[:, 0] * 16).astype(int)
    w = np.where(i < 8, 1.0, 1e-4)
    w[i == 7] = 1.21                              # g : … 1, 0.91, 100 … : minimum au bord d'un saut
    s.state["omega"] = w
    zero = np.zeros(m.n_cells)
    for _ in range(30):
        s.state["omega"] = Step2D(s, 0.0, {}, 0.9).solve("omega", zero + 1.0, zero, zero, model=s.model)
        assert s.state["omega"].max() <= 1.21 * (1 + 1e-6)


def test_omega_decay_is_second_order_in_time():
    """Turbulence homogène : ω = ω₀/(1 + βω₀t), exact ; BDF2 sur g : ordre 2."""
    m = rectangle_mesh(0, 1, 0, 1, 2, 2, periodic=[("left", "right"), ("bottom", "top")])
    err = []
    for n in (20, 40, 80):
        s = Solver2D(m, 1e-3, {}, model="kw", reference_velocity=1.0,
                     settings=Settings(time_scheme="backward", n_outer=3))
        s.state["omega"][:], s.state["k"][:] = 10.0, 1.0
        s.run_transient(2.0 / n, 2.0)
        exact = 10.0 / (1.0 + s.model.beta * 10.0 * 2.0)
        err.append(abs(float(s.state["omega"][0]) / exact - 1.0))
    assert err[1] < 1e-3
    assert err[0] / err[1] > 3.0 and err[1] / err[2] > 3.0


def half_channel(model, triangles):
    """Demi-canal périodique, Re_τ = 395, 16 couches de y₁⁺ = 1, 4 mailles de 40 unités de paroi en x ; vitesse débitante.
    triangles : chaque rectangle coupé en deux (allongés de 20 fois à la paroi)."""
    from microrans.mesh2d import Mesh2D
    from microrans.mesh2d.blocks import grading_distribution
    nx, ny = 4, 16
    y = grading_distribution(ny, grading_for_first_cell(ny, 2.0 / 395.0))
    X, Y = np.meshgrid(np.linspace(0, 0.4, nx + 1), y, indexing="ij")
    k = np.arange(X.size).reshape(X.shape)
    cells = []
    for i in range(nx):
        for j in range(ny):
            a, b, c, d = k[i, j], k[i + 1, j], k[i + 1, j + 1], k[i, j + 1]
            cells += ([[a, b, c, d]] if not triangles else [[a, b, c], [a, c, d]] if (i + j) % 2 == 0
                      else [[a, b, d], [b, c, d]])
    m = Mesh2D(np.column_stack([X.ravel(), Y.ravel()]), cells,
               {"wall": np.column_stack([k[:-1, 0], k[1:, 0]]), "sym": np.column_stack([k[:-1, -1], k[1:, -1]]),
                "in": np.column_stack([k[0, :-1], k[0, 1:]]), "out": np.column_stack([k[-1, :-1], k[-1, 1:]])},
               {"wall": "wall", "sym": "symmetry"}, periodic=[("in", "out")])
    s = Solver2D(m, 1 / 395.0, {"wall": {"type": "wall"}, "sym": {"type": "symmetry"}}, model=model, body_force=(1.0, 0.0),
                 reference_velocity=17.0, initial_U=(17.0, 0.0), settings=Settings(max_iter=1000, tol=1e-5))
    assert s.run_steady()
    return np.asarray(s.fvm.V) @ s.U[:, 0] / np.asarray(s.fvm.V).sum()


@pytest.mark.parametrize("model", ["sst", "kw"])
def test_flat_triangles_keep_the_flow_rate(model):
    """C71 : la borne de |∇g| (C66) effaçait 3Γ|∇g|²/g sur des triangles aplatis : débit −23 % (SST), −26 % (k-ω)."""
    assert half_channel(model, True) == pytest.approx(half_channel(model, False), rel=0.08)
