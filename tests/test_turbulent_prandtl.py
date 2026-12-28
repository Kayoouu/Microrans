"""Prandtl turbulent variable (C67) : formules publiées, Nusselt d'un tuyau contre une DNS, tous les chemins de calcul."""
import math

import numpy as np
import pytest

from microrans.fv2d import Settings, Solver2D
from microrans.fv2d.validate import check_case
from microrans.mesh2d import rectangle_mesh
from microrans.mesh2d.blocks import grading_for_first_cell

DNS = {0.025: 12.6, 1.0: 119.9}           # Nu, tuyau, Re_b = 44 000, Re_τ = 1 138 (arXiv 2403.17689, tableau 2, UIH)


def _pipe(model="sst", ret=1138.0, n=48, y1=0.4, scale=1.0, **energy):
    """Tuyau établi axisymétrique (R = 1), source de chaleur uniforme, paroi à T = 0 ; scale : unité de vitesse."""
    h, u = 2 * y1 / ret, scale
    m = rectangle_mesh(0, 0.2, 0, 1, 2, n, grading=(1.0, 1.0 / grading_for_first_cell(n, h)), periodic=[("inlet", "outlet")],
                       names={"left": "inlet", "right": "outlet", "bottom": "axis", "top": "wall"})
    return Solver2D(m, u / ret, {"axis": {"type": "axis"}, "wall": {"type": "wall", "T": 0.0}}, model=model, axisymmetric=True,
                    body_force=(2.0 * u * u, 0.0), reference_velocity=18.0 * u, initial_U=(18.0 * u, 0.0),
                    energy={"source": 1.0 * u, **energy}, settings=Settings(max_iter=3000, tol=1e-7))


def _nusselt(s, wall="wall"):
    w = np.asarray(s.fvm.V) * s.U[:, 0]
    return -2 * float(np.mean(s.wall_heat_flux(wall)[1])) * s.energy["Pr"] / s.nu / float(w @ s.T / w.sum())


@pytest.mark.parametrize("model", ["sst", "sa"])
def test_pipe_nusselt_against_dns(model):
    """Pr = 1 : +8.4 % (SST) et +6.4 % (SA) avec Pr_t = 0.85 partout, à frottement juste à 2 % près."""
    s = _pipe(model, Pr=1.0)
    assert s.run_steady()
    assert _nusselt(s) == pytest.approx(DNS[1.0], rel=0.03)
    assert s.energy["Pr_t"] == "kays-crawford"
    # bilan : tout ce que produit la source sort par la paroi
    q = s.wall_heat_flux("wall")[1]
    assert float(q @ s.fvm.magSb[s.patch_slices["wall"]]) == pytest.approx(-float(np.sum(s.fvm.V)), rel=1e-4)


def test_liquid_metal_nusselt_with_kays():
    s = _pipe("kw", Pr=0.025, Pr_t="kays")
    assert s.run_steady()
    assert _nusselt(s) == pytest.approx(DNS[0.025], rel=0.05)       # +27 % avec 0.85


def test_a_number_is_applied_everywhere_and_k_epsilon_keeps_085():
    s, d = _pipe(Pr_t=0.9), _pipe("ke")
    assert (s.energy["Pr_t"], d.energy["Pr_t"]) == (0.9, 0.85)
    from microrans.fv2d.turbulent_prandtl import eddy_diffusivity
    nut = np.array([0.0, 1e-9, 1e-3, 3.0])
    assert np.array_equal(eddy_diffusivity(nut, 0.9, 1e-5, np), nut / 0.9)


@pytest.mark.parametrize("pe", [1e-6, 0.03, 1.0, 40.0, 3e3])
def test_formulas_are_the_published_ones(pe):
    """Forme compacte du code contre l'équation 5 de NASA 20160010069 ; à Pe_t grand, celle-ci est une différence de
    grands nombres (arrondi ≈ 1e-16 Pe_t²)."""
    from microrans.fv2d.turbulent_prandtl import eddy_diffusivity
    c, p = 0.3 * pe, 0.85
    ref = 1 / (2 * p) + c / math.sqrt(p) - c * c * (1 - math.exp(-1 / (c * math.sqrt(p))))
    at = eddy_diffusivity(np.array([pe]), "kays-crawford", 1.0, np)[0]
    assert at / pe == pytest.approx(ref, rel=1e-11 + 1e-15 * c * c)
    assert eddy_diffusivity(np.array([pe]), "kays", 1.0, np)[0] / pe == pytest.approx(1 / (0.85 + 0.7 / pe), rel=1e-14)


@pytest.mark.parametrize("law", ["kays-crawford", "kays"])
def test_formula_limits_and_zero_diffusivity(law):
    from microrans.fv2d.turbulent_prandtl import eddy_diffusivity
    nut = np.geomspace(1e-14, 1e12, 400)
    prt = nut / eddy_diffusivity(nut, law, 1.0, np)
    assert np.all(np.diff(prt) <= 1e-15) and prt[-1] == pytest.approx(0.85, rel=1e-9)
    assert eddy_diffusivity(np.zeros(3), law, 1.0, np).tolist() == [0.0, 0.0, 0.0]
    np.testing.assert_allclose(eddy_diffusivity(nut, law, 0.0, np), nut / 0.85)            # scalaire sans diffusion


def test_result_does_not_depend_on_the_velocity_unit():
    a, b = _pipe(n=24, y1=1.0), _pipe(n=24, y1=1.0, scale=4.0 ** 6)
    for s in (a, b):
        s.run_steady(max_iter=60, tol=1e-14)
    assert np.array_equal(a.T, b.T)


def test_steady_solution_is_also_the_transient_one():
    """PIMPLE repart de la solution stationnaire et n'en bouge pas : même Pr_t dans les deux algorithmes."""
    s = _pipe(n=32, y1=0.6)
    assert s.run_steady(tol=1e-9)
    T = s.T.copy()
    s.settings.n_outer = 2
    s.run_transient(0.01, 0.1)
    np.testing.assert_allclose(s.T, T, rtol=1e-5)


def test_scalar_with_the_formula_equals_temperature_in_3d():
    """Quart de conduite carrée : T et un scalaire de même diffusivité et de même loi sont égaux, bilans exacts."""
    from microrans.mesh3d import box_mesh
    g = grading_for_first_cell(10, 4.0 / 230)
    wall, sym = {"type": "wall", "T": 0.0, "scalars": {"c": 0.0}}, {"type": "symmetry"}
    m = box_mesh(0, 0.2, 0, 1, 0, 1, 2, 10, 10, grading=(1.0, g, g), periodic=[("inlet", "outlet")],
                 names={"left": "inlet", "right": "outlet", "bottom": "w1", "top": "s1", "back": "w2", "front": "s2"},
                 types={"w1": "wall", "w2": "wall", "s1": "symmetry", "s2": "symmetry"})
    s = Solver2D(m, 1 / 230, {"w1": wall, "w2": wall, "s1": sym, "s2": sym}, model="sst", body_force=(2.0, 0.0, 0.0),
                 initial_U=(15.0, 0.0, 0.0), reference_velocity=15.0, energy={"Pr": 0.71, "source": 1.0},
                 scalars={"c": {"schmidt": 0.71, "Sc_t": "kays-crawford", "source": 1.0}})
    s.run_steady(max_iter=400, tol=1e-7)
    assert s.nut.max() > 5 * s.nu
    np.testing.assert_allclose(s.scalars["c"], s.T, rtol=1e-4)
    f = s.scalar_fluxes("c")
    assert f["w1"]["flux"] + f["w2"]["flux"] == pytest.approx(f["source_total"], rel=1e-3)
    q = sum(float(s.wall_heat_flux(w)[1] @ s.fvm.magSb[s.patch_slices[w]]) for w in ("w1", "w2"))
    assert -q == pytest.approx(f["source_total"], rel=1e-3)


def _case(**energy):
    return {"mesh": {"type": "rectangle", "x0": 0, "x1": 0.2, "y0": 0, "y1": 2.0, "nx": 2, "ny": 16,
                     "periodic": [["left", "right"]]},
            "physics": {"nu": 1 / 180, "model": "sst", "body_force": [1.0, 0.0], "reference_velocity": 15.0},
            "initial": {"U": [15.0, 0.0]}, "energy": energy, "solver": {"max_iter": 3},
            "boundary": {"bottom": {"type": "wall", "T": 0.0}, "top": {"type": "wall", "T": 1.0}},
            "scalars": {"c": {"schmidt": 1.0}}, "output": {"checkpoint": False}}


@pytest.mark.parametrize("value", ["kay", 0, -0.85, True, [0.85], float("nan")])
def test_bad_value_is_refused_with_the_names(value):
    c = _case(Pr=0.71, Pr_t=value)
    c["scalars"]["c"]["Sc_t"] = value
    with pytest.raises(ValueError) as e:
        check_case(c)
    text = str(e.value)
    assert "[energy] Pr_t" in text and "[scalars.c] Sc_t" in text and '"kays-crawford"' in text


def test_summary_tells_the_law_and_warns_for_liquid_metals(tmp_path):
    from microrans.fv2d.case import run_case
    from microrans.fv2d.report import summary_text
    r = run_case(_case(Pr=0.71), out_dir=tmp_path / "a", verbose=False, plot=False)
    assert r["turbulent_prandtl"] == "kays-crawford" and "Prandtl turbulent : Kays-Crawford" in summary_text(r)
    assert not any("métal liquide" in w for w in r.get("warnings", []))
    r = run_case(_case(Pr=0.02), out_dir=tmp_path / "b", verbose=False, plot=False)
    assert any("métal liquide" in w for w in r["warnings"])
    r = run_case(_case(Pr=0.02, Pr_t=0.85), out_dir=tmp_path / "c", verbose=False, plot=False)
    assert "0.85 partout" in summary_text(r) and not any("métal liquide" in w for w in r.get("warnings", []))


def test_k_epsilon_without_the_key_is_the_085_case(tmp_path):
    """k-ε part d'un calcul SST : ce départ doit garder le 0.85 de k-ε (sinon T changeait de 5e-9)."""
    from microrans.fv2d.case import run_case
    T = []
    for k, energy in enumerate(({"Pr": 0.71}, {"Pr": 0.71, "Pr_t": 0.85})):
        c = _case(**energy)
        c["physics"]["model"] = "ke"
        c["solver"]["max_iter"] = 12
        T.append(run_case(c, out_dir=tmp_path / str(k), verbose=False, plot=False, return_solver=True)[1].T)
    assert np.array_equal(*T)
