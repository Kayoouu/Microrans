"""C59 : champ lointain 2D corrigé de la vitesse induite par le corps."""
import copy

import numpy as np
import pytest

from microrans.fv2d.case import build_solver, run_case

CYL = {"mesh": {"type": "ogrid", "n_around": 48, "n_radial": 40, "first_height": 0.02},
       "bodies": [{"type": "circle", "center": [0.0, 0.0], "radius": 0.5, "name": "cylinder"}],
       "physics": {"nu": 0.05, "reference_velocity": 1.0},
       "initial": {"U": [1.0, 0.0]},
       "boundary": {"cylinder": {"type": "wall", "U": ["-1.0*y", "1.0*x"]},
                    "farfield": {"type": "farfield", "U": [1.0, 0.0]}},
       "solver": {"max_iter": 300, "tol": 1e-7}}


def spinning(tmp_path, R, n_radial, vortex=None, **physics):
    c = copy.deepcopy(CYL)
    c["mesh"].update(farfield_radius=R, n_radial=n_radial)
    c["physics"].update(physics)
    if vortex:
        c["boundary"]["farfield"]["vortex"] = vortex
    s = run_case(c, out_dir=tmp_path / f"{R}{vortex}{len(physics)}", verbose=False, plot=False)
    assert s["converged"]
    return s


def test_domain_effect_divided_by_three(tmp_path):
    """Cylindre tournant, Re = 20 : portance et traînée à R = 20 contre R = 320 (sans
    correction, C_d 4.1 % trop haut ; avec, 1.3 %)."""
    ref = spinning(tmp_path, 320.0, 58, "none")["cylinder"]
    without = spinning(tmp_path, 20.0, 38, "none")["cylinder"]
    s = spinning(tmp_path, 20.0, 38)
    err = {k: [abs(f[k] / ref[k] - 1.0) for f in (without, s["cylinder"])] for k in ("Cd", "Cl")}
    assert err["Cd"][0] > 0.035 and err["Cl"][0] > 0.012
    assert err["Cd"][1] < 0.4 * err["Cd"][0], err
    assert err["Cl"][1] < 0.6 * err["Cl"][0], err
    # Kutta-Joukowski et débit de source : C_l c U∞ / 2, C_d c U∞ / 2
    assert s["far_field"]["circulation"] == pytest.approx(0.5 * s["cylinder"]["Cl"], rel=1e-5)
    assert s["far_field"]["flow_rate"] == pytest.approx(0.5 * s["cylinder"]["Cd"], rel=1e-5)


def test_far_field_independent_of_axes(tmp_path):
    a = spinning(tmp_path, 20.0, 38)["cylinder"]
    b = spinning(tmp_path, 20.0, 38, angle_of_attack=37.0)["cylinder"]
    assert [b["Cd"], b["Cl"]] == pytest.approx([a["Cd"], a["Cl"]], rel=5e-4)


def test_imposed_values_are_a_vortex_and_a_source():
    """Débit sortant Q et circulation −Γ (portance vers +y : rotation horaire) sur la frontière,
    pression de Bernoulli."""
    c = copy.deepcopy(CYL)
    c["mesh"]["farfield_radius"] = 10.0
    s = build_solver(c)
    s.forces = lambda *a: {"cylinder": {"total": np.array([0.3, 0.5])}}
    s.far.update(s)
    faces = s.far.faces
    S = s.fvm.Sb[faces]
    U = s.U_fixed[faces]
    assert np.sum(U * S) == pytest.approx(0.3, rel=0.01)
    assert np.sum(U[:, 1] * S[:, 0] - U[:, 0] * S[:, 1]) == pytest.approx(-0.5, rel=0.01)
    assert s.p_fixed[faces] + 0.5 * np.sum(U ** 2, axis=1) == pytest.approx(0.5, abs=1e-12)


@pytest.mark.parametrize("change", [
    lambda c: c["boundary"]["farfield"].update(vortex="none"),
    lambda c: c["physics"].update(body_force=[0.1, 0.0]),
    lambda c: c["boundary"]["farfield"].update(type="inlet"),
])
def test_no_correction_when_it_does_not_apply(change):
    c = copy.deepcopy(CYL)
    change(c)
    assert build_solver(c).far is None


@pytest.mark.parametrize("mach", [0.0, 0.7])
def test_induced_velocity_solves_the_linearised_potential(mach):
    """(1 − M²) ∂u/∂x + ∂v/∂y = 0 et rotationnel nul hors de l'origine ; débit linéarisé 1 (source),
    circulation −1 (tourbillon) sur un cercle."""
    from microrans.fv2d.farfield import induced_velocity
    a = np.radians(25.0)
    e, up, b2 = np.array([np.cos(a), np.sin(a)]), np.array([-np.sin(a), np.cos(a)]), 1 - mach ** 2
    t = np.linspace(0.0, 2.0 * np.pi, 2001)[:-1]
    n = np.column_stack([np.cos(t), np.sin(t)])
    for G, Q in ((1.0, 0.0), (0.0, 1.0)):
        def uv(r):
            q = induced_velocity(r, e, G, Q, mach)
            return q @ e, q @ up
        h = 1e-4
        dx = [(p - m) / (2 * h) for p, m in zip(uv(2 * n + h * e), uv(2 * n - h * e))]
        dy = [(p - m) / (2 * h) for p, m in zip(uv(2 * n + h * up), uv(2 * n - h * up))]
        assert np.abs(b2 * dx[0] + dy[1]).max() < 1e-7
        assert np.abs(dx[1] - dy[0]).max() < 1e-7
        u, v = uv(2 * n)
        flow = 4.0 * np.pi * np.mean(b2 * u * (n @ e) + v * (n @ up))
        turn = 4.0 * np.pi * np.mean(v * (n @ e) - u * (n @ up))
        assert [flow, turn] == pytest.approx([Q, -G], abs=1e-9)


def test_unsteady_far_field_follows_filtered_forces():
    """Efforts filtrés sur R/U∞ : 1 − e⁻¹ après une traversée, pas de Δt visible."""
    c = copy.deepcopy(CYL)
    c["mesh"]["farfield_radius"] = 10.0
    out = []
    for n in (10, 100):
        s = build_solver(c)
        s.forces = lambda *a: {"cylinder": {"total": np.array([0.3, 0.5])}}
        for _ in range(n):
            s.far.update(s, s.far.crossing_time / n)
        out.append(s.far.circulation)
    assert out == pytest.approx([0.5 * (1.0 - np.exp(-1.0))] * 2, rel=1e-12)


def test_extruded_body_gets_the_same_far_field():
    """Maillage 2D extrudé entre deux plans de symétrie : mêmes valeurs imposées qu'en 2D, efforts
    divisés par l'envergure ; un effort sur une paroi normale à z : pas de correction."""
    values = []
    for dim in (2, 3):
        c = copy.deepcopy(CYL)
        c["mesh"]["farfield_radius"] = 10.0
        if dim == 3:
            c["mesh"]["extrude"] = {"nz": 1, "z1": 0.25}
            c["boundary"].update(back={"type": "symmetry"}, front={"type": "symmetry"})
            c["boundary"]["farfield"]["U"] = c["initial"]["U"] = [1.0, 0.0, 0.0]
            c["boundary"]["cylinder"]["U"] = ["-1.0*y", "1.0*x", 0.0]
        s = build_solver(c)
        F = np.array([0.3, 0.5, 0.0][:dim]) * (0.25 if dim == 3 else 1.0)
        s.forces = lambda *a, F=F: {"cylinder": {"total": F}}
        s.far.update(s)
        values.append(np.column_stack([s.U_fixed[s.far.faces][:, :2], s.p_fixed[s.far.faces]]))
    assert values[0] == pytest.approx(values[1], abs=1e-12)
    c["boundary"]["front"]["type"] = "wall"
    assert build_solver(c).far is None
