"""Réglages acceptés mais ignorés dans le contexte du cas : signalés (C44, unused.py)."""
import copy
from pathlib import Path

import numpy as np
import pytest

from microrans.fv2d.validate import check_case
from microrans.tomlio import loads as toml_loads

EX = Path(__file__).resolve().parent.parent / "microrans" / "examples"


def _ex(name, **sections):
    c = toml_loads((EX / f"{name}.toml").read_text(encoding="utf-8"))
    for s, v in sections.items():
        c.setdefault(s, {}).update(v)
    return c


def _bc(name, patch, **spec):
    c = _ex(name)
    c["boundary"][patch].update(spec)
    return c


CASES = [
    # thermique, rotation, scalaires : la section qui les calcule manque
    (_bc("cavite_re100", "lid", T=1.0), "[boundary.lid] T : sans effet, la température"),
    (_bc("cylindre_re20", "cylinder", omega=2.0), "Cylindre tournant dans le plan"),
    (_bc("melange_deux_courants", "outlet", scalars={"cc": 1.0}), "cc inconnu(s), sans effet"),
    # clés d'un autre type de frontière
    (_bc("cylindre_re20", "cylinder", p=1.0), "p : sans effet pour une frontière « wall »"),
    (_bc("plaque_plane_sa", "outlet", U=[1.0, 0.0]), "U : sans effet pour une frontière « outlet »"),
    (_bc("plaque_plane_sa", "inlet", profile="parabolic"), "l'entrée reste uniforme"),
    (_bc("plaque_plane_sa", "inlet", flow_rate=0.1), "U : ignoré, flow_rate est donné aussi"),
    # modèle ou loi non choisis
    (_ex("cavite_re100", turbulence={"intensity": 0.05}), None),       # laminar écrit : voulu
    (_ex("plaque_plane_sa", physics={"viscosity": {"K": 0.01, "n": 0.7}}),
     "[physics.viscosity] K, n : sans effet, fluide newtonien"),
    (_ex("sang_carreau_artere", physics={"viscosity": {**_ex("sang_carreau_artere")["physics"][
        "viscosity"], "tau_y": 0.1}}), "tau_y : sans effet pour la loi carreau"),
    (_ex("cylindre_re20", physics={"reference_area": 2.0}), "reference_area : sans effet en 2D"),
    (_ex("cavite_re100", physics={"model": "sst", "model_options": {"buoyancy_production": True}}),
     "buoyancy_production : sans effet sans flottabilité"),
    (_ex("cavite_re100", output={"average_from": 1.0}), "average_from : sans effet en stationnaire"),
    (_ex("cavite_re100", initial={"restart_mode": "fields"}), "sans fichier de reprise"),
    # compressible
    (_ex("compressible_naca0012_transsonique", flow={"reynolds": 1e6}),
     "[flow] reynolds : sans effet, viscosity = \"inviscid\""),
    (_ex("compressible_plaque_laminaire", flow={"mu": 1e-3}), "[flow] mu : ignoré, reynolds"),
    (_ex("compressible_naca0012_transsonique", flow={"velocity": [200.0, 0.0]}),
     "[flow] mach : ignoré, velocity"),
    (_bc("compressible_naca0012_transsonique", "airfoil", T=300.0),
     "T : sans effet pour une frontière « slip_wall »"),
]


@pytest.mark.parametrize("cfg, expected", CASES, ids=[str(e)[:40] for _, e in CASES])
def test_ignored_setting_is_reported(cfg, expected):
    w = "\n".join(check_case(cfg, base_dir=EX))
    assert expected in w if expected else w == ""


def test_other_ignored_settings():
    def warn(c):
        return "\n".join(check_case(c, base_dir=EX))
    c = _ex("cavite_re100", solver={"dt": 0.01, "t_end": 5.0})
    assert warn(c) == ""                                   # mode = "steady" écrit : voulu
    del c["solver"]["mode"]
    assert "[solver] dt, t_end : sans effet, le calcul est stationnaire" in warn(c)
    c = _ex("cavite_re100", turbulence={"intensity": 0.05})
    del c["physics"]["model"]
    assert "[turbulence] : sans effet, le calcul est laminaire" in warn(c)
    c = _ex("eolienne_disque_actuateur")
    c["actuator_disk"][0]["thrust"] = 0.4                  # pousse, malgré mode = "turbine"
    w = warn(c)
    assert "mode : sans effet avec thrust" in w and "thrust_coefficient : ignoré" in w
    c = _ex("naca0012_sa")
    c["bodies"][0]["center"] = [0.5, 0.0]
    assert "center : sans effet pour une forme « naca »" in warn(c)
    assert "position : translate" in warn(c)
    c = _ex("naca0012_sa")
    far = next(b for b in c["boundary"].values() if b["type"] == "farfield")
    c["physics"].pop("angle_of_attack", None)
    far["U"] = [float(np.cos(0.1)), float(np.sin(0.1))]
    assert "pas la traînée et la portance" in warn(c)


def _naca(**kw):
    c = _ex("compressible_naca0012_transsonique")
    c["mesh"].update(n_around=48, n_radial=16)
    c["physics"].pop("angle_of_attack")
    c["flow"].pop("mach")
    c["solver"].update(max_iter=60, tol=1e-12, monitor_tol=1e-12)
    for s, v in kw.items():
        c[s].update(v)
    return c


def test_compressible_velocity_follows_the_incidence(tmp_path):
    """Écoulement donné par velocity : l'incidence tourne l'écoulement et les axes de Cd et Cl
    (avant : les axes seuls, C_l nul) ; vitesse inclinée sans incidence : axes vent aussi
    (avant : traînée négative). Mêmes efforts que mach + angle_of_attack."""
    from microrans.fv2d.case import run_case
    V = 0.5 * np.sqrt(1.4 * 287.058 * 288.15)
    a = np.radians(2.0)

    def run(c, i):
        s = run_case(c, out_dir=tmp_path / str(i), verbose=False, plot=False)["airfoil"]
        return np.array([s["Cd"], s["Cl"]])
    ref = run(_naca(flow={"mach": 0.5}, physics={"angle_of_attack": 2.0}), 0)
    assert ref[1] > 0.1
    turned = run(_naca(flow={"velocity": [V, 0.0]}, physics={"angle_of_attack": 2.0}), 1)
    inclined = run(_naca(flow={"velocity": [V * np.cos(a), V * np.sin(a)]}), 2)
    np.testing.assert_allclose(turned, ref, rtol=1e-6)
    np.testing.assert_allclose(inclined, ref, rtol=1e-6)


def test_compressible_farfield_short_names(tmp_path):
    """p, T et U du champ lointain compressible : mêmes effets que pressure, temperature et
    velocity (reference_cas.md ; avant : ignorés sans message)."""
    from microrans.fv2d.compressible_case import build_compressible_solver
    base = _naca(flow={"mach": 0.5}, physics={"angle_of_attack": 2.0})
    states = []
    for keys in (("pressure", "temperature", "velocity"), ("p", "T", "U")):
        c = copy.deepcopy(base)
        c["boundary"]["farfield"].update(zip(keys, (5e4, 250.0, [100.0, 0.0])))
        s = build_compressible_solver(c)
        states.append(s.bc_state[:, s.patch_slices["farfield"]][:, 0])
    np.testing.assert_array_equal(states[0], states[1])
    r, u, v, p = states[1]
    assert p == pytest.approx(5e4) and p / r / 287.058 == pytest.approx(250.0)
    assert np.degrees(np.arctan2(v, u)) == pytest.approx(2.0)


def test_flow_rate_cannot_be_inclined():
    c = _bc("plaque_plane_sa", "inlet", flow_rate=0.1)
    del c["boundary"]["inlet"]["U"]
    c["physics"]["angle_of_attack"] = 2.0
    from microrans.fv2d.case import _apply_incidence
    with pytest.raises(ValueError, match="flow_rate : débit normal à la frontière"):
        _apply_incidence(c)
