"""[solver] algorithm = "auto" (défaut) : couplé en 2D, SIMPLEC là où il n'apporte rien ou
n'existe pas, repli sur SIMPLEC si le couplé diverge."""
import numpy as np
import pytest

from microrans.fv2d import Settings, Solver2D
from microrans.fv2d import solver as S
from microrans.mesh2d import channel_mesh, rectangle_mesh

WALLS = {"lid": {"type": "wall", "U": [1.0, 0.0]}, "walls": {"type": "wall"}}


def _cavity(n=12, settings=None, **kw):
    m = rectangle_mesh(0, 1, 0, 1, n, n, names={"left": "walls", "right": "walls",
                                                "bottom": "walls", "top": "lid"})
    return Solver2D(m, 0.01, WALLS, settings=settings, reference_velocity=1.0, **kw)


def test_choice(monkeypatch):
    """Couplé en 2D ; SIMPLEC avec flottabilité, transition, relax_p imposé, gros maillage."""
    default = Settings()
    s = _cavity(settings=default)
    assert s.settings.algorithm == "coupled" and s.settings.relax_U == 1.0
    assert default.algorithm == "auto" and default.relax_U is None      # réglages non modifiés
    hot = {"Pr": 0.71, "beta": 1.0, "gravity": (0.0, -1.0)}
    for kw, why in (({"energy": hot}, "flottabilité"), ({"model": "sst_gamma"}, "transition"),
                    ({"settings": Settings(relax_p=0.3)}, "relax_p")):
        s = _cavity(**kw)
        assert s.settings.algorithm == "SIMPLEC" and why in s.algorithm_choice
    assert _cavity(energy={"Pr": 0.71}).settings.algorithm == "coupled"       # sans flottabilité
    monkeypatch.setattr(S, "AUTO_COUPLED_MAX", 100)
    assert "mailles" in _cavity().algorithm_choice
    for a in ("SIMPLE", "SIMPLEC", "coupled"):                          # demandé : respecté
        s = _cavity(settings=Settings(algorithm=a))
        assert s.settings.algorithm == a and s.algorithm_choice is None


def test_3d_uses_simplec():
    from microrans.mesh3d import box_mesh
    m = box_mesh(0, 1, 0, 1, 0, 1, 3, 3, 3)
    s = Solver2D(m, 0.1, {p.name: {"type": "wall"} for p in m.patches}, reference_velocity=1.0)
    assert s.settings.algorithm == "SIMPLEC" and "3D" in s.algorithm_choice


def test_same_solution_as_simplec():
    a, b = _cavity(24), _cavity(24, Settings(algorithm="SIMPLEC"))
    assert a.run_steady(tol=1e-8, max_iter=200) and b.run_steady(tol=1e-8, max_iter=3000)
    assert a.iterations < b.iterations / 4
    assert np.abs(a.U - b.U).max() < 1e-6


def test_falls_back_to_simplec_when_coupled_diverges(monkeypatch, capsys):
    """Cylindre hybride SST, Re = 1e5 : le couplé diverge à la 3e itération. Divergence
    simulée ici : reprise depuis l'état initial, résultat du SIMPLEC direct au bit près."""
    from microrans.fv2d import coupled
    real, calls = coupled.coupled_step, []

    def step(s, *a, **k):
        real(s, *a, **k)
        calls.append(1)
        if len(calls) >= 3:
            s.U[0, 0] = np.nan
    monkeypatch.setattr(coupled, "coupled_step", step)
    a = _cavity(model="sa")
    assert a.run_steady(max_iter=40, tol=1e-12, verbose=True) is False
    assert "avec SIMPLEC" in capsys.readouterr().out
    assert a.settings.algorithm == "SIMPLEC" and "itération 3" in a.algorithm_choice
    b = _cavity(model="sa", settings=Settings(algorithm="SIMPLEC"))
    b.run_steady(max_iter=40, tol=1e-12)
    assert np.array_equal(a.U, b.U) and np.array_equal(a.p, b.p)
    assert np.array_equal(a.state["nu_tilde"], b.state["nu_tilde"])
    assert [h["iteration"] for h in a.history] == list(range(1, 41))
    assert a.iterations_total == 40 and a.settings.relax_U == b.settings.relax_U
    # demandé explicitement : divergence signalée, pas contournée ; message en français
    # (avant : « Factor is exactly singular », levé par la turbulence avant le contrôle)
    calls.clear()
    c = _cavity(model="sa", settings=Settings(algorithm="coupled"))
    with pytest.raises(FloatingPointError, match="a divergé à l'itération 3"):
        c.run_steady(max_iter=40, tol=1e-12)


def test_periodic_channel_sa_uses_a_physical_pseudo_time_step():
    """Canal périodique poussé par une force, SA, Re_τ = 1000 : couplé seul, résidu bloqué à
    6e-3 après 1 500 itérations. Pas de pseudo-temps h / u_τ (ici 1) : 212 itérations."""
    walls = {"bottom": {"type": "wall"}, "top": {"type": "wall"}}

    def channel(model="sa", force=1.0, **kw):
        return Solver2D(channel_mesh(1.0, 2.0, 2, 96, first_height=5e-4), 1e-3, walls,
                        model=model, body_force=(force, 0.0), initial_U=(15.0, 0.0),
                        turbulence_inflow={"intensity": 0.05, "viscosity_ratio": 50.0},
                        settings=Settings(**kw))
    s = channel()
    assert s.settings.pseudo_dt == pytest.approx(1.0) and "pseudo-temps" in s.algorithm_choice
    assert channel(force=4.0).settings.pseudo_dt == pytest.approx(0.5)
    assert s.run_steady(max_iter=400, tol=1e-7)
    ub = np.sum(s.U[:, 0] * s.mesh.cell_volumes) / s.mesh.cell_volumes.sum()
    assert ub == pytest.approx(19.817, abs=0.01)
    for other in (channel("sst"), channel(relax_U=0.9), channel(pseudo_cfl=100.0),
                  channel(algorithm="coupled")):                      # réglages respectés
        assert other.settings.pseudo_dt is None
