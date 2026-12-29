"""Assistant dans l'interface, hors écran : navigation depuis l'arbre, application
d'une proposition, diagnostic après calcul, résultat périmé."""
import os
import time

import pytest

pytest.importorskip("PySide6.QtWidgets", exc_type=ImportError)
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")


@pytest.fixture(scope="module")
def win(tmp_path_factory):
    from PySide6.QtWidgets import QApplication

    from microrans.gui.app import MainWindow
    app = QApplication.instance() or QApplication([])
    old = os.environ.get("MICRORANS_RESULTS")
    os.environ["MICRORANS_RESULTS"] = str(tmp_path_factory.mktemp("res"))
    w = MainWindow()
    w.quiet = True
    yield w
    assert "erreur interne" not in w.log_view.toPlainText()
    w.close()
    app.processEvents()
    if old is None:
        os.environ.pop("MICRORANS_RESULTS")
    else:
        os.environ["MICRORANS_RESULTS"] = old


def wait(win):
    from PySide6.QtWidgets import QApplication
    t0 = time.time()
    while (win.thread is not None or win.assistant._queue) and time.time() - t0 < 300:
        QApplication.processEvents()
        time.sleep(0.01)
    QApplication.processEvents()
    assert not win.errors


def state(win, key):
    return win.assistant.panel.root.find(key).state


def test_tree_opens_the_right_page(win):
    from microrans import assistant as A
    from microrans.cli import examples_dir
    win.open_case(examples_dir() / "cylindre_re20.toml")
    win.cfg["boundary"].pop("farfield")
    win.assistant.refresh()
    assert state(win, "cl.farfield") == A.TODO
    for key, page in (("fluide", 3), ("maillage", 2), ("etude.type", 5), ("calcul", 6),
                      ("maillage.proposition", 8), ("accueil", 0), ("maillage", 2)):
        win.assistant.go(key)
        assert win.pages.currentIndex() == page, key
    # frontière connue avant le maillage : ligne créée, condition supposée signalée
    win.assistant.go("cl.farfield")
    assert win.cfg["boundary"]["farfield"]["type"] == "farfield"
    win.assistant.refresh()
    assert state(win, "cl.farfield") == A.WARN
    assert win.bc_table.item(win.bc_table.currentRow(), 0).text() == "farfield"
    win.assistant.go("cl.farfield")                      # vue : confirmée
    win.assistant.refresh()
    assert state(win, "cl.farfield") == A.OK
    # liste d'origine toujours disponible
    win.assistant.toggle.setChecked(False)
    assert not win.nav.isHidden() and win.assistant.panel.isHidden()
    win.assistant.toggle.setChecked(True)
    assert win.nav.isHidden() and not win.assistant.panel.isHidden()


def test_rotating_hole(win):
    """Exemple 3D : proposition au niveau grossier (18 000 à 25 000 mailles), sans champ « Domaine » ; le cas modifié se maille."""
    from microrans.cli import examples_dir
    from microrans.mesh2d.builder import build_mesh
    a = win.assistant
    win.open_case(examples_dir() / "trou_radial_tournant_3d.toml")
    a.refresh()
    a.go("rotation")
    assert win.pages.currentIndex() == 3
    a.go("maillage.proposition")
    p = a.mesh_page
    assert p.level.currentData() == "grossier" and not p.domain.isEnabled() and p.proposal.ok
    assert 15000 < p.proposal.cells < 25000 and "heures" in p.info.text()
    p.apply()
    assert build_mesh(win.cfg).n_cells == p.proposal.cells
    win.open_case(examples_dir() / "cylindre_re20.toml")
    a.go("maillage.proposition")
    assert p.level.currentData() == "normal" and p.domain.isEnabled()


def test_apply_run_diagnose_then_stale(win):
    from microrans import assistant as A
    from microrans.cli import examples_dir
    from microrans.gui.widgets import set_combo
    win.open_case(examples_dir() / "cylindre_re20.toml")
    before = dict(win.cfg["mesh"])
    a = win.assistant
    a.go("maillage.proposition")
    set_combo(a.mesh_page.level, "grossier")
    a.mesh_page.refresh()
    a.mesh_page.apply()
    assert win.cfg["mesh"]["n_around"] == 48 and win.cfg["mesh"]["farfield_radius"] == 40.0
    a.mesh_page.undo()
    assert {k: win.cfg["mesh"][k] for k in before} == before
    a.mesh_page.refresh()
    a.mesh_page.apply()
    win.run_2d()
    wait(win)
    assert win.pages.currentIndex() == 9                     # diagnostic ouvert
    f = {x.rule: x for x in a.findings}
    assert f["convergence"].state == f["domaine"].state == A.OK
    assert f["gci"].state == A.WARN and state(win, "calcul") == A.OK
    # écoulement probablement instationnaire : correction appliquée au cas
    win.cfg["physics"]["reynolds"] = 100
    win.load_cfg(win.cfg)
    a.refresh()
    assert state(win, "calcul") == state(win, "resultats") == A.STALE
    assert state(win, "etude.type") == A.WARN
    bad = next(x for x in A.diagnose(win.cfg, win.summary) if x.rule == "instationnaire")
    a.apply_fix(bad)
    assert win.cfg["solver"]["mode"] == "transient" and win.cfg["solver"]["dt"] == 0.05
    assert win.pages.currentIndex() == 5
    # autre cas ouvert : plus de résultat à diagnostiquer
    win.open_case(examples_dir() / "cavite_re100.toml")
    a.refresh()
    assert a.summary is None and state(win, "resultats") == A.NONE
