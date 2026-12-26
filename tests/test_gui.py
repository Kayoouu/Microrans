"""Interface graphique : auto-test complet hors écran (maillage, calcul, tracés)."""
import os
import subprocess
import sys

import pytest

pytest.importorskip("PySide6.QtWidgets", exc_type=ImportError)


def test_gui_selftest(tmp_path):
    env = dict(os.environ, QT_QPA_PLATFORM="offscreen", MICRORANS_RESULTS=str(tmp_path))
    shot = tmp_path / "gui.png"
    r = subprocess.run([sys.executable, "-m", "microrans.gui", "--selftest", str(shot)],
                       env=env, capture_output=True, text=True, timeout=600)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "SELFTEST OK" in r.stdout
    assert shot.exists()


def test_selftest_error_ends_the_process(tmp_path):
    """Auto-test : une erreur imprévue ouvrait une boîte de dialogue que personne ne ferme ; le
    processus restait bloqué (CI, exécutable) au lieu d'échouer."""
    code = ("import sys; sys.argv = ['microrans-gui', '--selftest', 'x.png']\n"
            "from microrans.gui import _install_crash_log\n_install_crash_log()\n"
            "from PySide6.QtWidgets import QApplication\napp = QApplication(sys.argv[:1])\n"
            "raise RuntimeError('essai')\n")
    env = dict(os.environ, QT_QPA_PLATFORM="offscreen", MICRORANS_RESULTS=str(tmp_path))
    r = subprocess.run([sys.executable, "-c", code], env=env, capture_output=True, text=True, timeout=60)
    assert r.returncode == 1 and "RuntimeError: essai" in r.stderr
