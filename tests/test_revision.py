"""La révision du code est écrite dans chaque résultat : sans elle, rien ne dit si un
`summary.json` vient d'avant ou d'après une correction (C57). Le numéro de version, lui, est
resté le même pendant une trentaine de corrections qui changent les résultats."""
import json
import re
from pathlib import Path

from microrans import VERSION, __revision__
from microrans.tomlio import loads

ROOT = Path(__file__).resolve().parents[1]


def test_revision_is_the_last_correction_of_the_audit():
    text = (ROOT / "docs" / "audit_utilisateur.md").read_text(encoding="utf-8")
    last = max(int(n) for n in re.findall(r"^\| C(\d+) \|", text, re.M))
    assert __revision__ == f"C{last}"


def test_list_of_results_to_redo_only_names_known_corrections():
    text = (ROOT / "docs" / "calculs_a_refaire.md").read_text(encoding="utf-8")
    wrong, coarse = ([int(n) for n in re.findall(r"^\| C(\d+) \|", part, re.M)]
                     for part in text.split("## Résultats justes"))
    assert len(wrong) > 15 and wrong == sorted(wrong, reverse=True) and coarse
    assert max(wrong + coarse) <= int(__revision__[1:])


def test_every_summary_records_the_revision(tmp_path, capsys):
    """Incompressible, compressible, 1D ; et `microrans --version`."""
    import pytest

    from microrans.cli import main
    ex = ROOT / "microrans" / "examples"
    from microrans.fv2d.case import run_case
    from microrans.fv2d.compressible_case import run_compressible_case
    c = loads((ex / "cavite_re100.toml").read_text(encoding="utf-8"))
    c["mesh"].update(nx=8, ny=8)
    c["solver"]["max_iter"] = 2
    run_case(c, out_dir=tmp_path / "a", verbose=False, plot=False)
    c = loads((ex / "compressible_tube_sod.toml").read_text(encoding="utf-8"))
    c["mesh"].update(nx=16)
    run_compressible_case(c, out_dir=tmp_path / "b", verbose=False, plot=False)
    assert main(["rans", "--n-cells", "32", "--no-plot", "-o", str(tmp_path / "c")]) == 0
    for d in "abc":
        s = json.loads(next((tmp_path / d).rglob("summary.json")).read_text(encoding="utf-8"))
        assert s["microrans"] == VERSION
    with pytest.raises(SystemExit):
        main(["--version"])
    assert VERSION in capsys.readouterr().out
