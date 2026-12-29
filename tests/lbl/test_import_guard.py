"""climt.lbl is optional: `import climt` never loads it, and importing it
without its dependencies says how to get them."""
import importlib
import os
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]


def _env():
    path = os.pathsep.join(p for p in (str(REPO), os.environ.get("PYTHONPATH")) if p)
    return {**os.environ, "PYTHONPATH": path}


@pytest.fixture
def fresh_lbl(monkeypatch):
    """climt.lbl and its submodules forgotten for one test, then restored."""
    import climt
    for name in [m for m in sys.modules if m == "climt.lbl" or m.startswith("climt.lbl.")]:
        monkeypatch.delitem(sys.modules, name)
    monkeypatch.delattr(climt, "lbl", raising=False)


def test_import_climt_does_not_import_lbl():
    # a fresh interpreter, so that other tests' imports don't leak
    out = subprocess.run(
        [sys.executable, "-c",
         "import sys, climt; print('climt.lbl' in sys.modules, 'hapi' in sys.modules)"],
        capture_output=True, text=True, env=_env(), check=True).stdout.split()
    assert out[-2:] == ["False", "False"]


@pytest.mark.parametrize("missing", ["hapi", "numba"])
def test_missing_extra_message(monkeypatch, fresh_lbl, missing):
    monkeypatch.setitem(sys.modules, missing, None)        # import -> ImportError
    with pytest.raises(ImportError, match=r"pip install climt\[lbl\]"):
        importlib.import_module("climt.lbl")


def test_pyodide_message(monkeypatch, fresh_lbl):
    monkeypatch.setattr(sys, "platform", "emscripten")
    monkeypatch.setitem(sys.modules, "numba", None)
    with pytest.raises(ImportError, match="numba.*browser"):
        importlib.import_module("climt.lbl")


def test_citations_listed():
    pytest.importorskip("hapi")
    import climt.lbl
    for author in ("HITRAN", "Kochanov", "Mlawer", "Perrin", "Huml"):
        assert any(author in c for c in climt.lbl.CITATIONS), author
