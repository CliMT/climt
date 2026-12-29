"""Neither the spectral builder nor climt.lbl uses linepyline: a build reads
fetched HITRAN lines only, and linepyline survives in their code only in
comments and docstrings."""
import ast
import io
import subprocess
import sys
import textwrap
import tokenize

import pytest

from tests.spectral.conftest import REPO, need_socrates
from tests.spectral.socrates.test_build_small import TOY


def test_no_linepyline_imported(tmp_path, synthetic_hitran):
    need_socrates()
    sys.modules.pop("linepyline", None)
    from scripts.spectral.socrates.build import build
    from scripts.spectral.socrates.recipe import Recipe
    rpath = tmp_path / "toy.toml"
    rpath.write_text(textwrap.dedent(TOY))
    build(Recipe.load(str(rpath)), str(tmp_path / "out"), bands=[1])
    assert synthetic_hitran.calls, "the build did not fetch HITRAN lines"
    assert "linepyline" not in sys.modules


def _code_mentions(path):
    """Lines of ``path`` where 'linepyline' appears outside comments and
    docstrings, and outside ``check_source`` (whose job is to refuse the
    removed source by name)."""
    src = path.read_text()
    docstrings = set()
    for node in ast.walk(ast.parse(src)):
        if isinstance(node, ast.FunctionDef) and node.name == "check_source":
            docstrings.update(range(node.lineno, node.end_lineno + 1))
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)):
            body = node.body
            if body and isinstance(body[0], ast.Expr) and isinstance(body[0].value, ast.Constant) \
                    and isinstance(body[0].value.value, str):
                docstrings.update(range(body[0].lineno, body[0].end_lineno + 1))
    out = set()
    for tok in tokenize.generate_tokens(io.StringIO(src).readline):
        if tok.type == tokenize.COMMENT or "linepyline" not in tok.string:
            continue
        if tok.start[0] in docstrings:
            continue
        out.add(tok.start[0])
    return sorted(out)


def test_linepyline_only_in_comments():
    res = subprocess.run(["git", "grep", "-l", "--untracked", "linepyline", "--", "scripts/spectral/**/*.py",
                          "scripts/spectral/*.py", "climt/lbl/*.py",
                          "climt/_components/lbl/*.py"], cwd=REPO, capture_output=True, text=True)
    assert res.returncode in (0, 1), res.stderr
    bad = {f: _code_mentions(REPO / f) for f in res.stdout.split()}
    bad = {f: ls for f, ls in bad.items() if ls}
    assert not bad, f"linepyline in code (file: lines): {bad}"


def test_linepyline_source_is_refused():
    from climt.lbl import lines
    with pytest.raises(ValueError, match='"hitran"'):
        lines.load_lines("CO2", 600.0, 700.0, "linepyline")
