"""climt's components take their diffusion and advection from climt-fv, so that two schemes differ in their physics only.

The names below do not catch every way to write a solver; AGENTS.md has the rule itself.
"""
import ast
from pathlib import Path

import pytest

import climt

COMPONENTS = Path(climt.__file__).with_name("_components")
SOLVERS = {"solve_tridiagonal", "solve_tridiagonal_batched", "solve_tridiagonal_jax", "tridiagonal_matvec"}
OPERATORS = ("diffuse", "advect", "upwind", "upstream", "flux_divergence", "thomas", "tridiagonal")
EXEMPT = {
    "simple_physics/kernel.py": "keeps its published numerics",
    "sea_ice_itd/mechanics.py": "ridging spreads ice in thickness; climt-fv has no operator for it",
    "sea_ice_itd/transport.py": "calls climt_fv.ffsl_sweep",
    "codron_ocean/kernels.py": "until climt-fv has the ocean's transport",
    "codron_ocean/kernels_jax.py": "until climt-fv has the ocean's transport",
}


def own_numerics(source):
    """The solvers that ``source`` imports and the operators that it defines."""
    found = set()
    for node in ast.walk(ast.parse(source)):
        if isinstance(node, ast.ImportFrom):
            found |= {alias.name for alias in node.names} & SOLVERS
            found |= {alias.name for alias in node.names if alias.name.startswith("tridiagonal")}
            if (node.module or "").split(".")[-1].startswith("tridiagonal"):
                found.add(node.module)
        elif isinstance(node, ast.Import):
            found |= {alias.name for alias in node.names if alias.name.split(".")[-1].startswith("tridiagonal")}
        elif isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            if any(word in node.name.lower() for word in OPERATORS):
                found.add(node.name)
    return found


FILES = sorted(path.relative_to(COMPONENTS).as_posix() for path in COMPONENTS.rglob("*.py"))


def test_no_component_has_numerics_of_its_own():
    assert len(FILES) > 50
    found = {name: own_numerics((COMPONENTS / name).read_text(encoding="utf-8")) for name in FILES}
    assert {name: what for name, what in found.items() if what and name not in EXEMPT} == {}


@pytest.mark.parametrize("name", EXEMPT)
def test_an_exemption_is_still_needed(name):
    assert own_numerics((COMPONENTS / name).read_text(encoding="utf-8")), "remove it from EXEMPT"


@pytest.mark.parametrize("source", [
    "from ..._core.tridiagonal import solve_tridiagonal",
    "from ..._core import tridiagonal",
    "import climt._core.tridiagonal as t",
    "def _diffuse_heat(T): pass",
    "class A:\n    def upwind_flux(self): pass"])
def test_the_check_sees(source):
    assert own_numerics(source)
