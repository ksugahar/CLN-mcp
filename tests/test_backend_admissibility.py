"""Backend validation contracts without importing or executing a FE runtime."""
import ast
import math
from numbers import Integral
from pathlib import Path
import pytest

SOURCE = Path(__file__).resolve().parents[1] / 'src/cln/t_omega.py'


def constructor():
    """Execute the actual constructor AST; stop at its first FE helper call."""
    module = ast.parse(SOURCE.read_text(encoding='utf-8'))
    cls = next(n for n in module.body if isinstance(n, ast.ClassDef) and n.name == 'TOmegaCLN')
    init = next(n for n in cls.body if isinstance(n, ast.FunctionDef) and n.name == '__init__')
    def forbidden(*args):
        raise AssertionError('FE helper reached')
    scope = {'math': math, 'Integral': Integral, 'electromagnetic_measures': forbidden}
    exec(compile(ast.Module(body=[init], type_ignores=[]), str(SOURCE), 'exec'), scope)
    return scope['__init__']


@pytest.mark.parametrize('s0', [0., 1.])
def test_unsupported_backend_rejected_before_mesh(s0):
    """Guards: unsupported backend rejection. Assumes: actual AST, no FE imports."""
    state = type('State', (), {})()
    with pytest.raises(ValueError, match='solver must be'):
        constructor()(state, None, 1., 1., 1., 1., s0=s0, solver='unsupported')
    assert state.__dict__ == {}, state.__dict__


@pytest.mark.parametrize('s0', [0., 1.])
def test_default_direct_reaches_fe_boundary(s0):
    """Guards: admissible methods remain reachable. Assumes: FE boundary sentinel."""
    with pytest.raises(AssertionError, match='FE helper reached'):
        constructor()(type('State', (), {})(), None, 1., 1., 1., 1., s0=s0)
