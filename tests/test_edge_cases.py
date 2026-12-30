"""Edge cases found while debugging version 0.2.2.

Guards: open and shorted ladder branches, integer sweeps, sweep shapes, and
tool inputs that were ignored without a word.
Assumes: circuit identities as the reference.
"""
import numpy as np
import pytest
from cln import ladder_impedance as rl, rc_ladder_impedance as rc, rl_lti
from cln_mcp_server import server


@pytest.mark.parametrize("r,c,s,expected", [
    ([10**7]*2, [10**7], np.array([1]), 5000000.000000025),
    ([1e200]*2, [1.], 1., 5e199),
    ([1e200, 1e-200], [1.], 1e200, 2e-200),
])
def test_rc_range(r, c, s, expected):
    np.testing.assert_allclose(rc(r, c, s), expected, atol=0, rtol=1e-14)


def test_exact_pole():
    r, l = {0: 2., 2: 3., 4: 2.}, {1: 1., 3: 1.}
    with pytest.raises(ZeroDivisionError):
        rl(r, l, -1.)
    with np.errstate(divide="ignore"):
        z = rl(r, l, np.array([-1.001, -1., -.999]))
    assert np.isinf(z[1]) and np.isfinite(z[[0, 2]]).all()


def test_zero_elements():
    assert rl({0: 2., 2: 0.}, {1: 1.}, 0.) == 2.
    assert rc([1., 1.], [0., 1.], -1., termination="capacitance") == 1.
    assert rc([0., 1.], [1.], -.5) == 0.


@pytest.mark.parametrize("fn,args", [(rl, ({0: 2.}, {})), (rc, ([2.], []))])
def test_constant_sweep(fn, args):
    z = fn(*args, np.zeros((2, 3)))
    assert np.shape(z) == (2, 3) and np.all(z == 2.)


def test_spice_only_name():
    assert ".subckt ss " in rl_lti({0: 1.}, {}).ltspice_subcircuit("ss")


def test_guide_backend():
    line = next(x for x in server.guide().splitlines() if x.strip().startswith("cln.dependency_missing:"))
    assert "Mathematica" not in line


def test_missing_energy_dependency(monkeypatch):
    import sys
    monkeypatch.setitem(sys.modules, "cln.energy", None)
    with pytest.raises(ImportError, match="^cln.dependency_missing"):
        server.cln_diffusion_physical_model([[1.]], [[1.]], [1.])


def test_drive_needs_nodes():
    with pytest.raises(ValueError, match="nodes"):
        server.cln_diffusion_physical_model([[1.]], [[1.]], [1.], drive=2.)


def test_conflicting_tile_inputs():
    with pytest.raises(ValueError, match="euclid"):
        server.cln_tiles([2.], s=1., euclid=[1, 1])


def test_reference_invalid_length():
    from cln import reference_impedance, cylinder_mesh
    mesh = cylinder_mesh(.01, .01, maxh=.01, maxh_conductor=.005)
    with pytest.raises(ValueError, match="length"):
        reference_impedance(mesh, 1e6, 1e-6, .01, 0., 1000., order=1)


@pytest.mark.parametrize("kind", ["Decimal", "Fraction"])
def test_exact_rc_open(kind):
    from decimal import Decimal
    from fractions import Fraction
    t = Decimal if kind == "Decimal" else Fraction
    z = rc([t(1)]*3, [t(1)]*2, t("-0.5"))
    assert isinstance(z, t) and z == 1
