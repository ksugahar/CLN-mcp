import numpy as np
import pytest

ng = pytest.importorskip("ngsolve")
from netgen.occ import unit_cube

from cln._ams import checked_cg
from cln._field_solve import solve_field


@pytest.fixture
def curl_case():
    mesh = ng.Mesh(unit_cube.GenerateMesh(maxh=0.6))
    fes = ng.HCurl(mesh, order=1, nograds=True)
    u, v = fes.TnT()
    form = ng.BilinearForm(fes)
    form += ng.curl(u) * ng.curl(v) * ng.dx
    form.Assemble()
    return fes, form


def test_inconsistent_load_rejected(curl_case):
    fes, form = curl_case
    gradient, scalar = fes.CreateGradient()
    potential = ng.GridFunction(scalar)
    potential.vec.FV().NumPy()[:] = np.arange(scalar.ndof)
    rhs = form.mat.CreateColVector()
    rhs.data = gradient * potential.vec
    with pytest.raises(RuntimeError, match="Incompatible load"):
        solve_field(form, rhs, fes)


def test_invalid_preconditioner_rejected(curl_case):
    fes, form = curl_case
    rhs = form.mat.CreateColVector()
    rhs[:] = 1.0
    mask = ng.BitArray(fes.ndof)
    mask.Clear()
    with pytest.raises(RuntimeError, match="invalid preconditioner response") as exc:
        checked_cg(form.mat, ng.Projector(mask, True), rhs, fes.FreeDofs(), 1e-8, 10, "test")
    assert exc.value.residual_history == [0.0]


def test_hcurl_without_kernel_uses_ams_and_rotates_auxiliary_basis(curl_case, monkeypatch):
    from cln import _ams

    fes, form = curl_case
    trial = form.mat.CreateColVector()
    trial.FV().NumPy()[:] = np.linspace(-1.0, 1.0, fes.ndof)
    rhs = trial.CreateVector()
    rhs.data = form.mat * trial
    native = _ams._radia_ams()
    original = native.CompactAMSPreconditioner
    frames = []

    def capture(mat, gradient, free, x, y, z, **kwargs):
        frames.append(np.array([x, y, z]).T)
        return original(mat, gradient, free, x, y, z, **kwargs)

    monkeypatch.setattr(native, "CompactAMSPreconditioner", capture)
    for rotate in (False, True):
        _, info = solve_field(form, rhs, fes, rotate_coordinates=rotate)
        assert info["solver"] == "CG + compact AMS"
        assert info["explicit_residual"] <= 1e-6
    assert not np.allclose(*frames)
    np.testing.assert_allclose(frames[0] @ frames[0].T, frames[1] @ frames[1].T, atol=1e-14)
