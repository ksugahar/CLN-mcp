"""Check a kH linear step and energy POD on a tiny HDiv mesh."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest


@pytest.fixture
def kh_case():
    ng = pytest.importorskip("ngsolve")
    pytest.importorskip("radia.vim")
    from netgen.occ import Box, OCCGeometry, Pnt

    path = Path(__file__).resolve().parents[1] / "research/energy_pod_nonlinear_mmm/esrf_kh_pod.py"
    spec = importlib.util.spec_from_file_location("esrf_kh_example", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)

    mesh = ng.Mesh(OCCGeometry(Box(Pnt(0, 0, 0), Pnt(0.02, 0.02, 0.02))).GenerateMesh(maxh=0.03))
    example = module.Experiment.__new__(module.Experiment)
    table = np.asarray(module.GetESRFBHTable(6))
    example.law = module.ForwardLaw(table)
    source = ng.CoefficientFunction((0, 0, 2000))
    result = module.hdiv_demag_solve(mesh, mu_r=1 + 1/example.law.nu, H_ext=source,
                                    preconditioner="mass-riesz", tol=1e-9)
    example.space = result._operator_cache["fes"]
    example.gram = result._operator_cache["charge_gram"]
    example.q = module._nonlinear._EnergyMaterialQuadrature(example.space, table)
    u, v = example.space.TnT()
    example.mass = ng.BilinearForm(example.space)
    example.mass += u*v*ng.dx
    example.mass.Assemble()
    example.secant = ng.BilinearForm(example.space)
    example.secant += example.q.bilinear_integrator(example.q.secant*u*v)
    rhs = ng.LinearForm(example.space)
    rhs += source*v*ng.dx
    rhs.Assemble()

    example.load = ng.LinearForm(example.space)
    example.load += example.q.field*v*example.q.measure
    example.tangent = ng.BilinearForm(example.space)
    example.tangent += example.q.bilinear_integrator((example.q.tangent*u)*v)

    linear = result["gfM"].vec.FV().NumPy().copy()
    return ng, module, mesh, example, table, source, rhs, linear


def test_kh_step_and_energy_basis(kh_case):
    ng, module, _, example, _, _, rhs, linear = kh_case
    row = example.step("kH6", linear, np.full(example.q.npoints, 1/example.law.nu),
                       rhs.vec.FV().NumPy())
    assert row["residual"] <= 1e-6
    assert np.all(row["state"] > 0)
    basis = module.energy_basis(linear, (row["m"]-linear)[:, None], example.metric)
    assert basis.shape[1] == 2
    weighted = np.column_stack([example.metric(column) for column in basis.T])
    np.testing.assert_allclose(basis.T @ weighted, np.eye(2), atol=1e-6)

    samples = example.reduced_quadrature(basis)
    demag = basis.T @ np.column_stack([example.demag(column) for column in basis.T])
    coordinates, residual, _ = example.reduced(samples, demag, basis.T @ rhs.vec.FV().NumPy(),
                                                basis.T @ example.metric(linear))
    assert coordinates is not None
    assert residual <= 1e-6


def test_kh_nonlinear_reference_reuses_cache(kh_case):
    _, _, mesh, example, table, source, rhs, _ = kh_case
    example.mesh = mesh
    example.source = source
    example.table = table
    example.rhs = rhs.vec.FV().NumPy().copy()
    example.nonlinear_cache = None
    example.points = np.array([[0.03, 0.01, 0.01]])
    example.applied = np.zeros((1, 3))
    first = example.reference(1.0)
    cache = example.nonlinear_cache
    assert cache["nonlinear"]
    second = example.reference(0.8)
    assert example.nonlinear_cache is cache
    assert max(first["residual"], second["residual"]) <= 1e-6
