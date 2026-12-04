"""Regression checks for the published adaptive cylinder model."""

from pathlib import Path

import pytest


@pytest.fixture(scope="module")
def cylinder():
    pytest.importorskip("ngsolve")
    pytest.importorskip("scipy")
    with pytest.MonkeyPatch.context() as paths:
        root = Path(__file__).resolve().parents[1] / "research"
        paths.syspath_prepend(str(root / "energy_pod_surface"))
        paths.syspath_prepend(str(root / "energy_pod_cln_equivalence"))
        from pencil import model
        from skin_band import shifted

        pencil = model("cylinder", 12, 3)
        yield pencil, shifted(pencil, 0, 2)


def test_static_condensation(cylinder):
    import numpy as np
    from pencil import condense, response

    pencil, bulk = cylinder
    s = 450j
    layer = pencil.snapshots(s, curvature=1)
    trial = np.column_stack((bulk, layer))
    matrix = (trial.T*(1+s*pencil.operator)) @ trial
    port = trial.T @ pencil.port
    coordinates = condense(matrix, port, bulk.shape[1])
    direct, direct_state = response(pencil, s, bulk, layer)
    condensed, state = response(pencil, s, bulk, layer, condensed=True)
    np.testing.assert_allclose(trial @ coordinates, direct_state, atol=1e-12)
    np.testing.assert_allclose(state, direct_state, atol=1e-12)
    assert condensed == pytest.approx(direct, abs=1e-12)


def test_pencil_orthogonality(cylinder):
    import numpy as np
    from pencil import orthogonal_surface

    pencil, bulk = cylinder
    s = 67j
    diagonal = 1+s*pencil.operator
    layer = pencil.snapshots(s, curvature=1)
    residual = orthogonal_surface(bulk, layer, diagonal)
    np.testing.assert_allclose((bulk.T*diagonal) @ residual, 0, atol=1e-11)
    assert np.linalg.norm((bulk.T*diagonal) @ layer) > 1e-3


def test_removing_surface_breaks_skin_slope(cylinder):
    import numpy as np
    from pencil import response

    pencil, bulk = cylinder
    omega = 2*np.geomspace(50, 200, 12)**2
    adapted = [response(pencil, s, bulk, pencil.snapshots(s), True)[0] for s in 1j*omega]
    mutation = [response(pencil, s, bulk)[0] for s in 1j*omega]
    adaptive_slope = np.polyfit(np.log(omega), np.log(np.abs(adapted)), 1)[0]
    mutation_slope = np.polyfit(np.log(omega), np.log(np.abs(mutation)), 1)[0]
    assert abs(adaptive_slope+0.5) < 0.08
    assert abs(mutation_slope+0.5) > 0.3
