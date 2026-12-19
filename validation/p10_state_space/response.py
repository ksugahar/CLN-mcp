"""Small state-space and projection fixture for the P5 paired record."""
import numpy as np
from cln.export import rc_lti, rl_lti
from cln.initial import project_metric


def evaluate():
    rc = rc_lti([3], [4])
    rl = rl_lti({0: 5}, {1: 2}, s0=0.5, quantity="admittance")
    record = {}
    for name, model in (("rc", rc), ("rl", rl)):
        a, b, c, d = (float(getattr(model, key).item()) for key in "ABCD")
        record[name] = {"matrices": [a, b, c, d], "at2": c*b/(2-a)+d}
    metric = np.diag([2, 3, 5])
    basis = np.array([[1, 0], [1, 1], [0, 1]])
    field = np.array([1, 2, 4])
    gram = basis.T @ metric @ basis

    def norm(value):
        return value @ metric @ value

    projection = project_metric(gram, basis.T @ metric @ field, norm(field),
                                lambda x: norm(field-basis@x), circuit_metric=gram)
    record["projection"] = {
        "state": projection.x0.tolist(),
        "norms": [2*projection.diagnostics[f"{name}_quadratic_storage"]
                  for name in ("full", "retained", "residual")],
    }
    return record
