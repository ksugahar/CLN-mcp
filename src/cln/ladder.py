"""Cauer ladder impedance with expansion point s0."""


def ladder_impedance(R, L, s, s0=0.0, nmax=None):
    """Z(s) of the ladder R0 + 1/(1/((s-s0)L1) + 1/(R2 + ...)), truncated at stage nmax.

    R, L : dicts {even index: R_n}, {odd index: L_n}
    s    : complex or real Laplace variable (scalar or numpy array)

    An open branch is tracked separately, so that a pole of an inner
    branch does not hide a finite Z(s).  A computed zero port denominator
    raises for Python floats and follows NumPy division rules for arrays.
    """
    if nmax is None:
        nmax = max(list(R) + list(L))
    ds = _frequency(s) - s0
    if nmax == 0:
        return _constant(R[0], s)
    z = R[nmax] if nmax % 2 == 0 else ds*L[nmax]
    opened = False
    for i in range(nmax - 1, -1, -1):
        if i % 2 == 0:
            z = R[i] + z  # series resistance leaves an open branch open
            continue
        x = ds*L[i]
        # An open branch in parallel with x contributes no current.
        x_active = _where(opened, 0, x)
        tail = _where(opened, 1, z)
        pole = (x_active == -tail) & (x_active != 0)
        value = _parallel(x_active, tail, pole if i > 1 else False)
        z = _where(opened, x, value)
        opened = pole
    return z


def _where(mask, yes, no):
    if getattr(mask, "ndim", 0):
        import numpy as np
        return np.where(mask, yes, no)
    return yes if mask else no


def _constant(value, s):
    if getattr(s, "ndim", 0):
        import numpy as np
        return np.full(s.shape, value)
    return value


def _parallel(x, y, inner_pole):
    # Short in parallel with short is short. Only defer internal poles.
    skip = inner_pole | ((x == 0) & (y == 0))
    return x*y/_where(skip, 1, x + y)


def _frequency(s):
    # Fixed-width integer products can wrap before the first division.
    if getattr(getattr(s, "dtype", None), "kind", "") in ("i", "u"):
        return s.astype(float)
    return s
