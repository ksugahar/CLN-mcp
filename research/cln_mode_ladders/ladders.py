"""Surface impedances and continued fractions in normalized units."""

import mpmath as mp


MODES = ("slab E", "slab H", "cylinder E", "cylinder H", "cylinder Hn", "sphere Hnm")


def impedance(mode, u, n=1):
    """Evaluate the regular radial solution and its surface derivative ratio."""
    if u == 0:
        return mp.mpf({"slab E": 1, "cylinder E": 2}.get(mode, 0))
    z = mp.sqrt(u)
    if mode == "slab E":
        return z / mp.tanh(z)
    if mode == "slab H":
        return z * mp.tanh(z)
    if mode == "cylinder E":
        return z * mp.besseli(0, z) / mp.besseli(1, z)
    if mode == "cylinder H":
        return z * mp.besseli(1, z) / mp.besseli(0, z)
    if mode == "cylinder Hn":
        return z * mp.besseli(n, z) / mp.besseli(n, z, derivative=1)
    if mode == "sphere Hnm":
        ratio = mp.besseli(n + mp.mpf("1.5"), z) / mp.besseli(n + mp.mpf(".5"), z)
        return u / (n + 1 + z * ratio)
    raise ValueError(f"Unknown mode: {mode}")


def kappas(mode, count, n=1):
    """Return the dimensionless element coefficients in circuit order."""
    if mode not in MODES or count < 1 or n < 1:
        raise ValueError("Expected a known mode, positive count and positive order")
    if mode.startswith("slab"):
        return [2*k + 1 for k in range(count)]
    if mode in ("cylinder E", "cylinder H"):
        return [2*k + 2 for k in range(count)]
    if mode == "cylinder Hn":
        return [n] + [2*k + 2*n for k in range(1, count)]
    return [n+1] + [2*k + 2*n + 1 for k in range(1, count)]


def fraction(coefficients, variable):
    """Evaluate c[0] + variable/(c[1] + ...)."""
    value = mp.mpf(coefficients[-1])
    for c in reversed(coefficients[:-1]):
        value = c + variable / value
    return value


def ladder(mode, u, count, n=1):
    value = fraction(kappas(mode, count, n), u)
    return value if mode.endswith(" E") else u / value


def shifted_elements(mode, shift, count, form, n=1):
    """Extract the complete Bernstein fraction by formal series division."""
    shift = mp.mpf(shift)

    def function(y):
        u = shift / (1 + y) if form == "v" else shift + y
        z = impedance(mode, u, n)
        if form == "q":
            return u / z
        return z / u if form == "v" else z

    series = mp.taylor(function, 0, count - 1)
    elements = []
    while series:
        elements.append(series[0])
        tail = series[1:]
        series = []
        for k in range(len(tail)):
            residual = int(k == 0) - sum(tail[j] * series[k-j] for j in range(1, k+1))
            series.append(residual / tail[0])
    return elements


def shifted_ladder(u, shift, coefficients, form):
    variable = shift/u - 1 if form == "v" else u - shift
    value = fraction(coefficients, variable)
    if form == "q":
        return u / value
    return u * value if form == "v" else value


def radial_parameters(mode, n):
    """Return radial measure exponent, regular exponent and curl terms."""
    return {
        "slab E": (0, 0, 0, 0),
        "slab H": (0, 1, 0, 0),
        "cylinder E": (1, 0, 0, 0),
        "cylinder H": (1, 1, 1, 0),
        "cylinder Hn": (1, n, 0, n*n),
        "sphere Hnm": (2, n, 1, n*(n+1)),
    }[mode]


def energy_fields(mode, count, n=1):
    """Construct polynomial stages and integrate their energies exactly."""
    from fractions import Fraction as Q

    p, ell, c, angular = radial_parameters(mode, n)
    magnetic = {ell: Q(1, ell+c)} if not mode.endswith(" E") else {}
    fields = []
    nr = 0

    def norm(poly, weight):
        return sum(a*b/Q(i+j+weight+1)
                   for i, a in poly.items() for j, b in poly.items())

    for k in range(count):
        is_resistor = (k % 2 == 0) == mode.endswith(" E")
        if is_resistor:
            beta = Q(p+2*ell-1, 2)
            # Shifted Jacobi P_j^(0,beta)(2x²−1), normalized at x=1.
            poly = {ell+2*j: mp_coefficient(nr, j, beta) for j in range(nr+1)}
            energy = norm(poly, p)
            fields.append(("R", poly, {}, 1/energy))
            if nr == 0:
                magnetic.clear()
            for exponent, value in poly.items():
                raised = exponent+2
                increment = value/energy/(raised*(raised+p-1)-ell*(ell+p-1))
                magnetic[raised] = magnetic.get(raised, 0) + increment
                magnetic[ell] = magnetic.get(ell, 0) - increment
            nr += 1
        else:
            tangential = {j-1: a*(j+c) for j, a in magnetic.items() if j+c}
            radial = {j-1: a for j, a in magnetic.items()} if angular else {}
            energy = norm(tangential, p) + angular*norm(radial, p)
            fields.append(("L", tangential, radial, energy))
    return fields


def mp_coefficient(degree, power, beta):
    """Coefficient of y**power in the shifted Jacobi polynomial."""
    from fractions import Fraction as Q
    from math import comb, factorial, prod

    scale = prod(beta+power+k for k in range(1, degree+1))
    return (-1)**(degree-power)*comb(degree, power)*Q(scale, factorial(degree))


def profile(poly, x):
    return sum(mp.mpf(a.numerator)/a.denominator*x**j for j, a in poly.items())


def reconstructed_fields(mode, u, count, x, n=1):
    """Reconstruct with the terminal voltage or current on the next stage."""
    coefficients = kappas(mode, count, n)
    stages = energy_fields(mode, count+1, n)
    voltage, current = mp.mpf(1), 1/ladder(mode, u, count, n)
    electric = tangential = radial = 0
    for k, (kind, first, second, _) in enumerate(stages):
        if k == count:
            if kind == "R":
                electric += voltage*profile(first, x)
            else:
                tangential += current*profile(first, x)
                radial += current*profile(second, x)
        elif kind == "R":
            drop = coefficients[k]*current
            electric += drop*profile(first, x)
            voltage -= drop
        else:
            branch = coefficients[k]*voltage/u
            tangential += branch*profile(first, x)
            radial += branch*profile(second, x)
            current -= branch
    return electric, tangential, radial


def exact_fields(mode, u, x, n=1):
    """Return E and the two reduced H amplitudes for unit surface E."""
    p, ell, c, angular = radial_parameters(mode, n)
    b = mp.mpf(2*ell+p+1)/2
    normalization = mp.hyp0f1(b, u/4)
    argument = u*x*x/4
    electric = x**ell*mp.hyp0f1(b, argument)/normalization
    reduced = x**(ell-1)*mp.hyp0f1(b, argument)/normalization if ell else 0
    tangential = ((ell+c)*reduced + u*x**(ell+1)*mp.hyp0f1(b+1, argument) /
                  (2*b*normalization))/u
    return electric, tangential, reduced/u if angular else 0


def build_record():
    with mp.workdps(80):
        cases = [(mode, 1) for mode in MODES[:4]]
        cases += [(mode, n) for mode in MODES[4:] for n in (1, 2, 3, 5)]
        records = []
        for mode, n in cases:
            stages = energy_fields(mode, 8, n)
            coefficients = kappas(mode, 24, n)
            assert all(energy == (k if kind == "R" else 1/type(energy)(k))
                       for (kind, _, _, energy), k in zip(stages, coefficients))
            shifts = []
            for shift in (mp.mpf(".01"), mp.mpf(10)):
                for form in ("2", "q", "v"):
                    co = shifted_elements(mode, shift, 9, form, n)
                    with mp.workdps(160):
                        hi = shifted_elements(mode, shift, 9, form, n)
                    assert all(c > 0 and abs(c/h-1) < mp.mpf("1e-50") for c, h in zip(co, hi))
                    cuts = []
                    for u in (3*shift/10, 4*shift):
                        cuts.append([float(shifted_ladder(u, shift, co[:k], form))
                                     for k in range(1, 10)])
                    shifts.append({"shift": float(shift), "form": form,
                                   "coefficients": list(map(float, co)), "cuts": cuts})
            z = impedance(mode, 50j, n)
            approximate = ladder(mode, 50j, 24, n)
            complex_ref = impedance(mode, 1j, n)
            complex_cuts = [ladder(mode, 1j, k, n) for k in (1, 2, 3)]
            records.append({
                "mode": mode, "n": n, "kappas": coefficients,
                "energy": [float(energy) for _, _, _, energy in stages],
                "impedance": [float(z.real), float(z.imag)],
                "ladder": [float(approximate.real), float(approximate.imag)],
                "bounds": [float(ladder(mode, 200, k, n)-impedance(mode, 200, n))
                           for k in range(2, 12)],
                "complex_errors": [[float(observable(cut)-observable(complex_ref))
                                    for cut in complex_cuts]
                                   for observable in (abs, mp.re, mp.im)],
                "shifts": shifts,
                "stages": [[[float(profile(a, x)), float(profile(b, x))] for _, a, b, _ in stages]
                           for x in (mp.mpf(".2"), mp.mpf(".6"), mp.mpf(1))],
                "fields": [[list(map(float, reconstructed_fields(mode, mp.mpf(12), 14, x, n))),
                            list(map(float, exact_fields(mode, mp.mpf(12), x, n)))]
                           for x in (mp.mpf(".2"), mp.mpf(".6"), mp.mpf(1))],
            })
        return records


if __name__ == "__main__":
    import json
    from pathlib import Path

    Path(__file__).with_name("python.json").write_text(
        json.dumps(build_record(), indent=2) + "\n", encoding="utf-8", newline="\n")
