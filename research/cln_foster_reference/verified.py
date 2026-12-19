"""Arb certificate for the continuum Cauer elements in VERIFIED.md."""

import argparse
import json
from fractions import Fraction
from pathlib import Path
from time import perf_counter

from flint import arb, arb_series, ctx, fmpq


ROOT = Path(__file__).resolve().parent
STAGES = 40
GRID = 10**360


def ball(value):
    value = Fraction(value)
    return arb(fmpq(value.numerator, value.denominator))


def odd_zeta(s):
    """Evaluate the odd reciprocal-power sum (Square Foster moments)."""
    return ball(1 - Fraction(1, 2**s)) * arb(s).zeta()


def square_moments(cutoff, count, *, tail_factor=1):
    """Expand the square resolvent in t and sum the finite correction."""
    pi = arb.pi()
    ctx.cap = count - 1
    root = arb_series([1, -1]).sqrt()
    inverse = 1 / (root**3)
    correction = [arb(0) for _ in range(count - 1)]
    for m in range(1, cutoff + 1, 2):
        exponential = (-pi * m * root).exp()
        series = inverse * exponential / (1 + exponential)
        for k in range(1, count):
            correction[k - 1] += series[k - 1] / m**(2*k + 3)
    tails = [square_tail(k, cutoff) for k in range(1, count)]
    moments = [arb(1)]
    for k, tail in enumerate(tails, 1):
        resolvent = (pi**2 / 8 * odd_zeta(2*k + 2)
                     - pi / 4 * inverse[k - 1] * odd_zeta(2*k + 3)
                     + pi / 2 * correction[k - 1])
        moments.append(64 * 2**k / pi**4 * resolvent + arb(0, ball(tail_factor * tail)))
    return moments, tails, 2 * pi**2


def square_tail(k, cutoff):
    """Bound the omitted odd-index terms (Square Foster moments)."""
    return Fraction(16 * 4**k, 2**cutoff * (cutoff + 2)**(2*k + 3))


def ladder_prefix(moments, scale):
    """Propagate the positive quotient-difference recurrence."""
    if not all(moment > 0 for moment in moments):
        return []
    resistance = 1 / moments[0]
    q = [right / left for left, right in zip(moments, moments[1:])]
    e = [arb(0)] * len(q)
    rows = []
    while q and q[0] > 0:
        rows.append((resistance, resistance * q[0] / scale))
        if len(q) < 3:
            break
        e = [right - left + old for left, right, old in zip(q, q[1:], e[1:])]
        if not all(pivot > 0 for pivot in e[:-1]):
            break
        resistance *= q[0] / e[0]
        q = [q_next * right / left for q_next, left, right in zip(q[1:], e, e[1:])]
    return rows


def ladder(moments, scale=1):
    """Retry with only the moments required for each stage."""
    rows = ladder_prefix(moments, scale)
    for stage in range(len(rows) + 1, len(moments)//2 + 1):
        prefix = ladder_prefix(moments[:2*stage], scale)
        if len(prefix) < stage:
            break
        rows.append(prefix[-1])
    return rows


def slab_moments(count):
    """Sum the complete odd-mode slab measure (Checks and recorded widths)."""
    node_scale = 4 / arb.pi()**2
    return [2 * node_scale**k * odd_zeta(2*k) for k in range(1, count + 1)]


def cylinder_moments(count):
    """Divide the exact Bessel series (Checks and recorded widths)."""
    denominator = [Fraction(1)]
    for k in range(1, count):
        denominator.append(denominator[-1] / (4*k*k))
    coefficients = []
    for k in range(count):
        convolution = sum(denominator[k-j] * term for j, term in enumerate(coefficients))
        coefficients.append(denominator[k] / (k + 1) - convolution)
    return [ball((-1)**k * term) for k, term in enumerate(coefficients)]


def analytic(moments, closed_form, stages):
    """Require each closed-form element to lie in its computed ball."""
    rows = ladder(moments)
    if len(rows) != stages:
        raise ValueError(f"incomplete analytic ladder: {len(rows)} of {stages} stages")
    for stage, pair in enumerate(rows, 1):
        for enclosure, exact in zip(pair, closed_form(stage), strict=True):
            lo, hi = bounds(enclosure)
            if not lo <= exact <= hi:
                raise ValueError(f"closed form outside ball at stage {stage}")
    return rows


def check_slab_tail():
    """Check the eight-mode slab residual (Checks and recorded widths)."""
    scale = 4 / arb.pi()**2
    finite = [sum(2 * (scale / m**2)**k for m in range(1, 16, 2)) for k in (1, 2)]
    full = slab_moments(2)
    restored = [partial + (complete - partial) for partial, complete in zip(finite, full)]
    removed_lo, removed_hi = bounds(ladder(finite)[0][0])
    restored_lo, restored_hi = bounds(ladder(restored)[0][0])
    if removed_lo <= 1 <= removed_hi or not restored_lo <= 1 <= restored_hi:
        raise ValueError("slab tail mutation failed")
    print("PASS slab R0 fails with tail removed and passes with tail restored")


def check_square_tail():
    """Check the square cutoff radius against certified cutoff-401 balls."""
    reference, _, _ = square_moments(401, 12)
    restored, _, scale = square_moments(9, len(reference))
    removed, _, _ = square_moments(9, len(reference), tail_factor=0)
    for k, (outer, inner) in enumerate(zip(restored, reference, strict=True)):
        if not outer.contains(inner):
            raise ValueError(f"square tail fails to contain reference M_{k}")
    missed = [k for k, (outer, inner) in enumerate(zip(removed, reference, strict=True))
              if not outer.overlaps(inner)]
    if not missed:
        raise ValueError("square moment check did not detect tail removal")
    print(f"PASS square tail covers all moments; removal misses M_{missed[0]}")

    reference_l = ladder(reference[:2], scale)[0][1]
    restored_l = ladder(restored[:2], scale)[0][1]
    removed_l = ladder(removed[:2], scale)[0][1]
    if not restored_l.contains(reference_l) or removed_l.overlaps(reference_l):
        raise ValueError("square tail mutation failed at L_1")
    print("PASS square L_1 fails with tail removed and passes with tail restored")


def compare_memo(rows):
    """Compare with the exact printed intervals from equation (17)."""
    memo = json.loads((ROOT.parent / "cln_reorth_analytic/memo-reference.json")
                      .read_text(encoding="utf-8"), parse_float=Fraction)["intervals"]
    results = []
    for name, limits in memo.items():
        stage, element = divmod(int(name[1:]), 2)
        lo, hi = bounds(rows[stage][element])
        left, right = limits["lower"], limits["upper"]
        if hi < left or right < lo:
            raise ValueError(f"disjoint memo interval for {name}")
        relation = "inside" if left <= lo <= hi <= right else "overlaps"
        results.append({"element": name, "relation": relation,
                        "width_ratio_upper": decimal((hi - lo) / (right - left), up=True)})
    return results


def compare_archive(rows):
    """Classify the archived point using the error allowance in VERIFIED.md."""
    reference = json.loads((ROOT / "results.json").read_text(encoding="utf-8"),
                           parse_float=Fraction)["square"][-1]
    results = []
    for stage, pair in enumerate(rows[:len(reference["elements"])]):
        labels = []
        for element, enclosure in enumerate(pair):
            lo, hi = bounds(enclosure)
            value = reference["elements"][stage][element]
            change = Fraction(reference["previous_relative"][stage][element])
            roundoff = reference["arithmetic_relative"][stage][element]
            estimated = abs(value) * (change / 31 + roundoff + Fraction(1, 2**52))
            if estimated > hi - lo:
                labels.append("estimate exceeds width")
            elif lo <= value <= hi:
                labels.append("contains archived point")
            else:
                raise ValueError(f"archived point outside stage {stage + 1}")
        results.append(labels)
    return results


def bounds(enclosure):
    """Read the outward binary endpoints as exact rational numbers."""
    endpoints = []
    for endpoint in (enclosure.lower(), enclosure.upper()):
        mantissa, exponent = map(int, endpoint.man_exp())
        endpoints.append(Fraction(mantissa) * Fraction(2)**exponent)
    return tuple(endpoints)


def decimal(value, *, up=False):
    """Round an exact endpoint onto the record's 360-place decimal grid."""
    numerator, denominator = (value * GRID).as_integer_ratio()
    integer = -(-numerator // denominator) if up else numerator // denominator
    whole, fractional = divmod(abs(integer), GRID)
    sign = "-" if integer < 0 else ""
    return f"{sign}{whole}.{fractional:0360d}"


def pack(enclosure):
    """Round endpoints outward and calculate width from those exported bounds."""
    lo, hi = bounds(enclosure)
    lower, upper = decimal(lo), decimal(hi, up=True)
    width = (Fraction(upper) - Fraction(lower)) / Fraction(lower)
    return {"lower": lower, "upper": upper, "relative_width": decimal(width, up=True)}


def run(cutoff, digits, stages=STAGES):
    ctx.dps = digits
    started = perf_counter()
    moments, tails, scale = square_moments(cutoff, 2*stages)
    square = ladder(moments, scale)
    print(f"Square stages at {digits} digits: {len(square)}", flush=True)
    if len(square) != stages:
        raise ValueError(f"incomplete square ladder: {len(square)} of {stages} stages")
    slab = analytic(slab_moments(2*stages), lambda j: (4*j-3, Fraction(1, 4*j-1)), stages)
    cylinder = analytic(cylinder_moments(2*stages), lambda j: (2*j-1, Fraction(1, 8*j)), stages)
    record = {"precision": digits, "cutoff": cutoff,
              "scaled_square_tail_upper": [decimal(tail, up=True) for tail in tails],
              "centered_absolute_widths": [
                  [decimal(hi-lo, up=True) for lo, hi in map(bounds, pair)] for pair in square
              ],
              "memo": compare_memo(square), "archived_point_comparison": compare_archive(square)}
    for name, rows in (("square", square), ("slab", slab), ("cylinder", cylinder)):
        record[name] = [[pack(element) for element in pair] for pair in rows]
    print(f"PASS {digits} digits: {len(square)} square stages, "
          f"{stages} slab and cylinder stages each ({perf_counter() - started:.3f} s)")
    return record


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, nargs="?", default=ROOT / "verified_python.json")
    parser.add_argument("cutoff", type=int, nargs="?", default=1023)
    parser.add_argument("--digits", type=int, nargs="+", default=[300, 600])
    parser.add_argument("--stages", type=int, default=STAGES)
    args = parser.parse_args()
    if args.stages < 10:
        parser.error("at least ten stages are required for the memo comparison")
    if args.cutoff <= 0 or args.cutoff % 2 == 0:
        parser.error("cutoff must be positive and odd")
    if any(digits <= 0 for digits in args.digits):
        parser.error("precision must be positive")
    ctx.threads = 1
    ctx.dps = 150
    check_slab_tail()
    check_square_tail()
    runs = [run(args.cutoff, digits, args.stages) for digits in args.digits]
    record = {"schema_version": 2, "stage_limit": args.stages, "arithmetic": "Arb", "runs": runs}
    args.output.write_text(json.dumps(record, indent=2) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
