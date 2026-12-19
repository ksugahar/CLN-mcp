"""Check the serialized continuum enclosures using exact rational comparisons."""

import json
from fractions import Fraction
from pathlib import Path


RESEARCH = Path(__file__).resolve().parents[1] / "research"
GRID = Fraction(1, 10**360)


def endpoints(row):
    assert set(row) == {"lower", "upper", "relative_width"}
    assert all(isinstance(value, str) for value in row.values())
    lower, upper = (Fraction(row[key]) for key in ("lower", "upper"))
    width = Fraction(row["relative_width"])
    assert 0 < lower <= upper
    assert (upper - lower) / lower <= width < (upper - lower) / lower + GRID
    return lower, upper


def load_record(filename):
    return json.loads((RESEARCH / "cln_foster_reference" / filename).read_text())


def test_verified_foster_record():
    mathematica = load_record("verified.json")
    python = load_record("verified_python.json")
    check_record(mathematica, "Interval", 40, [300, 600])
    check_record(python, "Arb", 40, [300, 600])
    check_intersections(python, mathematica)


def test_verified_foster_100_stage_record():
    mathematica = load_record("verified_100.json")
    python = load_record("verified_python_100.json")
    check_record(mathematica, "Interval", 100, [1000, 2000])
    check_record(python, "Arb", 100, [1000, 2000])
    check_intersections(python, mathematica)


def check_intersections(python, mathematica):
    for run, reference in zip(python["runs"], mathematica["runs"], strict=True):
        assert run["cutoff"] == reference["cutoff"] == 1023
        assert all(item["relation"] == "inside" for item in run["memo"])
        assert all(item["relation"] == "inside" for item in reference["memo"])
        for case in ("square", "slab", "cylinder"):
            pairs = zip(run[case], reference[case], strict=True)
            for stage, pair in enumerate(pairs, 1):
                for enclosure, independent in zip(*pair, strict=True):
                    lo, hi = endpoints(enclosure)
                    left, right = endpoints(independent)
                    assert max(lo, left) <= min(hi, right), (case, run["precision"], stage)


def check_record(record, arithmetic, stages, precisions):
    memo = json.loads(
        (RESEARCH / "cln_reorth_analytic/memo-reference.json").read_text(),
        parse_float=Fraction,
    )["intervals"]
    assert record["schema_version"] == 2
    assert record["arithmetic"] == arithmetic
    assert record["stage_limit"] == stages
    assert [run["precision"] for run in record["runs"]] == precisions
    low, high = record["runs"]
    assert low["cutoff"] == high["cutoff"] > 0
    for run in record["runs"]:
        assert len(run["square"]) == stages
        assert len(run["archived_point_comparison"]) == min(stages, 40)
        assert len(run["scaled_square_tail_upper"]) == 2 * record["stage_limit"] - 1
        assert all(Fraction(tail) > 0 for tail in run["scaled_square_tail_upper"])
        for case in ("square", "slab", "cylinder"):
            assert len(run[case]) == record["stage_limit"]
            for stage, pair in enumerate(run[case], 1):
                resistance, inductance = map(endpoints, pair)
                if case == "square":
                    continue
                r, l = (
                    (4 * stage - 3, Fraction(1, 4 * stage - 1))
                    if case == "slab"
                    else (2 * stage - 1, Fraction(1, 8 * stage))
                )
                assert resistance[0] <= r <= resistance[1]
                assert inductance[0] <= l <= inductance[1]

        assert len(run["memo"]) == len(memo) == 18
        assert {item["element"] for item in run["memo"]} == memo.keys()
        for comparison in run["memo"]:
            name = comparison["element"]
            stage, element = divmod(int(name[1:]), 2)
            lower, upper = endpoints(run["square"][stage][element])
            lo, hi = (memo[name][key] for key in ("lower", "upper"))
            assert lower <= hi and lo <= upper, name
            relation = "inside" if lo <= lower <= upper <= hi else "overlaps"
            assert comparison["relation"] == relation, name
            ratio = Fraction(comparison["width_ratio_upper"])
            # Comparison uses binary endpoints before outward decimal serialization.
            assert abs(ratio - (upper - lower) / (hi - lo)) <= 2 * GRID / (hi - lo) + GRID

    for case in ("square", "slab", "cylinder"):
        assert len(low[case]) <= len(high[case])
        for coarse, fine in zip(low[case], high[case]):
            for outer, inner in zip(coarse, fine, strict=True):
                a, b = endpoints(outer)
                c, d = endpoints(inner)
                assert a <= c <= d <= b
