"""Attach reference errors to one normalized square-prism FE result."""
import argparse
import json
from decimal import Decimal
from pathlib import Path


def measure(result, reference):
    for route in result["routes"].values():
        for row in route["stages"]:
            stage = row["stage"]
            for name, label, key in [
                ("resistance", f"R{2 * stage - 2}", "resistance_over_r0"),
                ("inductance", f"L{2 * stage - 1}", "inductance_over_mu"),
            ]:
                if label == "R0":
                    midpoint, half_width = 1.0, 0.0
                elif label in reference:
                    value = reference[label]
                    if isinstance(value, dict):
                        midpoint, half_width = value["midpoint"], value["half_width"]
                    else:
                        lo, hi = map(Decimal, value)
                        midpoint = float((lo + hi) / 2)
                        half_width = float((hi - lo) / 2)
                else:
                    continue
                row[f"{name}_relative_error"] = abs(row[key] / midpoint - 1)
                row[f"{name}_relative_reference_half_width"] = half_width / abs(midpoint)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = json.loads(args.record.read_bytes())
    reference = json.loads(args.reference.read_bytes())
    result = measure(result, reference.get("intervals", reference))
    args.output.write_bytes((json.dumps(result, indent=2, allow_nan=False) + "\n").encode())
