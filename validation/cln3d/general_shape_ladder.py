"""Route full, inductor-terminated Type2 prefixes to the shared evaluator."""
if __package__:
    from ..surface_hybrid.ladder_eval import z_type2
else:
    from pathlib import Path
    import sys

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from surface_hybrid.ladder_eval import z_type2


def ladder(resistances, inductances, s, s0):
    """Interleave series resistances and shunt inductances in physical order."""
    elements = [element for pair in zip(resistances, inductances, strict=True)
                for element in pair]
    return z_type2(elements, s0, s)
