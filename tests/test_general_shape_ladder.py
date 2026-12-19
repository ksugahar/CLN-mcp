"""Check the shared full-prefix evaluator in both general-shape validators."""

import pytest

from validation.cln3d import general_shape, general_shape_air


@pytest.mark.parametrize("frequency", [0.0, 0.5, 2j, 3.0])
def test_type2_prefix_preserves_shift_and_terminal_inductor(frequency):
    resistance = [2.0, 6.0]
    inductance = [3.0, 7.0]
    shift = 0.5
    q = frequency - shift
    first = q * inductance[0]
    tail = resistance[1] + q * inductance[1]
    expected = resistance[0] + first * tail / (first + tail)
    assert general_shape.ladder is general_shape_air.ladder
    assert general_shape.ladder(resistance, inductance, frequency, shift) == pytest.approx(expected)
