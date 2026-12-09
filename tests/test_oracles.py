"""Hand-built closures and deliberately false-success counterexamples."""

from types import SimpleNamespace

import numpy as np
import pytest

from _oracles import assert_column_closed


def closed_result():
    # Analytic binary solution: 10*(.5,.5) = 4*(.2,.8)+6*(.7,.3).
    return SimpleNamespace(
        x_profile=np.array([[0.5, 0.5], [0.2, 0.8]]),
        y_profile=np.array([[0.5, 0.5], [0.7, 0.3]]),
        L_profile=np.array([10.0, 4.0]),
        V_profile=np.array([0.0, 6.0]),
        convergence_info={"success": True},
    )


def test_analytic_closed_result():
    assert_column_closed(closed_result())


@pytest.mark.parametrize("fault", ["liquid_flow", "normalized_transfer", "scale_x"])
def test_false_success_is_rejected(fault):
    result = closed_result()
    if fault == "liquid_flow":
        result.L_profile[-2] *= 1.01
    elif fault == "normalized_transfer":
        result.x_profile[-2] += [0.01, -0.01]
    else:
        result.x_profile[-2] *= 1.01
    with pytest.raises(
        AssertionError, match="stage=.*component=.*residual=.*tolerance="
    ):
        assert_column_closed(result)
    assert result.convergence_info["success"] is True
