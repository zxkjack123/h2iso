"""Independent, result-only physical closure checks (no solver status oracle)."""

import numpy as np

# Existing column acceptance specification: mass conservation < 0.01%
# (test_mesh/test_column.py module docstring). Apply it to each component's
# reboiler throughput, not to a solver-computed residual or success flag.
MATERIAL_CLOSURE_RTOL = 1e-4
# Existing composition specification in test_compositions_sum_to_one: 1 ppm.
COMPOSITION_CLOSURE_ATOL = 1e-6


def assert_phases_normalized(result):
    """Mole fractions partition each phase: sum_i x_i = sum_i y_i = 1."""
    for phase, profile in (("x", result.x_profile), ("y", result.y_profile)):
        for stage, row in enumerate(profile, start=1):
            residual = float(np.sum(row) - 1.0)
            assert abs(residual) <= COMPOSITION_CLOSURE_ATOL, (
                f"stage={stage} component=SUM({phase}) residual={residual:.6e} "
                f"tolerance={COMPOSITION_CLOSURE_ATOL:.6e} (dimensionless)"
            )


def assert_column_closed(result):
    """Check normalized phases and a feed-free reboiler's component balances.

    Applicable only when the last stage has no external feed/side draw (all
    callers here satisfy that topology). Flows keep the result's native units;
    dividing by total incoming liquid flow makes the residual dimensionless.
    This is a necessary closure check, not a full MESH/VLE accuracy certificate.
    y[-1] is the outgoing reboiler vapor; equilibrium is NOT tested here.
    """
    assert_phases_normalized(result)
    incoming = result.L_profile[-2] * result.x_profile[-2]
    outgoing = (
        result.L_profile[-1] * result.x_profile[-1]
        + result.V_profile[-1] * result.y_profile[-1]
    )
    tolerance = MATERIAL_CLOSURE_RTOL * abs(result.L_profile[-2])
    for component, residual in enumerate(incoming - outgoing):
        assert abs(residual) <= tolerance, (
            f"stage={len(result.L_profile)} component={component} "
            f"residual={residual:.6e} tolerance={tolerance:.6e} "
            "(result flow units; feed-free reboiler)"
        )
