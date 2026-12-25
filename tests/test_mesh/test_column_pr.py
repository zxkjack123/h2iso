"""Regression tests for the Peng-Robinson (``ColumnPR``) column solver.

The PR path solves the MESH equations with a Thomas tridiagonal solve instead
of the CasADi NLP.  The acceptance oracle used here is the **overall component
balance**

    F*z  ==  D*x[0] + B*x[N-1]

with ``D = (D/F) * F`` and ``B = F - D`` derived from the *specification*, not
from the solver's own ``_compute_flows`` or ``L_profile`` -- an oracle that
reads the solver's internals cannot see a defect in those internals
(AGENTS rule 22 (2)).

Why this oracle: the tridiagonal assembly bug that motivated this module left
both end compositions equal to the uniform placeholder ``1/6``.  Because six
such stages sum to one, the *total* flow out stayed exactly at ``F``, so every
total-flow check passed.  Only the component-resolved balance exposes it.
"""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from h2iso.mesh.column import Column, ColumnSpec, _tridiag_solve
from h2iso.species import SPECIES_ORDER
from h2iso.vle import peng_robinson

# Stage 1 = total condenser, stage N = reboiler; feed on stage 5 of 10.
N_STAGES = 10
FEED_STAGE = 5
FEED_FLOW = 30.0  # mol/h
REFLUX_RATIO = 8.0
DISTILLATE_TO_FEED = 0.3333
PRESSURE = 101325.0  # Pa
FEED = np.array([0.02, 0.02, 0.01, 0.90, 0.03, 0.02])
FEED = FEED / FEED.sum()

# Overall-balance tolerance: `||residual||_inf / ||F*z||_inf` (inf-norm).
#
# The norm is part of the contract, not a detail.  On this case the two
# natural readings of "relative error" differ by a factor of 39:
#
#   inf-norm, scaled by max|F*z|        5.072e-07  (asserted here)
#   per-component, scaled by |F*z_i|    1.965e-05  (dominated by the 0.3 mol/h
#                                                   HT stream)
#
# The inf-norm is asserted because that is the norm in which the defect shows
# up (8.148e-01 when the assembly is wrong), and because it cannot be inflated
# by a tiny component.  1e-5 sits ~20x above the convergence floor (5.07e-07 at
# the default tol=1e-4), ~4 decades below the defect, and stays below the
# per-component value on purpose: assert the quantity you can defend, and say
# which one it is.
BALANCE_RTOL = 1e-5
# Bubble-point closure: |sum_i K_i(T, x) * x_i - 1| at the returned (T_j, x_j).
# Measured: 4.3e-10 (converged) vs O(1e-2) when T is solved for a placeholder
# composition instead of the stage composition.
BUBBLE_ATOL = 1e-6


def _pr_spec() -> ColumnSpec:
    return ColumnSpec(
        n_stages=N_STAGES,
        feed_stage=FEED_STAGE,
        feed_flow=FEED_FLOW,
        feed_composition=FEED.copy(),
        pressure=PRESSURE,
        reflux_ratio=REFLUX_RATIO,
        distillate_to_feed=DISTILLATE_TO_FEED,
        eos="peng-robinson",
    )


@pytest.fixture(scope="module")
def pr_result():
    """Solve the PR path once and share the result across the assertions."""
    return Column(_pr_spec()).solve()


@pytest.fixture(scope="module")
def souers_result():
    """Use the identical spec with only the EOS changed."""
    result = Column(replace(_pr_spec(), eos="souers")).solve()
    assert result.convergence_info.get("success"), result.convergence_info
    return result


@pytest.fixture(scope="module")
def spec_flows() -> tuple[float, float, float]:
    """(D, B, L_R) from the specification only -- no solver internals."""
    D = DISTILLATE_TO_FEED * FEED_FLOW
    B = FEED_FLOW - D
    L_R = REFLUX_RATIO * D
    return D, B, L_R


class TestPengRobinsonComponentBalance:
    """The overall component balance must close on the PR path."""

    def test_solver_converges(self, pr_result):
        """A non-converged result would make the closure numbers meaningless."""
        assert pr_result.convergence_info.get("success"), (
            "PR path must converge; refusal to converge is a solver defect, not "
            f"a reason to skip the balance assertion. status="
            f"{pr_result.convergence_info.get('status')}"
        )

    def test_overall_component_balance_closes(self, pr_result):
        """||F*z - (D*x[0] + B*x[N-1])||_inf / ||F*z||_inf <= BALANCE_RTOL."""
        D = DISTILLATE_TO_FEED * FEED_FLOW
        B = FEED_FLOW * (1.0 - DISTILLATE_TO_FEED)
        x_top = pr_result.x_profile[0]
        x_bot = pr_result.x_profile[-1]
        residual = FEED_FLOW * FEED - (D * x_top + B * x_bot)
        scale = np.abs(FEED_FLOW * FEED).max()
        rel = np.abs(residual).max() / scale

        detail = ", ".join(
            f"{sp}: residual={residual[i]:+.6e} mol/h"
            for i, sp in enumerate(SPECIES_ORDER)
        )
        assert rel <= BALANCE_RTOL, (
            f"overall component balance misses by {rel:.3e} "
            f"(tolerance {BALANCE_RTOL:.0e}); residual scale "
            f"{scale:.6e} mol/h. {detail}. x_top={np.round(x_top, 6)}, "
            f"x_bot={np.round(x_bot, 6)}, D={D:.6f}, B={B:.6f}"
        )

    def test_end_compositions_are_not_the_uniform_placeholder(self, pr_result):
        """x[0] and x[-1] must carry the real profile, not ``1/6`` each.

        The uniform placeholder is what the swapped off-diagonals produced:
        Thomas discards ``a[0]`` and ``c[n-1]``, so both ends fell back to
        ``x = 0`` and were then normalised to ``1/6``.  That vector sums to
        one, so it is invisible to a total-flow check; compare it directly.
        """
        uniform = np.full(len(SPECIES_ORDER), 1.0 / len(SPECIES_ORDER))
        for stage, label in ((0, "condenser"), (-1, "reboiler")):
            x = pr_result.x_profile[stage]
            assert not np.allclose(x, uniform, atol=1e-9), (
                f"{label} composition is still the uniform placeholder {np.round(x, 6)}"
            )
        # The two ends of a column cannot carry the same mixture.
        assert not np.allclose(
            pr_result.x_profile[0], pr_result.x_profile[-1], atol=1e-9
        ), "condenser and reboiler compositions are identical"


class TestPengRobinsonBubblePoint:
    """Every stage must satisfy its own bubble-point equation."""

    def test_stage_temperatures_close_the_bubble_point_of_their_stage(self, pr_result):
        """|sum_i K_i(T_j, x_j) * x_j,i - 1| <= 1e-6 with the *stage* composition.

        The defect computed T from an equimolar placeholder instead of the
        stage composition, so the returned (T_j, x_j) pair no longer satisfied
        the bubble-point equation it reports to have solved.
        """
        worst = 0.0
        worst_stage = -1
        for j in range(N_STAGES):
            T = float(pr_result.T_profile[j])
            x = np.asarray(pr_result.x_profile[j], dtype=float)
            K = np.asarray(peng_robinson.kvalue(T, PRESSURE, x), dtype=float)
            residual = abs(float(np.sum(K * x)) - 1.0)
            if residual > worst:
                worst, worst_stage = residual, j
        assert worst <= BUBBLE_ATOL, (
            f"worst bubble-point residual |sum K_i(T,x)x_i - 1| = {worst:.3e} at "
            f"stage {worst_stage} of {N_STAGES} (tolerance {BUBBLE_ATOL:.0e}); "
            f"T={float(pr_result.T_profile[worst_stage]):.4f} K, "
            f"x={np.round(pr_result.x_profile[worst_stage], 6)}"
        )


class TestPengRobinsonFlowConvention:
    """Stage-outlet flows: L[-1] = B and V[0] = 0 at a total condenser."""

    def test_top_vapor_convention_agrees_across_paths(self, pr_result, souers_result):
        """Agreement detects inconsistency, not physical correctness on its own."""
        residual = pr_result.V_profile[0] - souers_result.V_profile[0]
        assert abs(residual) <= 1e-12, f"cross-path V[0] residual={residual:.12g} mol/h"

    @pytest.mark.parametrize("result_fixture", ["pr_result", "souers_result"])
    def test_total_condenser_has_no_vapor_outlet(self, request, result_fixture):
        """The total-condenser boundary is zero, even if both paths agree wrongly."""
        result = request.getfixturevalue(result_fixture)
        residual = result.V_profile[0]
        assert abs(residual) <= 1e-12, f"total-condenser V[0]={residual:.12g} mol/h"

    @pytest.mark.parametrize("result_fixture", ["pr_result", "souers_result"])
    def test_condenser_balance_closes(self, request, result_fixture):
        """V[1] = L[0] + D; D comes from the spec, never a computed profile."""
        result = request.getfixturevalue(result_fixture)
        spec = _pr_spec()
        D = spec.distillate_to_feed * spec.feed_flow
        residual = result.V_profile[1] - (result.L_profile[0] + D)
        assert abs(residual) <= 1e-12, (
            f"condenser balance residual={residual:.12g} mol/h"
        )

    def test_bottom_liquid_is_the_bottoms_product(self, pr_result, spec_flows):
        """L[-1] must be B, not the ``L_R + F`` value written in ``__init__``.

        ``Column.solve`` (the CasADi path) documents and returns ``L[-1] = B``
        (``_compute_flows``: "L[N-1] represents B").  The PR path used to
        return ``L_R + F`` here, a value that is never read by its own
        equations and is off by ``B - (L_R + F) = 2*(D - F)``.
        """
        D, B, L_R = spec_flows
        assert pr_result.L_profile[-1] == pytest.approx(B, rel=0, abs=1e-12), (
            f"L_profile[-1]={pr_result.L_profile[-1]:.12f} must equal the bottoms "
            f"flow B={B:.12f}; the dead L_R+F value would be "
            f"{L_R + FEED_FLOW:.12f}"
        )
        assert abs(pr_result.L_profile[-1] - (L_R + FEED_FLOW)) > 1e-6, (
            "L_profile[-1] still carries the L_R+F value that the equations never read"
        )

    def test_section_flows_follow_cmo(self, pr_result, spec_flows):
        """Liquid profile: L_R above the feed, L_R+F below, B in the reboiler."""
        D, B, L_R = spec_flows
        feed_index = FEED_STAGE - 1
        L = pr_result.L_profile
        for j in range(feed_index):
            assert L[j] == pytest.approx(L_R, rel=1e-12, abs=1e-12), (
                f"rectifying liquid L[{j}]={L[j]:.12f} != L_R={L_R:.12f}"
            )
        for j in range(feed_index, N_STAGES - 1):
            assert L[j] == pytest.approx(L_R + FEED_FLOW, rel=1e-12, abs=1e-12), (
                f"stripping liquid L[{j}]={L[j]:.12f} != L_R+F={L_R + FEED_FLOW:.12f}"
            )
        # Vapor: (R+1)*D everywhere under CMO.
        V_top = (REFLUX_RATIO + 1.0) * D
        for j in range(1, N_STAGES):
            assert pr_result.V_profile[j] == pytest.approx(V_top, rel=1e-12), (
                f"V[{j}]={pr_result.V_profile[j]:.12f} != V_T={V_top:.12f}"
            )


class TestTridiagonalSolver:
    """The Thomas kernel must agree with a dense solve on its own terms.

    This is a second, independent oracle (LAPACK via ``numpy.linalg.solve``) on
    the helper the assembly feeds: ``a`` is the sub-diagonal, ``c`` the
    super-diagonal, and ``a[0]`` / ``c[n-1]`` are structurally unused.
    """

    def test_matches_dense_solve_when_the_last_row_has_a_sub_diagonal(self):
        sub = np.array([0.0, 1.0, 2.0])
        diag = np.array([-4.0, -5.0, -6.0])
        sup = np.array([1.0, 1.0, 0.0])
        rhs = np.array([1.0, 2.0, 3.0])
        dense = np.array(
            [
                [diag[0], sup[0], 0.0],
                [sub[1], diag[1], sup[1]],
                [0.0, sub[2], diag[2]],
            ]
        )
        expected = np.linalg.solve(dense, rhs)
        got = _tridiag_solve(sub, diag, sup, rhs)
        assert np.allclose(got, expected, atol=1e-12), (
            f"Thomas solve {np.round(got, 12)} != dense solve {np.round(expected, 12)}"
        )
