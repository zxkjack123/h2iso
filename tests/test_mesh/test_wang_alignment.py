"""Regression tests for CMO mixed-phase feeds, continuation preservation, and PR VLE."""

from types import SimpleNamespace

import numpy as np
import pytest

pytest.importorskip("casadi")

from h2iso.mesh.column import Column, ColumnPR, ColumnSpec, FeedSpec, _tridiag_solve
from h2iso.mesh.continuation import ContinuationSolver
from h2iso.mesh.efficiency import EfficiencySpec
from h2iso.mesh.geometry import ColumnGeometry


def test_mixed_phase_feeds_close_each_stage():
    z = np.ones(6) / 6
    feeds = [FeedSpec(3, 4.0, z, 0.0), FeedSpec(6, 8.0, z, 0.5)]
    spec = ColumnSpec(10, 3, 12.0, z, 95000.0, 5.0, 0.4, feeds=feeds)
    liquid, vapor = Column(spec)._compute_flows()
    source = np.zeros(10)
    for f in feeds:
        source[f.stage - 1] += f.flow
    residual = np.r_[0, liquid[:-1]] + np.r_[vapor[1:], 0] + source - liquid - vapor
    residual[0] -= 0.4 * 12.0
    np.testing.assert_allclose(residual, 0, atol=1e-12)


def test_thomas_last_row_and_off_diagonal_order():
    a, b, c = np.array([0, 2, 1]), np.array([5, 6, 7]), np.array([1, 3, 0])
    mat = np.diag(b) + np.diag(a[1:], -1) + np.diag(c[:-1], 1)
    d = np.array([1, 2, 3])
    np.testing.assert_allclose(mat @ _tridiag_solve(a, b, c, d), d)


def test_continuation_preserves_target_layout_properties_and_pr9_metadata(monkeypatch):
    z = np.ones(6) / 6
    geom = ColumnGeometry(diameter_m=0.05, hetp_m=0.05)
    eff = EfficiencySpec(mode="murphree", value=0.85)
    base = ColumnSpec(
        15,
        8,
        12.0,
        z,
        95000.0,
        5.0,
        0.4,
        eos="wang2022",
        pressure_ends=(90000.0, 100000.0),
        geometry=geom,
        efficiency=eff,
    )
    target = ColumnSpec(
        90,
        50,
        12.0,
        z,
        95000.0,
        5.0,
        0.4,
        eos=base.eos,
        pressure_ends=base.pressure_ends,
        geometry=geom,
        efficiency=eff,
    )
    seen = []

    def fake_solve(col, **kwargs):
        seen.append(col.spec)
        return SimpleNamespace(convergence_info={"success": True, "iterations": 1})

    solver = ContinuationSolver()
    monkeypatch.setattr(Column, "solve", fake_solve)
    monkeypatch.setattr(solver, "_interpolate_profile", lambda *args: None)
    solver.add_step("N", 90, 3, target_spec=target)
    solver.solve(base)

    assert seen[-1].feed_stage == 50
    for spec in seen:
        assert spec.eos == "wang2022"
        assert tuple(spec.stage_pressures()[[0, -1]]) == (90000.0, 100000.0)
        assert spec.geometry == geom
        assert spec.efficiency == eff


def test_pr_kvalue_uses_vapor_composition_and_preserves_trace_volatility():
    from h2iso.vle.peng_robinson import kvalue

    x = np.array([0.0, 0.0, 0.0, 0.5, 0.5, 0.0])  # trace H2/HD/HT/T2
    y_eq = np.array([0.0, 0.0, 0.0, 0.6, 0.4, 0.0])
    k_same = kvalue(24.0, 95000.0, x)
    k_vap = kvalue(24.0, 95000.0, x, y=y_eq)
    assert np.all(np.isfinite(k_vap))
    assert k_vap[0] > k_vap[3] * 1.5  # infinite-dilution H2 not clamped to 1.0
    assert not np.allclose(k_same, k_vap, rtol=1e-5)


def test_column_pr_multi_feed_component_balance():
    z1 = np.array([0.0, 0.05, 0.05, 0.40, 0.40, 0.10])
    z2 = np.array([0.0, 0.00, 0.00, 0.20, 0.50, 0.30])
    feeds = [FeedSpec(4, 10.0, z1, 1.0), FeedSpec(7, 20.0, z2, 1.0)]
    z_avg = (10.0 * z1 + 20.0 * z2) / 30.0
    spec = ColumnSpec(
        10,
        4,
        30.0,
        z_avg,
        95000.0,
        8.0,
        0.4,
        feeds=feeds,
        eos="peng-robinson",
        pressure_ends=(90000.0, 100000.0),
    )
    res = ColumnPR(spec).solve()
    assert res.convergence_info["success"]
    assert res.V_profile[0] == 0.0
    D = 0.4 * 30.0
    B = 30.0 - D
    assert np.isclose(res.L_profile[-1], B)
    inflow = 10.0 * z1 + 20.0 * z2
    outflow = D * res.x_profile[0] + B * res.x_profile[-1]
    rel_err = np.max(np.abs(outflow - inflow)) / np.max(inflow)
    assert rel_err < 1e-4
