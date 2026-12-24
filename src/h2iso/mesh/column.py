"""N-stage distillation column NLP assembly and IPOPT solution.

Assembles N copies of the single-stage MESH equations into a complete
NLP (Nonlinear Programming) problem for CasADi/IPOPT.

Uses CMO (Constant Molar Overflow) assumption:
- L and V are fixed analytically from reflux ratio and feed condition
- Decision variables: T, x, y per stage only

Column configuration:
- Stage 1 = condenser (total condenser)
- Stage N = reboiler (partial)
- Feed enters at feed_stage (or multiple feeds via FeedSpec list)
- Specification: reflux ratio R and distillate-to-feed ratio D/F
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from h2iso._casadi import ca
from h2iso.mesh.efficiency import EfficiencySpec
from h2iso.mesh.enthalpy import (
    liquid_enthalpy_numeric,
    vapor_enthalpy_numeric,
)
from h2iso.mesh.geometry import ColumnGeometry
from h2iso.species import N_SPECIES, SPECIES_ORDER
from h2iso.vle.souers import pvap_sx


@dataclass
class FeedSpec:
    """Specification for a single feed stream."""

    stage: int  # 1-indexed from top
    flow: float  # mol/h
    composition: np.ndarray  # (6,)
    quality: float = 1.0  # q=1 saturated liquid


@dataclass
class ColumnSpec:
    """Column specification."""

    n_stages: int
    feed_stage: int  # 1-indexed from top (legacy single-feed)
    feed_flow: float  # mol/h (legacy single-feed)
    feed_composition: np.ndarray  # (6,) (legacy single-feed)
    pressure: float  # Pa (uniform for now)
    reflux_ratio: float
    distillate_to_feed: float  # D/F
    feed_quality: float = 1.0  # q=1 saturated liquid (legacy single-feed)
    feeds: list[FeedSpec] | None = None  # Multi-feed list (overrides legacy fields)
    eos: str = "souers"  # "souers" (default), "peng-robinson", or "wang2022"
    geometry: ColumnGeometry | None = None  # real hardware (holdup / HETP use)
    efficiency: EfficiencySpec | None = None  # stage efficiency; None = ideal stages
    pressure_ends: tuple[float, float] | None = (
        None  # (top_Pa, bottom_Pa) linear profile
    )

    def stage_pressures(self) -> np.ndarray:
        """Return stage-by-stage pressure array (Pa), uniform or linearly interpolated."""
        top, bottom = self.pressure_ends or (self.pressure, self.pressure)
        if not (np.isfinite(top) and np.isfinite(bottom) and min(top, bottom) > 0):
            raise ValueError("Column pressures must be finite and positive")
        return np.linspace(top, bottom, self.n_stages)

    def __post_init__(self):
        if self.n_stages < 2:
            raise ValueError(
                f"n_stages must be >= 2 (need condenser + reboiler); got {self.n_stages}"
            )
        if not (0.0 < self.distillate_to_feed < 1.0):
            raise ValueError(
                f"distillate_to_feed must lie in (0, 1); got {self.distillate_to_feed}"
            )
        # Feed stage range validation (PM4304).  An out-of-range stage is never
        # visited by the per-stage material-balance loop, so the feed is
        # silently dropped while still counted in the total feed flow: the
        # column returns a wrong answer with a "Solve_Succeeded" status.
        # Fail loudly at construction instead.
        for stage in self._feed_stages():
            if not (1 <= stage <= self.n_stages):
                raise ValueError(
                    f"feed stage {stage} is outside the valid range "
                    f"1..{self.n_stages}; an out-of-range feed would be "
                    "silently ignored"
                )
        if self.geometry is not None:
            self.geometry.validate()
        if self.efficiency is not None:
            # Validate shape/values eagerly so errors surface at construction,
            # not inside the NLP assembly.
            self.efficiency.to_matrix(self.n_stages, N_SPECIES)

    def _feed_stages(self) -> list[int]:
        """Stages of the feeds actually consumed (mirrors ``Column._get_feeds``)."""
        if self.feeds is not None:
            return [f.stage for f in self.feeds]
        return [self.feed_stage]


_CONVERGED_STATUSES = (
    "Solve_Succeeded",
    "Solved_To_Acceptable_Level",
    "Feasible_Point_Found",
)


def _convergence_info(stats: dict) -> dict:
    """Build the ``convergence_info`` dict recorded on a :class:`ColumnResult`.

    A column that did not converge still returns a result object with a
    (possibly meaningless) profile, so callers must branch on this dict.  In
    particular, tests that assert physical properties of the profile have
    historically guarded themselves with
    ``if not success: pytest.skip(...)`` — which turned a solver failure into
    a green suite.  The fix is on the test side (assert, do not skip); this
    helper only makes sure the dict carries the solver's own status string so
    a failing assertion can name it.
    """
    status = stats.get("return_status", "unknown")
    return {
        "status": status,
        "iterations": stats.get("iter_count", -1),
        "success": status in _CONVERGED_STATUSES,
    }


class NonNegativityClipWarning(UserWarning):
    """The solver exit clamp had to repair negative mole fractions."""


@dataclass(frozen=True)
class ClipStats:
    """How much of one composition matrix was clamped at the solver exit.

    All fields are zero when the solver respected the ``x, y >= 0`` bounds,
    which is the "nothing was repaired" case.  A non-empty record means the
    delivered profile differs from the raw solver output at those entries.
    """

    clipped_count: int = 0  # number of components negative before the clamp
    max_deficit: float = 0.0  # largest |negative value| before the clamp
    affected_rows: int = 0  # stage rows holding >= 1 clamped component


def _clip_nonnegative(profile: np.ndarray) -> tuple[np.ndarray, ClipStats]:
    """Clamp negative mole fractions to ``0.0`` and report what was clamped.

    IPOPT's bound handling lets a *converged* solution sit a hair below the
    ``>= 0`` bound: ``ipopt.bound_relax_factor`` relaxes the bound by a
    relative amount (default 1e-8) and ``constr_viol_tol`` (default 1e-4)
    accepts that much constraint violation outright.  The resulting
    ``-1e-14 .. -1e-6`` entries are physically impossible and poison every
    downstream ``log(x)`` / activity-coefficient / holdup / inventory
    integral, so the delivered profile is clamped here.

    The clamp is deliberately visible rather than silent: the counts and the
    largest deficit are returned so :class:`ColumnResult` can record them and
    the caller can be warned.  Convergence is *not* re-judged on the clamped
    array — this runs after the solver has already reported its status, so a
    non-converged solve keeps reporting as non-converged.

    Returns
    -------
    tuple[ndarray, ClipStats]
        The clamped copy (the input is never modified in place) and the
        record of what the clamp changed.
    """
    arr = np.asarray(profile, dtype=float)
    negative = arr < 0.0
    count = int(negative.sum())
    if count == 0:
        return arr, ClipStats()
    return (
        np.where(negative, 0.0, arr),
        ClipStats(
            clipped_count=count,
            max_deficit=-float(arr.min()),
            affected_rows=int(negative.any(axis=1).sum()),
        ),
    )


@dataclass(frozen=True)
class NonNegativityClip:
    """Record of the non-negativity clamp applied to the delivered profiles."""

    x: ClipStats = field(default_factory=ClipStats)  # x_profile
    y: ClipStats = field(default_factory=ClipStats)  # y_profile

    @property
    def clipped_count(self) -> int:
        """Total negative components clamped across x and y."""
        return self.x.clipped_count + self.y.clipped_count

    @property
    def max_deficit(self) -> float:
        """Largest |negative value| seen before the clamp."""
        return max(self.x.max_deficit, self.y.max_deficit)

    @property
    def affected_rows(self) -> int:
        """Stage rows touched by the clamp (x rows + y rows)."""
        return self.x.affected_rows + self.y.affected_rows


def _clamp_profiles(
    x_profile: np.ndarray, y_profile: np.ndarray
) -> tuple[np.ndarray, np.ndarray, NonNegativityClip]:
    """Clamp both composition matrices, warning once if anything was clamped."""
    x_clamped, x_stats = _clip_nonnegative(x_profile)
    y_clamped, y_stats = _clip_nonnegative(y_profile)
    clip = NonNegativityClip(x=x_stats, y=y_stats)
    if clip.clipped_count:  # no warning when nothing was repaired
        warnings.warn(
            f"column solution carries {clip.clipped_count} negative mole "
            f"fraction(s) (max deficit {clip.max_deficit:.3e}, "
            f"{clip.affected_rows} stage row(s)); clamped to 0.0 "
            f"[x: {x_stats.clipped_count} in {x_stats.affected_rows} row(s), "
            f"y: {y_stats.clipped_count} in {y_stats.affected_rows} row(s)]",
            NonNegativityClipWarning,
            stacklevel=3,
        )
    return x_clamped, y_clamped, clip


@dataclass
class ColumnResult:
    """Solution of the column NLP."""

    T_profile: np.ndarray  # (N,)
    x_profile: np.ndarray  # (N, 6)
    y_profile: np.ndarray  # (N, 6)
    L_profile: np.ndarray  # (N,)
    V_profile: np.ndarray  # (N,)
    condenser_duty: float  # W (negative = cooling)
    reboiler_duty: float  # W (positive = heating)
    convergence_info: dict = field(default_factory=dict)
    nonnegativity_clip: NonNegativityClip = field(default_factory=NonNegativityClip)
    # Optional extras (None unless computed / specified):
    holdup_l_profile: np.ndarray | None = None  # (N,) liquid holdup [mol/stage]
    holdup_v_profile: np.ndarray | None = None  # (N,) vapor holdup [mol/stage]
    murphree_eff: np.ndarray | None = None  # (N, Nc) applied stage efficiencies


class Column:
    """N-stage distillation column NLP builder and solver (CMO model)."""

    def __init__(self, spec: ColumnSpec):
        self.spec = spec
        self.N = spec.n_stages
        self.Nc = N_SPECIES

    def _get_feeds(self) -> list[FeedSpec]:
        """Get feed list (multi-feed or legacy single-feed)."""
        if self.spec.feeds is not None:
            return self.spec.feeds
        return [
            FeedSpec(
                stage=self.spec.feed_stage,
                flow=self.spec.feed_flow,
                composition=self.spec.feed_composition,
                quality=self.spec.feed_quality,
            )
        ]

    def _total_feed_flow(self) -> float:
        """Total feed flow across all feeds."""
        return sum(f.flow for f in self._get_feeds())

    def _compute_flows(self) -> tuple[np.ndarray, np.ndarray]:
        """Compute L and V profiles under CMO assumption.

        Returns (L[N], V[N]) arrays.
        For multi-feed: each feed at stage j adds q_k*F_k to L and
        subtracts (1-q_k)*F_k from V below that stage.
        """
        spec = self.spec
        F_total = self._total_feed_flow()
        D = spec.distillate_to_feed * F_total
        R = spec.reflux_ratio
        feeds = self._get_feeds()

        L = np.zeros(self.N)
        V = np.zeros(self.N)

        # Base flows (rectifying section = above all feeds)
        L_base = R * D
        V_base = (R + 1) * D

        for j in range(self.N):
            L[j] = L_base
            V[j] = V_base
            # Add contribution from each feed at or above this stage
            for f in feeds:
                feed_j = f.stage - 1  # 0-indexed
                if j >= feed_j:
                    L[j] += f.quality * f.flow
                if j > feed_j:
                    V[j] -= (1 - f.quality) * f.flow

        # Special: V[0] = 0 for total condenser (no vapor leaves)
        V[0] = 0.0
        # L[N-1] represents B (bottoms product flow)
        B = F_total - D
        L[-1] = B

        if np.any(V[1:] < 0) or np.any(L < 0):
            raise ValueError("CMO assumptions imply a negative internal flow")

        return L, V

    def build_nlp(self) -> dict[str, Any]:
        """Build the CasADi NLP for IPOPT.

        Under CMO, decision variables are T_j, x_j(6), y_j(6) per stage = 13*N.
        """
        N = self.N
        Nc = self.Nc
        spec = self.spec
        pressures = spec.stage_pressures()
        if spec.eos == "wang2022":
            from h2iso.vle.wang2022 import pvap_sx as saturation_pressure
        else:
            saturation_pressure = pvap_sx
        feeds = self._get_feeds()
        F_total = self._total_feed_flow()
        D = spec.distillate_to_feed * F_total
        B = F_total - D

        # Build feed map: stage_index -> (flow, composition) for that feed
        feed_map: dict[int, list[tuple[float, np.ndarray]]] = {}
        for f in feeds:
            j = f.stage - 1  # 0-indexed
            if not (0 <= j < N):
                # Defense in depth (PM4304): never silently drop a feed even if
                # the spec was mutated after construction.
                raise ValueError(
                    f"feed stage {f.stage} is outside the valid range 1..{N}; "
                    "an out-of-range feed would be silently ignored"
                )
            feed_map.setdefault(j, []).append((f.flow, f.composition))

        L, V = self._compute_flows()

        # Stage-efficiency matrix; None reproduces the ideal-stage equilibrium
        # constraints exactly (backward compatible).
        eff_matrix = None
        if spec.efficiency is not None:
            eff_matrix = spec.efficiency.to_matrix(N, Nc)

        # Decision variables per stage: T(1) + x(6) + y(6) = 13
        n_vars_per_stage = 1 + Nc + Nc  # 13

        w = []
        w0 = []
        lbw = []
        ubw = []
        g = []
        lbg = []
        ubg = []

        T_vars = []
        x_vars = []
        y_vars = []

        # Initial guess: use linear composition profile for better convergence
        # Top (distillate-like): enrich light key, bottom: deplete light key
        # Use flow-weighted average composition for multi-feed
        z_avg = np.zeros(Nc)
        for f in feeds:
            z_avg += f.flow * f.composition
        z_avg /= F_total

        x_top_init = z_avg.copy()
        x_bot_init = z_avg.copy()
        # Find dominant component and boost it at top
        i_light = int(np.argmax(z_avg))
        x_top_init[i_light] = min(0.99, z_avg[i_light] * 1.05)
        # Normalize
        x_top_init /= x_top_init.sum()
        # Bottom: reduce light key
        x_bot_init[i_light] = max(0.01, z_avg[i_light] * 0.5)
        x_bot_init /= x_bot_init.sum()

        # Linear T profile (increasing from top to bottom)
        T_init = np.linspace(23.5, 24.5, N)

        for j in range(N):
            frac = j / max(N - 1, 1)
            x_j_init = (1 - frac) * x_top_init + frac * x_bot_init

            # Temperature
            T_j = ca.SX.sym(f"T_{j}")
            T_vars.append(T_j)
            w.append(T_j)
            w0.append(T_init[j])
            lbw.append(14.0)
            ubw.append(35.0)

            # Liquid composition
            x_j = ca.SX.sym(f"x_{j}", Nc)
            x_vars.append(x_j)
            for i in range(Nc):
                w.append(x_j[i])
                w0.append(x_j_init[i])
                lbw.append(0.0)
                ubw.append(1.0)

            # Vapor composition
            y_j = ca.SX.sym(f"y_{j}", Nc)
            y_vars.append(y_j)
            for i in range(Nc):
                w.append(y_j[i])
                w0.append(x_j_init[i])
                lbw.append(0.0)
                ubw.append(1.0)

        # === Constraints ===

        for j in range(N):
            # --- Equilibrium ---
            P = pressures[j]
            if j == 0:
                # Total condenser: x_0 = y_0 (saturated liquid = vapor composition)
                for i in range(Nc):
                    g.append(x_vars[0][i] - y_vars[0][i])
                    lbg.append(0.0)
                    ubg.append(0.0)
            else:
                # VLE: y_j = K_j * x_j where K = Psat/P (modified Raoult).
                # With an EfficiencySpec the constraint is modified (see
                # h2iso.mesh.efficiency): Murphree uses the vapour entering
                # from below (y_{j+1}); vaporization scales K.
                for i, sp in enumerate(SPECIES_ORDER):
                    Psat_i = saturation_pressure(T_vars[j], sp)
                    K_i = Psat_i / P
                    if eff_matrix is None:
                        g.append(y_vars[j][i] - K_i * x_vars[j][i])
                    elif spec.efficiency.mode == "vaporization":
                        g.append(y_vars[j][i] - eff_matrix[j, i] * K_i * x_vars[j][i])
                    elif j == N - 1:
                        # Reboiler: no entering vapour; kept as an equilibrium
                        # stage (standard practice).
                        g.append(y_vars[j][i] - K_i * x_vars[j][i])
                    else:
                        y_in = y_vars[j + 1][i]
                        E = eff_matrix[j, i]
                        g.append(
                            y_vars[j][i] - (y_in + E * (K_i * x_vars[j][i] - y_in))
                        )
                    lbg.append(0.0)
                    ubg.append(0.0)

            # --- Summation ---
            g.append(ca.sum1(x_vars[j]) - 1.0)
            lbg.append(0.0)
            ubg.append(0.0)

            if j == 0:
                # Bubble point equation: sum(K_i * x_0_i) = 1
                # This constrains T_0 (replaces redundant sum(y_0)=1)
                bp_sum = ca.SX(0)
                for i, sp in enumerate(SPECIES_ORDER):
                    Psat_i = saturation_pressure(T_vars[0], sp)
                    bp_sum = bp_sum + (Psat_i / P) * x_vars[0][i]
                g.append(bp_sum - 1.0)
                lbg.append(0.0)
                ubg.append(0.0)
            else:
                g.append(ca.sum1(y_vars[j]) - 1.0)
                lbg.append(0.0)
                ubg.append(0.0)

            # --- Material Balance (Nc-1 independent components) ---
            # Under CMO + summation, sum of all component MBs = 0, so one is redundant.
            # Drop last component (index Nc-1).
            for i in range(Nc - 1):
                if j == 0:
                    # Condenser: V[1]*y[1]_i + F_0*z_i = (L[0] + D)*x[0]_i
                    # Under CMO: V[1] = (R+1)*D and L[0] = R*D; if a feed
                    # enters the condenser, _compute_flows already routes its
                    # liquid contribution into L[0] (L[0] = R*D + q*F), so the
                    # drum outflow (L[0] + D) stays consistent with the feed
                    # term added below.
                    mb = V[1] * y_vars[1][i] - (L[0] + D) * x_vars[0][i]
                    # Add feed if condenser is a feed stage
                    if j in feed_map:
                        for f_flow, f_z in feed_map[j]:
                            mb = mb + f_flow * f_z[i]
                elif j == N - 1:
                    # Reboiler: L[N-2]*x[N-2]_i - V[N-1]*y[N-1]_i - B*x[N-1]_i = 0
                    mb = (
                        L[j - 1] * x_vars[j - 1][i]
                        - V[j] * y_vars[j][i]
                        - B * x_vars[j][i]
                    )
                    # Add feed if reboiler is a feed stage
                    if j in feed_map:
                        for f_flow, f_z in feed_map[j]:
                            mb = mb + f_flow * f_z[i]
                else:
                    # Internal: L[j-1]*x[j-1] + V[j+1]*y[j+1] + F_j*z - L[j]*x[j] - V[j]*y[j] = 0
                    mb = (
                        L[j - 1] * x_vars[j - 1][i]
                        + V[j + 1] * y_vars[j + 1][i]
                        - L[j] * x_vars[j][i]
                        - V[j] * y_vars[j][i]
                    )
                    # Add feed(s) at this stage
                    if j in feed_map:
                        for f_flow, f_z in feed_map[j]:
                            mb = mb + f_flow * f_z[i]

                g.append(mb)
                lbg.append(0.0)
                ubg.append(0.0)

        # Formulate NLP (feasibility: f=0)
        w_vec = ca.vertcat(*w)
        g_vec = ca.vertcat(*g)

        nlp = {"x": w_vec, "f": ca.SX(0), "g": g_vec}

        opts = {
            "ipopt.max_iter": 3000,
            "ipopt.tol": 1e-8,
            "ipopt.bound_relax_factor": 0.0,
            "ipopt.print_level": 0,
            "print_time": False,
            "ipopt.sb": "yes",
        }
        solver = ca.nlpsol("column", "ipopt", nlp, opts)

        return {
            "solver": solver,
            "x0": np.array(w0),
            "lbx": np.array(lbw),
            "ubx": np.array(ubw),
            "lbg": np.array(lbg),
            "ubg": np.array(ubg),
            "n_vars_per_stage": n_vars_per_stage,
        }

    def solve(self, x0: np.ndarray | None = None) -> ColumnResult:
        """Solve the column NLP.

        Routes to ColumnPR (scipy-based, no CasADi) when eos="peng-robinson".

        Parameters
        ----------
        x0 : ndarray, optional
            Initial guess vector. If None, uses default linear profile.

        Returns
        -------
        ColumnResult
        """
        if self.spec.eos == "peng-robinson":
            if self.spec.efficiency is not None:
                raise NotImplementedError(
                    "efficiency models are only implemented for the default "
                    "CasADi solver; the peng-robinson ColumnPR path assumes "
                    "ideal equilibrium stages"
                )
            pr_solver = ColumnPR(self.spec)
            return pr_solver.solve()

        nlp_data = self.build_nlp()
        solver = nlp_data["solver"]

        if x0 is None:
            x0 = nlp_data["x0"]

        sol = solver(
            x0=x0,
            lbx=nlp_data["lbx"],
            ubx=nlp_data["ubx"],
            lbg=nlp_data["lbg"],
            ubg=nlp_data["ubg"],
        )

        w_opt = np.array(sol["x"]).flatten()
        stats = solver.stats()

        result = self._extract_result(w_opt, stats)
        return self._attach_holdup(result)

    def _attach_holdup(self, result: ColumnResult) -> ColumnResult:
        """Populate per-stage holdup when a geometry is attached to the spec.

        Uses :mod:`h2iso.mesh.holdup` (tray or packed correlations,
        selected by ``geometry.column_type``); leaves the profiles as
        ``None`` when no geometry is given (historical behaviour).
        """
        if self.spec.geometry is None:
            return result
        from h2iso.mesh.holdup import evaluate_column_holdup

        hol = evaluate_column_holdup(
            result, self.spec.geometry, pressure=self.spec.pressure
        )
        result.holdup_l_profile = hol.liquid_mol_per_stage
        result.holdup_v_profile = hol.vapor_mol_per_stage
        return result

    def _extract_result(self, w_opt: np.ndarray, stats: dict) -> ColumnResult:
        """Extract profiles from flat solution vector."""
        N = self.N
        Nc = self.Nc
        n_per = 1 + Nc + Nc  # 13 vars per stage

        T_prof = np.zeros(N)
        x_prof = np.zeros((N, Nc))
        y_prof = np.zeros((N, Nc))

        for j in range(N):
            offset = j * n_per
            T_prof[j] = w_opt[offset]
            x_prof[j, :] = w_opt[offset + 1 : offset + 1 + Nc]
            y_prof[j, :] = w_opt[offset + 1 + Nc : offset + 1 + 2 * Nc]

        # Solver exit clamp: IPOPT may leave components a hair below zero.
        # Applied before the duties so the enthalpy calls see exactly the
        # composition that is delivered (and the convergence status, already
        # read from ``stats``, is *not* recomputed here).
        x_prof, y_prof, clip = _clamp_profiles(x_prof, y_prof)

        L, V = self._compute_flows()

        # Compute heat duties from enthalpy differences
        x_top = x_prof[0]
        x_bot = x_prof[-1]

        H_V_top = vapor_enthalpy_numeric(T_prof[1], x_top)
        H_L_top = liquid_enthalpy_numeric(T_prof[0], x_top)
        Q_cond = -V[1] * (H_V_top - H_L_top) / 3600.0  # W

        H_L_bot = liquid_enthalpy_numeric(T_prof[-1], x_bot)
        H_V_bot = vapor_enthalpy_numeric(T_prof[-1], x_bot)
        Q_reb = V[-1] * (H_V_bot - H_L_bot) / 3600.0  # W

        murphree_eff = None
        if self.spec.efficiency is not None and self.spec.efficiency.mode == "murphree":
            murphree_eff = self.spec.efficiency.to_matrix(N, Nc)

        return ColumnResult(
            T_profile=T_prof,
            x_profile=x_prof,
            y_profile=y_prof,
            L_profile=L,
            V_profile=V,
            condenser_duty=Q_cond,
            reboiler_duty=Q_reb,
            convergence_info=_convergence_info(stats),
            nonnegativity_clip=clip,
            murphree_eff=murphree_eff,
        )


class ColumnPR:
    """N-stage column solved with PR EOS K-values via scipy (no CasADi).

    Uses stage-wise bubble-point / sum-rates iteration with PR K-values.
    Simpler and slower than the CasADi NLP, but allows drop-in EOS switching.

    算法：Wang-Henke bubble-point method
    1. Guess T(x) profile
    2. For given x, compute K_i = φ_i^L / φ_i^V (PR EOS)
    3. Solve tridiag matrix for x
    4. Bubble-point T: Σ K_i(T)*x_i = 1
    5. Repeat until convergence
    """

    def __init__(self, spec: ColumnSpec, max_iter: int = 200, tol: float = 1e-4):
        self.spec = spec
        self.N = spec.n_stages
        self.Nc = N_SPECIES
        self.max_iter = max_iter
        self.tol = tol
        self.P = spec.pressure
        self.R = spec.reflux_ratio
        self.DF = spec.distillate_to_feed
        column = Column(spec)
        self.F = column._total_feed_flow()  # total feed mol/h across all feeds
        self.feed_rhs = np.zeros((self.N, self.Nc))
        for f in column._get_feeds():
            self.feed_rhs[f.stage - 1] += f.flow * f.composition
        self.pressures = spec.stage_pressures()

        D = self.DF * self.F
        self.B = self.F - D  # bottoms flow
        # Reuse Column._compute_flows() for multi-feed CMO consistency
        # (already enforces V[0] = 0.0 for total condenser and L[-1] = B).
        self.L, self.V = column._compute_flows()

    def solve(self) -> ColumnResult:
        from h2iso.mesh.enthalpy import liquid_enthalpy_numeric, vapor_enthalpy_numeric
        from h2iso.vle.quantum import fugacity_correction

        N = self.N
        F = self.F
        L = self.L
        V = self.V
        D = self.DF * F
        B = self.B

        # Initial T profile: linear from feed T to reboiler T
        T = np.linspace(23.0, 25.0, N)

        # Initial x, y: uniform for first iteration, then updated
        x_current = np.tile(np.ones(self.Nc) / self.Nc, (N, 1))
        y_current = x_current.copy()
        x_prev = None  # last iterate; nothing to compare against on pass 1

        for it in range(self.max_iter):
            # --- Step 1: Compute K-values (PR or Souers) ---
            K_matrix = np.zeros((N, self.Nc))
            if self.spec.eos == "peng-robinson":
                from h2iso.vle.peng_robinson import kvalue as k_pr

                for j in range(N):
                    K_matrix[j, :] = k_pr(
                        T[j], self.pressures[j], x_current[j], y=y_current[j]
                    )
            else:
                from h2iso.vle.souers import pvap

                for j in range(N):
                    for i, sp in enumerate(SPECIES_ORDER):
                        Psat = pvap(T[j], sp)
                        phi_corr = fugacity_correction(T[j], sp)
                        K_matrix[j, i] = Psat * phi_corr / self.pressures[j]

            # --- Step 2: Tridiagonal solve for liquid composition x ---
            #
            # Row j of the component balance (total condenser on stage 1,
            # partial reboiler on stage N):
            #
            #   L[j-1]*x[j-1] - (L[j] + V[j]*K[j])*x[j] + V[j+1]*K[j+1]*x[j+1]
            #       = -F_j*z_j  (feeds on stage j)
            #
            # _tridiag_solve expects (sub, diag, sup, rhs): sub[j] multiplies
            # x[j-1], sup[j] multiplies x[j+1].  The first row has no sub
            # entry and the last row has no sup entry; Thomas never reads
            # sub[0] or sup[N-1], so filling them with each other's values
            # silently drops the only off-diagonal term of both end rows --
            # and both end compositions then fall back to the uniform
            # placeholder after normalisation.
            x_new = np.zeros((N, self.Nc))
            for i in range(self.Nc):
                K = K_matrix[:, i]
                sub_j = np.zeros(N)  # multiplies x[j-1]
                diag_j = np.zeros(N)
                sup_j = np.zeros(N)  # multiplies x[j+1]
                d_j = -self.feed_rhs[:, i]

                for j in range(N):
                    if j == 0:  # condenser
                        sub_j[j] = 0.0  # no x[-1]
                        diag_j[j] = -(L[0] + D)
                        sup_j[j] = V[1] * K[1]
                    elif j < N - 1:
                        sub_j[j] = L[j - 1]
                        diag_j[j] = -(L[j] + V[j] * K[j])
                        sup_j[j] = V[j + 1] * K[j + 1]
                    else:  # reboiler
                        sub_j[j] = L[j - 1]
                        diag_j[j] = -(V[j] * K[j] + B)
                        sup_j[j] = 0.0  # no x[N]

                # Thomas algorithm
                x_new[:, i] = _tridiag_solve(sub_j, diag_j, sup_j, d_j)

            # Clamp negative numerical noise and normalize x per stage
            x_new = np.maximum(x_new, 0.0)
            for j in range(N):
                s = x_new[j].sum()
                if s > 0:
                    x_new[j] = x_new[j] / s
                else:
                    x_new[j] = np.ones(self.Nc) / self.Nc

            # Update current x and vapor composition y for next iteration's K-value
            x_current = x_new.copy()
            y_new = K_matrix * x_new
            y_sums = y_new.sum(axis=1, keepdims=True)
            y_current = np.where(
                y_sums > 1e-30, y_new / np.maximum(y_sums, 1e-30), x_new
            )

            # --- Step 3: Bubble-point temperature update ---
            T_new = np.zeros(N)
            for j in range(N):
                x_j = x_new[j]
                # Solve Σ K_i(T, x_j) * x_j,i = 1 for T, with this stage's
                # composition (not an average or a placeholder).
                T_new[j] = _bubble_temperature(
                    T[j], x_j, self.pressures[j], self.spec.eos
                )

            # --- Step 4: Check convergence ---
            dT = np.abs(T - T_new).max()
            # Compare against the previous iterate; on the first pass there is
            # none, so dx must not be able to report "already converged".
            dx = np.inf if x_prev is None else np.abs(x_new - x_prev).max()
            T = T_new
            x_prev = x_new

            if dT < self.tol and dx < self.tol:
                # Converged: compute outputs
                x_prof = x_new
                y_prof = np.zeros_like(x_new)
                for j in range(N):
                    y_prof[j] = K_matrix[j] * x_prof[j]
                    y_prof[j] = y_prof[j] / y_prof[j].sum()

                # CMO: the liquid leaving the reboiler is the bottoms product.
                # This matches Column.solve / _compute_flows ("L[N-1]
                # represents B"), so callers see one convention on both paths.
                L_out = L.copy()
                L_out[-1] = B

                # Same solver-exit clamp as the CasADi path (the tridiagonal
                # solve can hand back a small negative before normalisation;
                # convergence above was judged on the raw iterate).
                x_prof, y_prof, clip = _clamp_profiles(x_prof, y_prof)

                # Heat duties from enthalpy
                x_top = x_prof[0]
                x_bot = x_prof[-1]
                T_top = T[0]
                T_bot = T[-1]

                H_V_top = vapor_enthalpy_numeric(
                    T[1] if N > 1 else T_top, x_prof[1] if N > 1 else x_top
                )
                H_L_top = liquid_enthalpy_numeric(T_top, x_top)
                Q_cond = -V[1] * (H_V_top - H_L_top) / 3600.0

                H_L_bot = liquid_enthalpy_numeric(T_bot, x_bot)
                H_V_bot = vapor_enthalpy_numeric(T_bot, x_bot)
                Q_reb = V[-1] * (H_V_bot - H_L_bot) / 3600.0

                return ColumnResult(
                    T_profile=T,
                    x_profile=x_prof,
                    y_profile=y_prof,
                    L_profile=L_out,
                    V_profile=V,
                    condenser_duty=Q_cond,
                    reboiler_duty=Q_reb,
                    nonnegativity_clip=clip,
                    convergence_info={
                        "status": "Converged",
                        "success": True,
                        "iterations": it + 1,
                    },
                )

        # Did not converge
        x_new, _, clip = _clamp_profiles(x_new, np.zeros((N, self.Nc)))
        L_out = L.copy()
        L_out[-1] = B  # same L[-1] = B convention as the converged return
        return ColumnResult(
            T_profile=T,
            x_profile=x_new,
            y_profile=np.zeros((N, self.Nc)),
            L_profile=L_out,
            V_profile=V,
            condenser_duty=0.0,
            reboiler_duty=0.0,
            nonnegativity_clip=clip,
            convergence_info={
                "status": "Not converged",
                "success": False,
                "iterations": self.max_iter,
            },
        )


def _tridiag_solve(a, b, c, d):
    """Thomas algorithm for tridiagonal linear system."""
    n = len(d)
    c_prime = np.zeros(n - 1)
    d_prime = np.zeros(n)

    c_prime[0] = c[0] / b[0] if abs(b[0]) > 1e-15 else 0.0
    d_prime[0] = d[0] / b[0] if abs(b[0]) > 1e-15 else 0.0

    for i in range(1, n):
        # The sub-diagonal term a[i]*c_prime[i-1] must be eliminated on every
        # row, including the last one (where c_prime[i] is not stored).
        denom = b[i] - a[i] * c_prime[i - 1]
        if abs(denom) < 1e-15:
            denom = 1e-15
        if i < n - 1:
            c_prime[i] = c[i] / denom
        d_prime[i] = (d[i] - a[i] * d_prime[i - 1]) / denom

    x = np.zeros(n)
    x[-1] = d_prime[-1]
    for i in range(n - 2, -1, -1):
        x[i] = d_prime[i] - c_prime[i] * x[i + 1]

    return x


def _bubble_temperature(T_guess, x, P, eos):
    """Solve Σ K_i(T, x) * x_i = 1 for T using Newton iteration.

    ``x`` is the composition of the stage whose bubble point is wanted.  For
    the PR path it must be passed to the fugacity calculation as well: K is a
    function of the liquid composition through the mixing rules, so evaluating
    it at a placeholder mixture solves a different equation than the one whose
    root is being reported.
    """
    T = T_guess
    for _ in range(10):
        if eos == "peng-robinson":
            from h2iso.vle.peng_robinson import kvalue as k_fn

            K = np.asarray(k_fn(T, P, x))
        else:
            from h2iso.vle.quantum import fugacity_correction
            from h2iso.vle.souers import pvap

            K = np.zeros(6)
            for i, sp in enumerate(SPECIES_ORDER):
                K[i] = pvap(float(T), sp) * fugacity_correction(float(T), sp) / P

        f = np.sum(K * x) - 1.0
        dT = 0.05
        if eos == "peng-robinson":
            K_plus = np.asarray(k_fn(T + dT, P, x))
        else:
            K_plus = np.zeros(6)
            for i, sp in enumerate(SPECIES_ORDER):
                K_plus[i] = (
                    pvap(float(T + dT), sp) * fugacity_correction(float(T + dT), sp) / P
                )
        df = (np.sum(K_plus * x) - 1.0 - f) / dT

        if abs(df) < 1e-10:
            break
        T -= f / df
        T = np.clip(T, 15.0, 35.0)

        if abs(f) < 1e-6:
            break

    return T
