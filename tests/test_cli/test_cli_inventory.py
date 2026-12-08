"""Tests for the CLI ``inventory`` subcommand (six-zone tritium inventory).

Expected values are hand-computed from the holdup definitions of the model
(Wang et al. 2022, DOI 10.1016/j.fusengdes.2022.113078):

* gas zones -- ideal-gas holdup ``H_V = P V (1 - eps) / (R T)``;
* liquid zones -- ``H_L = V eps / v_molar``.

For a pure-T2 profile the composition sums ``sum_i y_i alpha_i = 1`` and
``sum_i x_i alpha_i = 1``, so the zone inventories reduce to those two closed
forms and no VLE result enters the expectation.  The values below are
therefore independent of the code under test.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

#: CODATA 2018 molar gas constant [J/(mol K)] -- external constant.
R_GAS = 8.314462618

#: Liquid molar volume of T2 [m3/mol] used by the inventory model.
V_MOLAR_T2 = 2.245e-5

P_TOTAL = 101325.0
V_CONDENSER = 1e-3
V_REBOILER = 2e-4
EPS_CONDENSER = 0.01
EPS_REBOILER = 0.05
T_TOP = 24.0
T_BOT = 25.0
N_STAGES = 3

GEOMETRY = {
    "inside_diameter_m": 0.05,
    "HETP_m": 0.3,
    "condenser_volume_m3": V_CONDENSER,
    "reboiler_volume_m3": V_REBOILER,
    "eps_condenser": EPS_CONDENSER,
    "eps_stage": 0.02,
    "eps_reboiler": EPS_REBOILER,
    "eps_packing": 0.1,
}

# Ideal-gas holdup of the condenser and the reboiler drums.
EXPECTED_GAS_CONDENSER = P_TOTAL * V_CONDENSER * (1 - EPS_CONDENSER) / (R_GAS * T_TOP)
EXPECTED_GAS_REBOILER = P_TOTAL * V_REBOILER * (1 - EPS_REBOILER) / (R_GAS * T_BOT)
# Liquid holdup of the same two drums, pure T2.
EXPECTED_LIQUID_CONDENSER = V_CONDENSER * EPS_CONDENSER / V_MOLAR_T2
EXPECTED_LIQUID_REBOILER = V_REBOILER * EPS_REBOILER / V_MOLAR_T2


def _write_profiles(path: Path) -> None:
    """Write a flat-format profile JSON for a pure-T2 column."""
    temperatures = [
        T_TOP + (T_BOT - T_TOP) * k / (N_STAGES - 1) for k in range(N_STAGES)
    ]
    pure = [[0.0, 0.0, 0.0, 0.0, 0.0, 1.0] for _ in range(N_STAGES)]
    data = {
        "T_profile": temperatures,
        "x_profile": pure,
        "y_profile": pure,
        "L_profile": [0.0] * N_STAGES,
        "V_profile": [0.0] * N_STAGES,
        "condenser_duty": 0.0,
        "reboiler_duty": 0.0,
    }
    path.write_text(json.dumps(data), encoding="utf-8")


def _run_cli(args, timeout=60):
    """Run the CLI and return the completed process."""
    return subprocess.run(
        [sys.executable, "-m", "h2iso", "inventory", *args],
        capture_output=True,
        text=True,
        timeout=timeout,
    )


class TestInventoryColumn:
    """Happy path on a pure-T2 column profile."""

    def test_zone_inventories_match_holdup_definitions(self, tmp_path):
        """Gas/liquid zone holdups equal the hand-computed ideal-gas and
        liquid-volume values, and the totals are their sums."""
        profiles = tmp_path / "profiles.json"
        _write_profiles(profiles)
        config = tmp_path / "config.json"
        config.write_text(
            json.dumps(
                {
                    "profiles_path": str(profiles),
                    "pressure_Pa": P_TOTAL,
                    "column_name": "TEST",
                    "geometry": GEOMETRY,
                }
            ),
            encoding="utf-8",
        )

        out_dir = tmp_path / "out"
        result = _run_cli(["--config", str(config), "--output", str(out_dir), "--json"])

        assert result.returncode == 0, result.stderr
        payload = json.loads(result.stdout)

        assert payload["mode"] == "column"
        assert payload["column_name"] == "TEST"
        gas = payload["gas_phase_mol"]
        liquid = payload["liquid_phase_mol"]
        assert gas["condenser"] == pytest.approx(EXPECTED_GAS_CONDENSER, rel=1e-9)
        assert gas["reboiler"] == pytest.approx(EXPECTED_GAS_REBOILER, rel=1e-9)
        assert liquid["condenser"] == pytest.approx(EXPECTED_LIQUID_CONDENSER, rel=1e-6)
        assert liquid["reboiler"] == pytest.approx(EXPECTED_LIQUID_REBOILER, rel=1e-6)

        zones = [
            gas["condenser"],
            gas["packed_section"],
            gas["reboiler"],
            liquid["condenser"],
            liquid["packed_section"],
            liquid["reboiler"],
        ]
        assert all(z >= 0.0 for z in zones)
        assert gas["total"] == pytest.approx(
            gas["condenser"] + gas["packed_section"] + gas["reboiler"], rel=1e-12
        )
        assert liquid["total"] == pytest.approx(
            liquid["condenser"] + liquid["packed_section"] + liquid["reboiler"],
            rel=1e-12,
        )
        assert payload["total_mol"] == pytest.approx(sum(zones), rel=1e-12)
        # The packed section of a 3-stage column is not empty, so the total
        # must exceed the four drum zones alone.
        assert payload["total_mol"] > sum(
            [
                EXPECTED_GAS_CONDENSER,
                EXPECTED_GAS_REBOILER,
                EXPECTED_LIQUID_CONDENSER,
                EXPECTED_LIQUID_REBOILER,
            ]
        )
        assert (out_dir / "inventory.json").exists()


class TestInventoryErrors:
    """Input validation produces readable errors, not bare tracebacks."""

    def test_conflicting_input_sources_rejected(self, tmp_path):
        """A config with neither profiles_path nor feed is refused."""
        config = tmp_path / "config.json"
        config.write_text(json.dumps({"pressure_Pa": P_TOTAL}), encoding="utf-8")

        result = _run_cli(["--config", str(config), "--output", str(tmp_path / "out")])

        assert result.returncode == 1
        assert "must provide 'profiles_path'" in result.stderr
        assert "Traceback" not in result.stderr

    def test_unknown_geometry_field_rejected(self, tmp_path):
        """Unknown geometry keys are named in the error message."""
        profiles = tmp_path / "profiles.json"
        _write_profiles(profiles)
        geometry = dict(GEOMETRY)
        geometry["diameter_cm"] = 5.0
        config = tmp_path / "config.json"
        config.write_text(
            json.dumps({"profiles_path": str(profiles), "geometry": geometry}),
            encoding="utf-8",
        )

        result = _run_cli(["--config", str(config), "--output", str(tmp_path / "out")])

        assert result.returncode == 1
        assert "unknown field(s) in 'geometry': diameter_cm" in result.stderr
        assert "Traceback" not in result.stderr

    def test_profile_row_count_must_match_stages(self, tmp_path):
        """A profile whose x matrix has fewer rows than stages is refused.

        Silently accepting it would produce a wrong inventory: the packed
        section would be sized from a truncated composition matrix.
        """
        profiles = tmp_path / "profiles.json"
        _write_profiles(profiles)
        data = json.loads(profiles.read_text(encoding="utf-8"))
        data["x_profile"] = data["x_profile"][:1] * 2  # 2 rows, 3 stages
        profiles.write_text(json.dumps(data), encoding="utf-8")
        config = tmp_path / "config.json"
        config.write_text(
            json.dumps({"profiles_path": str(profiles), "geometry": GEOMETRY}),
            encoding="utf-8",
        )

        result = _run_cli(["--config", str(config), "--output", str(tmp_path / "out")])

        assert result.returncode == 1
        assert f"x profile must have shape ({N_STAGES}, 6)" in result.stderr
        assert "got (2, 6)" in result.stderr
        assert "Traceback" not in result.stderr
        assert not (tmp_path / "out" / "inventory.json").exists()

    def test_malformed_profile_profile_rejected(self, tmp_path):
        """A structurally impossible x-profile is rejected with its shape."""
        profiles = tmp_path / "profiles.json"
        _write_profiles(profiles)
        data = json.loads(profiles.read_text(encoding="utf-8"))
        data["x_profile"] = [
            [0.0, 0.0, 1.0],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, 1.0],
        ]
        profiles.write_text(json.dumps(data), encoding="utf-8")
        config = tmp_path / "config.json"
        config.write_text(
            json.dumps({"profiles_path": str(profiles), "geometry": GEOMETRY}),
            encoding="utf-8",
        )

        result = _run_cli(["--config", str(config), "--output", str(tmp_path / "out")])

        assert result.returncode == 1
        assert "x profile must have shape (3, 6)" in result.stderr
        assert "Traceback" not in result.stderr
