"""Tests for the CLI ``purify`` subcommand (non-condensable He purge design).

The key expectation is the equilibrium-vent invariant: an ideal purge vents
condensables in proportion to their vapour mole fraction, so

    loss_per_he_mol = (1 - y_He) / y_He                                (exact)

which follows from the vent mass balance alone -- no VLE model enters it.
"""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

HE_FLOW = 0.5
HE_ENRICHMENT = 0.9
PRESSURE = 101325.0
PRODUCT_FLOW = 50.0
N_STAGES = 2

EXPECTED_LOSS_PER_HE = (1.0 - HE_ENRICHMENT) / HE_ENRICHMENT
EXPECTED_TOTAL_LOSS = HE_FLOW * EXPECTED_LOSS_PER_HE


def _write_profiles(path: Path) -> None:
    """Write a flat-format profile JSON for a pure-D2 column top."""
    pure_d2 = [0.0, 0.0, 0.0, 1.0, 0.0, 0.0]  # H2, HD, HT, D2, DT, T2
    data = {
        "T_profile": [23.6] * N_STAGES,
        "x_profile": [pure_d2] * N_STAGES,
        "y_profile": [pure_d2] * N_STAGES,
        "L_profile": [0.0] * N_STAGES,
        "V_profile": [0.0] * N_STAGES,
        "condenser_duty": 0.0,
        "reboiler_duty": 0.0,
    }
    path.write_text(json.dumps(data), encoding="utf-8")


def _run_cli(args, timeout=60):
    """Run the CLI and return the completed process."""
    return subprocess.run(
        [sys.executable, "-m", "h2iso", "purify", *args],
        capture_output=True,
        text=True,
        timeout=timeout,
    )


def _purge_config(profiles: Path, **overrides) -> dict:
    """Assemble a purge config with optional overrides of the purge section."""
    purge = {
        "he_flow_mol_h": HE_FLOW,
        "he_enrichment": HE_ENRICHMENT,
        "pressure_Pa": PRESSURE,
        "margin_K": 0.5,
        "product_flow_mol_h": PRODUCT_FLOW,
    }
    purge.update(overrides)
    return {"profiles_path": str(profiles), "column_name": "TEST", "purge": purge}


class TestPurifyDesign:
    """Happy path: condensable loss obeys the equilibrium-vent balance."""

    def test_condensable_loss_matches_vent_balance(self, tmp_path):
        """loss_per_he_mol equals (1-y_He)/y_He and the tritium loss is zero
        for a tritium-free top product."""
        profiles = tmp_path / "profiles.json"
        _write_profiles(profiles)
        config = tmp_path / "config.json"
        config.write_text(json.dumps(_purge_config(profiles)), encoding="utf-8")

        out_dir = tmp_path / "out"
        result = _run_cli(["--config", str(config), "--output", str(out_dir), "--json"])

        assert result.returncode == 0, result.stderr
        payload = json.loads(result.stdout)

        assert payload["column"] == "TEST"
        assert payload["he_flow_mol_h"] == pytest.approx(HE_FLOW, rel=1e-12)
        assert payload["he_enrichment"] == pytest.approx(HE_ENRICHMENT, rel=1e-12)
        assert payload["pressure_Pa"] == pytest.approx(PRESSURE, rel=1e-12)
        assert payload["loss_per_he_mol"] == pytest.approx(
            EXPECTED_LOSS_PER_HE, rel=1e-9
        )
        assert payload["loss_total_mol_h"] == pytest.approx(
            EXPECTED_TOTAL_LOSS, rel=1e-9
        )
        # Pure D2 top product carries no tritium atoms at all.
        assert payload["tritium_loss_mol_h"] == pytest.approx(0.0, abs=1e-18)

        losses = payload["condensable_loss_mol_h"]
        assert isinstance(losses, dict) and losses
        assert all(v >= 0.0 for v in losses.values())
        assert sum(losses.values()) == pytest.approx(
            payload["loss_total_mol_h"], rel=1e-12
        )

        # A helium enrichment is a mole fraction, so its feasible maximum is
        # bounded to (0, 1) by definition.
        assert 0.0 < payload["max_feasible_enrichment"] < 1.0
        assert isinstance(payload["feasible"], bool)
        assert (out_dir / "purification.json").exists()


class TestPurifyErrors:
    """Input validation produces readable errors, not bare tracebacks."""

    def test_missing_purge_field_rejected(self, tmp_path):
        """A purge section without he_enrichment is named in the error."""
        profiles = tmp_path / "profiles.json"
        _write_profiles(profiles)
        config = _purge_config(profiles)
        del config["purge"]["he_enrichment"]
        config_path = tmp_path / "config.json"
        config_path.write_text(json.dumps(config), encoding="utf-8")

        result = _run_cli(
            ["--config", str(config_path), "--output", str(tmp_path / "o")]
        )

        assert result.returncode == 1
        assert "missing required field(s) in 'purge': he_enrichment" in result.stderr
        assert "Traceback" not in result.stderr

    def test_physical_enrichment_bounds_enforced(self, tmp_path):
        """he_enrichment = 1.5 is rejected by the PurgeSpec guard."""
        profiles = tmp_path / "profiles.json"
        _write_profiles(profiles)
        config = _purge_config(profiles, he_enrichment=1.5)
        config_path = tmp_path / "config.json"
        config_path.write_text(json.dumps(config), encoding="utf-8")

        result = _run_cli(
            ["--config", str(config_path), "--output", str(tmp_path / "o")]
        )

        assert result.returncode == 1
        assert "purge design failed" in result.stderr
        assert "he_enrichment must be in (0, 1)" in result.stderr
        assert "Traceback" not in result.stderr
