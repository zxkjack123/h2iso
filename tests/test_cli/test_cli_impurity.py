"""Tests for the CLI ``impurity`` subcommand (per-species disposition).

Expectations come from the disposition definitions, not from the code:

* He isotopes are non-condensable -> all of the feed leaves with the top.
* Species below their triple point deposit -> nothing reaches the top, and the
  dissolved trace is capped at the solubility allowance
  ``dissolved = liquid_flow * solubility_ppm * 1e-6``;
  the remainder is allocated to the frozen-out stream.
"""

from __future__ import annotations

import json
import subprocess
import sys

import pytest

FEED_FLOW = 100.0
LIQUID_FLOW = 50.0
SOLUBILITY_N2_PPM = 0.3
T_MIN = 20.0
T_MAX = 300.0

FEED_COMPOSITION = {"N2": 0.001, "CH4": 0.0005, "CO": 0.0002}

N2_FEED = FEED_COMPOSITION["N2"] * FEED_FLOW
CH4_FEED = FEED_COMPOSITION["CH4"] * FEED_FLOW
CO_FEED = FEED_COMPOSITION["CO"] * FEED_FLOW
N2_DISSOLVED = LIQUID_FLOW * SOLUBILITY_N2_PPM * 1e-6
N2_FROZEN = N2_FEED - N2_DISSOLVED


def _run_cli(args, timeout=60):
    """Run the CLI and return the completed process."""
    return subprocess.run(
        [sys.executable, "-m", "h2iso", "impurity", *args],
        capture_output=True,
        text=True,
        timeout=timeout,
    )


def _config(**overrides) -> dict:
    """Assemble an impurity config with optional overrides."""
    base = {
        "feed_composition": dict(FEED_COMPOSITION),
        "feed_flow_mol_h": FEED_FLOW,
        "T_min": T_MIN,
        "T_max": T_MAX,
        "liquid_flow_mol_h": LIQUID_FLOW,
        "solubility_ppm": {"N2": SOLUBILITY_N2_PPM, "CH4": 0.0, "CO": 0.0},
    }
    base.update(overrides)
    return base


class TestImpurityDisposition:
    """Happy path: deposition species never reach the top product."""

    def test_frozen_species_are_mass_balanced(self, tmp_path):
        """to_top + dissolved + frozen reproduces the species feed flow."""
        config = tmp_path / "config.json"
        config.write_text(json.dumps(_config()), encoding="utf-8")

        out_dir = tmp_path / "out"
        result = _run_cli(["--config", str(config), "--output", str(out_dir), "--json"])

        assert result.returncode == 0, result.stderr
        payload = json.loads(result.stdout)

        assert payload["T_min_K"] == pytest.approx(T_MIN, rel=1e-12)
        assert payload["T_max_K"] == pytest.approx(T_MAX, rel=1e-12)
        assert payload["feed_flow_mol_h"] == pytest.approx(FEED_FLOW, rel=1e-12)

        by_species = {item["species"]: item for item in payload["species"]}
        assert set(by_species) == {"N2", "CH4", "CO"}

        # 20 K is below the triple points of N2 (63.15 K), CH4 (90.69 K) and
        # CO (68.16 K), so all three deposit and none reaches the top.
        for item in by_species.values():
            assert item["status"] == "frozen_out"
            assert item["to_top_mol_h"] == pytest.approx(0.0, abs=1e-18)

        n2 = by_species["N2"]
        assert n2["feed_mol_h"] == pytest.approx(N2_FEED, rel=1e-12)
        assert n2["dissolved_mol_h"] == pytest.approx(N2_DISSOLVED, rel=1e-12)
        assert n2["frozen_mol_h"] == pytest.approx(N2_FROZEN, rel=1e-12)

        # Zero solubility allowance -> the whole feed deposits.
        for species, feed in (("CH4", CH4_FEED), ("CO", CO_FEED)):
            assert by_species[species]["dissolved_mol_h"] == pytest.approx(
                0.0, abs=1e-18
            )
            assert by_species[species]["frozen_mol_h"] == pytest.approx(feed, rel=1e-12)

        for item in by_species.values():
            assert item["to_top_mol_h"] + item["dissolved_mol_h"] + item[
                "frozen_mol_h"
            ] == pytest.approx(item["feed_mol_h"], rel=1e-12)

        totals = payload["totals_mol_h"]
        assert totals["to_top"] == pytest.approx(0.0, abs=1e-18)
        assert totals["dissolved"] == pytest.approx(N2_DISSOLVED, rel=1e-12)
        assert totals["frozen"] == pytest.approx(
            N2_FROZEN + CH4_FEED + CO_FEED, rel=1e-12
        )
        assert (out_dir / "impurity_disposition.json").exists()


class TestImpurityErrors:
    """Input validation produces readable errors, not bare tracebacks."""

    def test_missing_window_field_rejected(self, tmp_path):
        """A config without T_max is refused and names the field."""
        config = _config()
        del config["T_max"]
        config_path = tmp_path / "config.json"
        config_path.write_text(json.dumps(config), encoding="utf-8")

        result = _run_cli(
            ["--config", str(config_path), "--output", str(tmp_path / "o")]
        )

        assert result.returncode == 1
        assert "missing required field(s) in 'config': T_max" in result.stderr
        assert "Traceback" not in result.stderr

    def test_unknown_species_rejected(self, tmp_path):
        """An unsupported species is named together with the supported list."""
        config = _config(feed_composition={"Ar": 0.001})
        config_path = tmp_path / "config.json"
        config_path.write_text(json.dumps(config), encoding="utf-8")

        result = _run_cli(
            ["--config", str(config_path), "--output", str(tmp_path / "o")]
        )

        assert result.returncode == 1
        assert "unknown species in 'feed_composition': Ar" in result.stderr
        assert "supported:" in result.stderr
        assert "Traceback" not in result.stderr
