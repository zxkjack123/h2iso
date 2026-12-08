"""Test parity case loading."""

import pytest

from h2iso.parity.cases import (
    atom_to_species,
    get_feed_conditions,
    get_products,
    load_test_cases,
)
from h2iso.species import SPECIES_ORDER


class TestLoadCases:
    def test_loads_five_cases(self):
        cases = load_test_cases()
        assert len(cases) == 5
        ids = [c["case_id"] for c in cases]
        assert ids == ["TC1", "TC2", "TC3", "TC4", "TC5"]

    def test_tc1_feed(self):
        cases = load_test_cases()
        feed = get_feed_conditions(cases[0])
        assert feed["H_g_h"] == 10.0
        assert feed["D_g_h"] == 50.0
        assert feed["T_g_h"] == 100.0
        assert abs(feed["total_mol_h"] - 33.95) < 0.1

    def test_tc1_products(self):
        cases = load_test_cases()
        prods = get_products(cases[0])
        assert "WDS" in prods
        assert "SDST2" in prods
        assert "SDSD2" in prods


class TestAtomToSpecies:
    def test_output_sums_to_one(self):
        z = atom_to_species(10.0, 50.0, 100.0)
        assert abs(z.sum() - 1.0) < 1e-10

    def test_matches_tc1(self):
        z = atom_to_species(10.0, 50.0, 100.0)
        assert abs(z[0] - 0.02135) < 0.001
        assert abs(z[4] - 0.357) < 0.01
        assert abs(z[5] - 0.2384) < 0.01

    # ------------------------------------------------------------------
    # Layout guards.
    #
    # The three assertions above probe indices 0 / 4 / 5 — precisely the
    # three channels that are identical under BOTH orderings of interest
    # (H2 first, T2 last, DT second-to-last).  A D2<->HT swap therefore
    # survived a fully green suite.  The two tests below pin every index
    # and pin index 2 / index 3 against each other, so the swap fails loudly.
    # ------------------------------------------------------------------

    @pytest.mark.parametrize("case_index", range(5))
    def test_all_six_channels_match_fixture(self, case_index):
        """Every species channel must match the Aspen fixture, entry by entry.

        Oracle: ``tests/fixtures/wang2022/iss_i_aspen_baseline.json``
        (``feed_composition``, transcribed from the Aspen task spec) — not
        recomputed from the implementation under test.
        """
        cases = load_test_cases()
        case = cases[case_index]
        atoms = case["feed_atom_flow_g_h"]
        expected = case["feed_composition"]

        z = atom_to_species(atoms["H"], atoms["D"], atoms["T"])

        for i, name in enumerate(SPECIES_ORDER):
            assert z[i] == pytest.approx(expected[name], abs=2e-4), (
                f"{case['case_id']}: index {i} ({name}) = {z[i]:.6f}, "
                f"fixture says {expected[name]:.4f}"
            )

    def test_d2_and_ht_channels_are_not_swapped(self):
        """Discriminating guard: z[2] is HT, z[3] is D2.

        Under the historical bug these two values were exchanged.  A
        five-channel check that skips either index would pass; this one
        selects a feed where the two differ by a wide margin and asserts
        the ordering explicitly.
        """
        z = atom_to_species(10.0, 50.0, 100.0)
        ht, d2 = z[2], z[3]

        assert abs(ht - d2) > 1e-3, (
            "TC1 was chosen as the guard case because HT and D2 differ; "
            f"got HT={ht:.6f}, D2={d2:.6f}"
        )
        assert SPECIES_ORDER[2] == "HT" and SPECIES_ORDER[3] == "D2", (
            f"canonical order changed: {SPECIES_ORDER}"
        )
        assert ht == pytest.approx(0.1427, abs=5e-4), (
            f"index 2 must be HT, got {ht:.6f}"
        )
        assert d2 == pytest.approx(0.1337, abs=5e-4), (
            f"index 3 must be D2, got {d2:.6f}"
        )
