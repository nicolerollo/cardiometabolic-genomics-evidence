"""Tests for the Case A synthetic demonstration. Run: python3 -m unittest -v"""
import dataclasses
import unittest
from pathlib import Path

import case_a_demo as d

HERE = Path(__file__).resolve().parent


class CaseA(unittest.TestCase):
    def setUp(self):
        self.obs = d.load_observations()
        self.conv = d.load_conversion()
        self.sites = sorted(self.obs)

    # The conversion itself succeeded.
    def test_coordinates_identical_under_both_logics(self):
        for s in self.sites:
            naive = d.adjudicate_naive(self.obs[s], self.conv[s])
            aware = d.adjudicate_swap_aware(self.obs[s], self.conv[s])
            self.assertTrue(d.check_coordinate(self.conv[s], naive))
            self.assertEqual((naive.contig, naive.pos), (aware.contig, aware.pos))

    def test_fixture_reports_exactly_one_swap(self):
        self.assertFalse(self.conv["SITE_CTRL"].swapped)
        self.assertTrue(self.conv["SITE_SWAP"].swapped)

    # The failure.
    def test_naive_writes_homozygous_reference_over_carried_allele(self):
        call = d.adjudicate_naive(self.obs["SITE_SWAP"], self.conv["SITE_SWAP"])
        self.assertEqual(call.gt, "0/0")
        self.assertEqual(call.state, d.READ_SUPPORTED_REFERENCE)
        self.assertFalse(d.check_allele_identity(self.obs["SITE_SWAP"], call))

    def test_naive_defect_is_latent_without_a_swap(self):
        call = d.adjudicate_naive(self.obs["SITE_CTRL"], self.conv["SITE_CTRL"])
        self.assertTrue(d.check_allele_identity(self.obs["SITE_CTRL"], call))

    # The correction.
    def test_swap_aware_preserves_carried_allele(self):
        call = d.adjudicate_swap_aware(self.obs["SITE_SWAP"], self.conv["SITE_SWAP"])
        self.assertEqual(call.gt, "1/1")
        self.assertEqual(call.state, d.SWAP_RECONSTRUCTED_NON_REFERENCE)
        self.assertEqual(call.carried_allele_target_role, "ALT")
        self.assertEqual(d.encoded_bases(call), (self.obs["SITE_SWAP"].ref,) * 2)

    def test_swap_aware_control_unchanged(self):
        call = d.adjudicate_swap_aware(self.obs["SITE_CTRL"], self.conv["SITE_CTRL"])
        self.assertEqual((call.gt, call.state, call.carried_allele_target_role),
                         ("0/0", d.READ_SUPPORTED_REFERENCE, "REF"))

    def test_invariant_holds_for_every_swap_aware_call(self):
        for s in self.sites:
            call = d.adjudicate_swap_aware(self.obs[s], self.conv[s])
            self.assertTrue(d.check_allele_identity(self.obs[s], call), s)

    # Swap semantics are never discarded or guessed.
    def test_reversed_alleles_without_swap_flag_are_refused(self):
        conv = dataclasses.replace(self.conv["SITE_SWAP"], swapped=False)
        with self.assertRaises(d.OutOfScope):
            d.adjudicate_swap_aware(self.obs["SITE_SWAP"], conv)

    def test_swap_flag_without_reversed_alleles_is_refused(self):
        conv = dataclasses.replace(self.conv["SITE_CTRL"], swapped=True)
        with self.assertRaises(d.OutOfScope):
            d.adjudicate_swap_aware(self.obs["SITE_CTRL"], conv)

    def test_original_alleles_must_match_source(self):
        conv = dataclasses.replace(self.conv["SITE_SWAP"], original_alleles=("G", "C"))
        with self.assertRaises(d.OutOfScope):
            d.adjudicate_swap_aware(self.obs["SITE_SWAP"], conv)

    def test_evidence_outside_scope_is_refused(self):
        for change in ({"alt_reads": 3}, {"ref_reads": 4}):
            obs = dataclasses.replace(self.obs["SITE_SWAP"], **change)
            with self.assertRaises(d.OutOfScope):
                d.adjudicate_swap_aware(obs, self.conv["SITE_SWAP"])

    # Snapshot.
    def test_output_matches_snapshot(self):
        self.assertEqual(d.render(), (HERE / "expected_output.txt").read_text())


if __name__ == "__main__":
    unittest.main()
