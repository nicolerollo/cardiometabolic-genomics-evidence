"""Tests for the Case B synthetic demonstration. Run: python3 -m unittest -v"""
import dataclasses
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import case_b_demo as d

HERE = Path(__file__).resolve().parent


class CaseB(unittest.TestCase):
    def setUp(self):
        self.defs = d.load_definitions()
        self.by_site = d.by_site(self.defs)
        self.vcf = d.load_vcf_positions()
        self.piles = d.load_pileup()
        self.sites = d.absent_sites(self.defs, self.vcf)

    def pile(self, site):
        first = self.by_site[site][0]
        return self.piles[(first.contig, first.pos)]

    def run_rule(self, fn):
        return d.run_rule(fn, self.by_site, self.piles, self.sites)

    def unsupported(self, decisions):
        return {s for s in self.sites
                if not d.check_reference_write(self.by_site[s], self.pile(s), decisions[s])}

    # The setup.
    def test_most_required_sites_are_absent_from_the_vcf(self):
        self.assertEqual(self.sites, ["SITE_REF", "SITE_LOWFRAC", "SITE_MULTI", "SITE_REPEAT",
                                      "SITE_LOWDP", "SITE_NOCOV"])
        self.assertNotIn("SITE_PRESENT", self.sites)

    def test_pileup_parser(self):
        depth, bases, indels = d.parse_pileup_bases("A", "^I.,-1T$C*+2ag#,")
        self.assertEqual(depth, 6)
        self.assertEqual(bases, {"A": 3, "C": 1, "*": 2})
        self.assertEqual(indels, {("-", "T"): 1, ("+", "AG"): 1})

    # The failures.
    def test_absent_as_reference_writes_every_absent_site(self):
        dec = self.run_rule(d.absent_as_reference)
        self.assertTrue(all(dec[s].gt == d.REFERENCE_GT for s in self.sites))
        self.assertEqual(self.unsupported(dec), set(self.sites) - {"SITE_REF"})

    def test_depth_alone_is_not_sufficient(self):
        dec = self.run_rule(d.depth_only)
        self.assertEqual(self.unsupported(dec), {"SITE_LOWFRAC", "SITE_MULTI", "SITE_REPEAT"})
        self.assertEqual(dec["SITE_LOWDP"].gt, d.MISSING_GT)

    def test_repeat_site_looks_reference_at_base_level(self):
        p = self.pile("SITE_REPEAT")
        self.assertEqual(set(p.bases), {"A"})  # every read shows the anchor base
        self.assertEqual(p.indels[("-", "T")], 7)

    def test_first_alt_only_misses_the_second_alt(self):
        dec = self.run_rule(d.first_alt_only)
        self.assertEqual(dec["SITE_MULTI"].gt, d.REFERENCE_GT)
        self.assertEqual(self.unsupported(dec), {"SITE_MULTI"})
        self.assertEqual(d.check_allele_conservation(self.by_site, dec), (6, 7, 0))

    # The correction.
    def test_allele_specific_tests_every_defined_alt(self):
        dec = self.run_rule(d.allele_specific)
        self.assertEqual(d.check_allele_conservation(self.by_site, dec), (7, 7, 0))

    def test_allele_conservation_catches_a_duplicated_test(self):
        dec = self.run_rule(d.allele_specific)
        dec["SITE_MULTI"] = dataclasses.replace(dec["SITE_MULTI"], tested=("DEF04", "DEF04"))
        self.assertEqual(d.check_allele_conservation(self.by_site, dec), (6, 7, 1))

    def test_allele_specific_states(self):
        dec = self.run_rule(d.allele_specific)
        self.assertEqual({s: dict(dec[s].states) for s in self.sites}, {
            "SITE_REF": {"DEF02": d.READ_SUPPORTED_REFERENCE},
            "SITE_LOWFRAC": {"DEF03": d.ALT_SIGNAL_REVIEW},
            "SITE_MULTI": {"DEF04": d.READ_SUPPORTED_REFERENCE, "DEF05": d.ALT_SIGNAL_REVIEW},
            "SITE_REPEAT": {"DEF06": d.COMPLEX_ALLELE_REVIEW},
            "SITE_LOWDP": {"DEF07": d.LOW_DEPTH_NO_CALL},
            "SITE_NOCOV": {"DEF08": d.LOW_DEPTH_NO_CALL},
        })

    def test_site_gate_needs_every_definition(self):
        dec = self.run_rule(d.allele_specific)
        self.assertEqual(dec["SITE_MULTI"].gt, d.MISSING_GT)
        defs = self.by_site["SITE_MULTI"]
        self.assertEqual(d.site_gate(defs, [("DEF04", d.READ_SUPPORTED_REFERENCE), ("DEF05", d.ALT_SIGNAL_REVIEW)]),
                         d.MISSING_GT)

    def test_site_gate_refuses_incomplete_or_duplicated_states(self):
        defs = self.by_site["SITE_MULTI"]
        ref = d.READ_SUPPORTED_REFERENCE
        for states in ([("DEF04", ref)], [("DEF04", ref), ("DEF04", ref)], [],
                       [("DEF04", ref), ("DEF05", ref), ("DEF99", ref)]):
            with self.assertRaises(d.IncompleteAdjudication):
                d.site_gate(defs, states)
        # The shortcut gate accepts the same incomplete input, which is how first_alt_only fails.
        self.assertEqual(d.gate_examined_states([ref]), d.REFERENCE_GT)

    def test_low_depth_stays_no_call_even_when_reads_agree(self):
        p = self.pile("SITE_LOWDP")
        self.assertEqual(set(p.bases), {"G"})
        ev = d.allele_evidence(self.by_site["SITE_LOWDP"][0], p)
        self.assertEqual(d.adjudicate_definition(ev), d.LOW_DEPTH_NO_CALL)

    def test_favors_reference_is_not_zero_alt_reads(self):
        ev = d.allele_evidence(self.by_site["SITE_REF"][0], self.pile("SITE_REF"))
        self.assertEqual(ev.alt_reads, 1)
        self.assertEqual(d.adjudicate_definition(ev), d.READ_SUPPORTED_REFERENCE)

    def test_every_allele_specific_write_is_supported(self):
        dec = self.run_rule(d.allele_specific)
        self.assertEqual(self.unsupported(dec), set())
        self.assertEqual([s for s in self.sites if dec[s].gt == d.REFERENCE_GT], ["SITE_REF"])

    def test_tool_input_keeps_unresolved_sites_missing(self):
        rows = d.tool_input(self.by_site, self.vcf, self.run_rule(d.allele_specific))
        gts = {s: gt for s, _k, gt, _src in rows}
        self.assertEqual(gts["SITE_PRESENT"], "observed call")
        self.assertEqual(gts["SITE_REF"], "0/0")
        self.assertEqual(sorted(s for s, gt in gts.items() if gt == "missing"),
                         ["SITE_LOWDP", "SITE_LOWFRAC", "SITE_MULTI", "SITE_NOCOV", "SITE_REPEAT"])

    def test_out_of_scope_definitions_are_refused(self):
        p = self.pile("SITE_REF")
        for change in ({"ref": "G"}, {"kind": "MNV"}, {"kind": "deletion"}):
            with self.assertRaises(d.OutOfScope):
                d.allele_evidence(dataclasses.replace(self.by_site["SITE_REF"][0], **change), p)

    # Snapshot and tool output.
    def test_output_matches_snapshot(self):
        self.assertEqual(d.render(), (HERE / "expected_output.txt").read_text())

    def test_fixtures_regenerate(self):
        names = ["syn_ref.fa", "reads.sam", "required_alleles.tsv", "variants_only.vcf"]
        with tempfile.TemporaryDirectory() as td:
            copy = Path(td) / "case_b"
            shutil.copytree(HERE, copy, ignore=shutil.ignore_patterns("__pycache__"))
            for n in names:
                (copy / "fixtures" / n).unlink()
            subprocess.run([sys.executable, "-B", "make_fixtures.py"], cwd=copy, check=True, capture_output=True)
            for n in names:
                self.assertEqual((copy / "fixtures" / n).read_bytes(), (HERE / "fixtures" / n).read_bytes(), n)

    @unittest.skipUnless(shutil.which("samtools") and shutil.which("bash"), "samtools not on PATH")
    def test_read_evidence_regenerates_with_samtools(self):
        with tempfile.TemporaryDirectory() as td:
            copy = Path(td) / "case_b"
            shutil.copytree(HERE, copy, ignore=shutil.ignore_patterns("__pycache__"))
            subprocess.run(["bash", "make_read_evidence.sh"], cwd=copy, check=True, capture_output=True)
            self.assertEqual((copy / "fixtures" / "read_evidence.pileup").read_bytes(),
                             (HERE / "fixtures" / "read_evidence.pileup").read_bytes())


if __name__ == "__main__":
    unittest.main()
