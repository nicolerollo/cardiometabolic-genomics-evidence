#!/usr/bin/env python3
"""Tests for the Case C demonstration. Run: python3 -m unittest -v"""
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import case_c_demo as d

HERE = Path(__file__).resolve().parent


class StructuralBoundary(unittest.TestCase):
    def setUp(self):
        self.r = d.run()
        self.rec = dict(self.r["record"])

    def test_completed_run_is_not_admitted(self):
        findings = dict(self.r["findings"])
        self.assertTrue(findings["run completed"])
        self.assertEqual(self.r["struct_state"], d.STRUCTURAL_NO_CALL)

    def test_genotype_from_a_violated_model_is_not_admitted(self):
        rec = dict(self.rec, genotype="SYN-X / SYN-Y", total_copy_number="2")
        state, _ = d.structural_boundary(rec, self.r["modality"])
        self.assertEqual(state, d.STRUCTURAL_NO_CALL)

    def test_high_locus_depth_does_not_rescue(self):
        rec = dict(self.rec, locus_mean_depth="999")
        state, _ = d.structural_boundary(rec, self.r["modality"])
        self.assertEqual(state, d.STRUCTURAL_NO_CALL)

    def test_completed_run_with_matching_modality_and_genotype_is_admitted(self):
        rec = dict(self.rec, genotype="SYN-X / SYN-Y", total_copy_number="2", warning="none")
        state, _ = d.structural_boundary(rec, rec["model_assumes"])
        self.assertIsNone(state)

    def test_failed_run_is_not_admitted(self):
        base = dict(self.rec, genotype="SYN-X / SYN-Y", total_copy_number="2", warning="none")
        for status, code in (("failed", "7"), ("completed", "7"), ("failed", "0")):
            rec = dict(base, run_status=status, exit_code=code)
            state, findings = d.structural_boundary(rec, rec["model_assumes"])
            self.assertEqual(state, d.STRUCTURAL_NO_CALL, (status, code))
            self.assertFalse(dict(findings)["run completed"])


class MappingAmbiguity(unittest.TestCase):
    def setUp(self):
        self.r = d.run()
        self.para = self.r["evid"]["PARALOG_SITE"]
        self.uniq = self.r["evid"]["UNIQUE_SITE"]

    def test_quality_filter_keeps_the_alt_signal(self):
        self.assertGreater(self.para["alt_any_mapq"], self.para["alt_n"])
        self.assertGreater(self.para["alt_n"], 0)
        self.assertLess(self.para["fraction"], d.HET_BAND[0])

    def test_alternate_hits_alone_are_not_decisive(self):
        self.assertGreater(self.para["xa_ref"] / self.para["ref_n"], 0.5)

    def test_linked_mismatches_are_absent_from_ref_reads(self):
        self.assertTrue(self.para["linked"])
        self.assertEqual(self.para["linked_in_ref"], 0)
        self.assertEqual(self.r["para"]["PARALOG_SITE"][0], self.para["alt_n"])

    def test_states(self):
        self.assertEqual(self.r["states"]["PARALOG_SITE"], d.REJECTED)
        self.assertEqual(self.r["states"]["UNIQUE_SITE"], d.VALIDATED)

    def test_sub_heterozygous_without_a_paralog_signature_goes_to_review(self):
        ev = dict(self.uniq, fraction=0.12)
        self.assertEqual(d.adjudicate_call(ev, (0, 0)), d.REVIEW)


class SynthesisAndChecks(unittest.TestCase):
    def setUp(self):
        self.r = d.run()
        self.eps, self.ti = self.r["rules"]["boundary"]

    def test_face_value_fails_every_check(self):
        self.assertTrue(all(self.r["checks"]["face_value"].values()))

    def test_boundary_passes_every_check(self):
        self.assertFalse(any(self.r["checks"]["boundary"].values()))

    def test_rejected_observation_is_neither_input_nor_reference(self):
        self.assertNotIn("PARALOG_SITE", self.ti)
        self.assertEqual(self.eps["PARALOG_SITE"]["kind"], "REJECTED")
        self.assertIn("UNIQUE_SITE", self.ti)

    def test_specialized_source_supersedes_only_its_own_locus(self):
        self.assertEqual(self.eps["TYPED_LOCUS"]["kind"], "SPECIALIZED")
        self.assertEqual(self.eps["STRUCT_LOCUS"]["kind"], "UNRESOLVED")

    def test_generic_unknown_is_retained(self):
        self.assertIn("'unknown' retained", self.eps["TYPED_LOCUS"]["text"])

    def test_specialized_source_applied_elsewhere_fails(self):
        eps = dict(self.eps)
        eps["STRUCT_LOCUS"] = d.endpoint("SPECIALIZED", "SYN-A / SYN-B", "EXT-TYPING-01")
        self.assertTrue(d.check_specialized_precedence(eps, self.r["specialized"]))

    def test_untyped_specialized_record_is_not_used(self):
        spec = [dict(s, status="no-call") for s in self.r["specialized"]]
        eps, _ = d.boundary(self.r["record"], self.r["struct_state"], self.r["calls"], self.r["states"],
                            self.r["generic"], spec)
        self.assertEqual(eps["TYPED_LOCUS"]["kind"], "UNRESOLVED")


class Reproducibility(unittest.TestCase):
    def test_output_matches_snapshot(self):
        self.assertEqual(d.report(d.run()), (HERE / "expected_output.txt").read_text())

    def test_regenerate_fixtures(self):
        names = ["syn_ref.fa", "reads.sam", "observed_calls.vcf", "structural_caller_record.tsv",
                 "generic_tool_results.tsv", "specialized_sources.tsv"]
        with tempfile.TemporaryDirectory() as td:
            shutil.copy(HERE / "make_fixtures.py", td)
            subprocess.run([sys.executable, "-B", "make_fixtures.py"], cwd=td, check=True)
            for n in names:
                self.assertEqual((Path(td) / "fixtures" / n).read_bytes(), (HERE / "fixtures" / n).read_bytes(), n)

    @unittest.skipUnless(shutil.which("samtools"), "samtools not on PATH")
    def test_regenerate_read_evidence_with_samtools(self):
        with tempfile.TemporaryDirectory() as td:
            shutil.copytree(HERE / "fixtures", Path(td) / "fixtures")
            shutil.copy(HERE / "make_read_evidence.sh", td)
            (Path(td) / "fixtures" / "read_evidence.pileup").unlink()
            subprocess.run(["bash", "make_read_evidence.sh"], cwd=td, check=True, capture_output=True)
            self.assertEqual((Path(td) / "fixtures" / "read_evidence.pileup").read_bytes(),
                             (HERE / "fixtures" / "read_evidence.pileup").read_bytes())


if __name__ == "__main__":
    unittest.main()
