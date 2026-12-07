"""Behavioral tests for Case D. Most tests change one input and check that a state moves only
when the evidence that governs it changes, and does not move when evidence from another class changes.
Standard library only; no network."""
import copy
import os
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import case_d_demo as demo  # noqa: E402

EV0, RD0 = demo.load()


def rows():
    return copy.deepcopy(EV0), copy.deepcopy(RD0)


def run(ev, rd):
    return demo.evaluate(ev, rd)


def state(report, obs, layer="rare_variant"):
    return report["observations"][obs]["interpretations"][layer][0]


def validity(report, obs):
    return report["observations"][obs]["validity"]["state"]


def set_value(ev, obs, cls, field, value):
    hits = [r for r in ev if r["observation_id"] == obs and r["evidence_class"] == cls and r["field"] == field]
    assert hits, (obs, cls, field)
    for r in hits:
        r["value"] = value


def add(ev, obs, rid, cls, fields):
    src = demo.SCHEMA[cls][0]
    for f, v in fields.items():
        ev.append(dict(observation_id=obs, record_id=rid, evidence_class=cls, source=src, field=f, value=v))


def drop(ev, obs, cls, rid=None):
    return [r for r in ev if not (r["observation_id"] == obs and r["evidence_class"] == cls
                                  and (rid is None or r["record_id"] == rid))]


# Synthetic QC values used only by the tests, kept in one place so they can be reviewed like fixture values.
TEST_QC = {
    "mapq_max": "60",           # conventional maximum MAPQ reported by common short-read aligners
    "mapq_zero": "0",
    "mapq_mid": "30",
    "good_base_quality": "39",  # matches the high base qualities in the fixtures (38/40)
    "low_base_quality": "24",   # far enough below 39 to break the toy base-quality limit on its own
    "clean_mismatches": "0",
    "dirty_mismatches": "5",    # same per-read value as the fixture's failing ALT reads
}
TEST_READ_COUNTS = {"added_alt": 5, "balanced_each": 12, "removed_alt": 7, "balanced_total": 20}
Q = TEST_QC


def read(obs, rid, supports, mapq=None, bq=None, mm=None):
    return dict(observation_id=obs, read_id=rid, supports=supports, mapping_quality=mapq or Q["mapq_max"],
                base_quality=bq or Q["good_base_quality"], mismatches_elsewhere=mm or Q["clean_mismatches"])


BASE = run(*rows())
NUMBER = re.compile(r"[-+]?\d+\.\d+")


class ValidityIsDerived(unittest.TestCase):
    def test_validity_derived(self):
        v1, v2 = BASE["observations"]["D1"]["validity"], BASE["observations"]["D2"]["validity"]
        self.assertEqual(v1["state"], demo.READ_QC_FAILED)
        self.assertEqual(v1["criteria"], {"alt_fraction": False, "base_quality": False, "mismatch_burden": False})
        self.assertEqual(len(v1["reasons"]), 3)
        self.assertEqual(v2["state"], demo.READ_QC_ADMISSIBLE)
        self.assertEqual(v2["reasons"], [])

    def test_read_evidence_controls_outcome(self):
        ev, rd = rows()
        for r in rd:
            if r["observation_id"] == "D1" and r["supports"] == "ALT":
                r["base_quality"], r["mismatches_elsewhere"] = Q["good_base_quality"], Q["clean_mismatches"]
        for i in range(TEST_READ_COUNTS["added_alt"]):
            rd.append(read("D1", f"D1_x{i}", "ALT"))
        rep = run(ev, rd)
        self.assertEqual(validity(rep, "D1"), demo.READ_QC_ADMISSIBLE)
        self.assertNotEqual(state(rep, "D1"), demo.NOT_INTERPRETED)

    def test_each_criterion_fails_on_its_own(self):
        def admissible_d1():
            ev, rd = rows()
            rd = [r for r in rd if r["observation_id"] != "D1"]
            for i in range(TEST_READ_COUNTS["balanced_each"]):
                rd.append(read("D1", f"a{i}", "ALT"))
                rd.append(read("D1", f"r{i}", "REF"))
            return ev, rd
        ev, rd = admissible_d1()
        self.assertEqual(validity(run(ev, rd), "D1"), demo.READ_QC_ADMISSIBLE)
        breaks = {
            "alt_fraction": lambda rd: [r for r in rd if not (r["observation_id"] == "D1" and r["read_id"] in
                                                             {f"a{i}" for i in range(TEST_READ_COUNTS["removed_alt"])})],
            "base_quality": lambda rd: [dict(r, base_quality=Q["low_base_quality"]) if r["read_id"].startswith("a") else r for r in rd],
            "mismatch_burden": lambda rd: [dict(r, mismatches_elsewhere=Q["dirty_mismatches"]) if r["read_id"].startswith("a") else r
                                           for r in rd],
        }
        for name, brk in breaks.items():
            ev, rd = admissible_d1()
            v = run(ev, brk(rd))["observations"]["D1"]["validity"]
            self.assertEqual(v["state"], demo.READ_QC_FAILED, name)
            self.assertEqual([k for k, ok in v["criteria"].items() if not ok], [name])

    def test_mapq_does_not_rescue(self):
        for q in (Q["mapq_max"], Q["mapq_zero"], Q["mapq_mid"]):
            ev, rd = rows()
            for r in rd:
                if r["observation_id"] == "D1":
                    r["mapping_quality"] = q
            self.assertEqual(validity(run(ev, rd), "D1"), demo.READ_QC_FAILED, q)

    def test_mapq_is_not_a_criterion_for_d2(self):
        ev, rd = rows()
        for r in rd:
            if r["observation_id"] == "D2":
                r["mapping_quality"] = Q["mapq_zero"]
        self.assertEqual(validity(run(ev, rd), "D2"), demo.READ_QC_ADMISSIBLE)

    def test_only_d1_d2_are_read_reviewed(self):
        for k, v in BASE["observations"].items():
            want = {"D1": demo.READ_QC_FAILED, "D2": demo.READ_QC_ADMISSIBLE}.get(k, demo.CALL_RECORD_ONLY)
            self.assertEqual(v["validity"]["state"], want, k)
        self.assertEqual(BASE["rare_variant_summary"]["read_reviewed"], ["D1", "D2"])

    def test_call_record_state_is_not_admissible(self):
        self.assertNotEqual(demo.CALL_RECORD_ONLY, demo.READ_QC_ADMISSIBLE)
        self.assertFalse(demo.CALL_RECORD_ONLY.startswith("READ_QC"))
        text = demo.render(BASE)
        self.assertIn("not equivalent to READ_QC_ADMISSIBLE", text)


class NothingRescuesAFailedGenotype(unittest.TestCase):
    def test_score_does_not_rescue(self):
        ev, rd = rows()
        set_value(ev, "D1", "prediction", "score", "1.0")
        rep = run(ev, rd)
        self.assertEqual(state(rep, "D1"), demo.NOT_INTERPRETED)
        self.assertEqual(rep["observations"]["D1"]["validity"], BASE["observations"]["D1"]["validity"])

    def test_assertion_does_not_rescue(self):
        ev, rd = rows()
        set_value(ev, "D1", "assertion_join", "status", "MATCHED")
        add(ev, "D1", "join", "assertion_join", {"classification": "pathogenic"})
        add(ev, "D1", "lk", "assertion_lookup", {"allele_key": "synD:1040:G>A", "classification": "pathogenic"})
        rep = run(ev, rd)
        self.assertEqual(state(rep, "D1"), demo.NOT_INTERPRETED)
        self.assertEqual(validity(rep, "D1"), demo.READ_QC_FAILED)

    def test_rare_frequency_does_not_rescue(self):
        ev, rd = rows()
        set_value(ev, "D1", "frequency", "value", "0")
        self.assertEqual(state(run(ev, rd), "D1"), demo.NOT_INTERPRETED)

    def test_no_reference_claim(self):
        reasons = " ".join(BASE["observations"]["D1"]["interpretations"]["rare_variant"][1])
        self.assertIn("not a reference call", reasons)
        self.assertNotIn("0/0", demo.render(BASE))

    def test_admissible_reads_do_not_make_it_pathogenic(self):
        """Good reads let D1 proceed, but the strong score still sets nothing."""
        ev, rd = rows()
        rd = [r for r in rd if r["observation_id"] != "D1"] + [
            read("D1", f"q{i}", "ALT" if i % 2 else "REF") for i in range(TEST_READ_COUNTS["balanced_total"])]
        hi, lo = copy.deepcopy(ev), copy.deepcopy(ev)
        set_value(hi, "D1", "prediction", "score", "1.0")
        set_value(lo, "D1", "prediction", "score", "0.0")
        a, b = run(hi, rd), run(lo, rd)
        self.assertEqual(state(a, "D1"), state(b, "D1"))
        self.assertEqual(state(a, "D1"), demo.REVIEW_REQUIRED)


class PredictionIsSupportingOnly(unittest.TestCase):
    def test_score_does_not_promote_vus(self):
        for s in ("1.0", "0.0"):
            ev, rd = rows()
            set_value(ev, "D2", "prediction", "score", s)
            self.assertEqual(state(run(ev, rd), "D2"), demo.VUS_RETAINED, s)

    def test_score_never_changes_any_state(self):
        ev, rd = rows()
        for obs in ("D1", "D2"):
            set_value(ev, obs, "prediction", "score", "0.0")
        for o in ("D4", "D5"):
            add(ev, o, "pred", "prediction", {"score": "1.0"})
        rep = run(ev, rd)
        for k in BASE["observations"]:
            self.assertEqual(rep["observations"][k]["interpretations"], BASE["observations"][k]["interpretations"], k)

    def test_score_out_of_range_is_an_input_error(self):
        ev, rd = rows()
        set_value(ev, "D2", "prediction", "score", "1.5")
        with self.assertRaises(demo.InputError):
            run(ev, rd)


class ConsequenceIsAScreen(unittest.TestCase):
    def test_consequence_screen(self):
        d3 = BASE["observations"]["D3"]
        self.assertTrue(d3["queued"])
        self.assertEqual(state(BASE, "D3"), demo.NOT_ESTABLISHED)
        self.assertIn("non-principal transcript only", d3["interpretations"]["rare_variant"][1][0])

    def test_principal_high_is_not_dismissed(self):
        ev, rd = rows()
        set_value(ev, "D3", "consequence", "transcript_role", "principal")
        self.assertNotIn("non-principal", " ".join(run(ev, rd)["observations"]["D3"]["interpretations"]["rare_variant"][1]))

    def test_transcript_rows_do_not_multiply(self):
        ev, rd = rows()
        for i in range(3):
            add(ev, "D3", f"csq_extra{i}", "consequence", {"type": "truncating", "severity": "HIGH",
                                                          "transcript_role": "non_principal"})
        rep = run(ev, rd)
        self.assertEqual(rep["observation_count"], BASE["observation_count"])
        self.assertEqual(rep["rare_variant_summary"]["observations"], BASE["rare_variant_summary"]["observations"])
        self.assertEqual(state(rep, "D3"), state(BASE, "D3"))


class FrequencyStates(unittest.TestCase):
    def test_unavailable_not_rare(self):
        for missing in ("", "NA"):
            ev, rd = rows()
            set_value(ev, "D2", "frequency", "value", missing)
            rep = run(ev, rd)
            self.assertEqual(rep["observations"]["D2"]["dimensions"]["frequency"]["state"], "UNAVAILABLE", missing)
        self.assertEqual(BASE["observations"]["D4"]["dimensions"]["frequency"]["state"], "UNAVAILABLE")
        self.assertIn("frequency unavailable: not evidence of rarity",
                      BASE["observations"]["D4"]["interpretations"]["rare_variant"][1])

    def test_three_states_distinct(self):
        seen = {BASE["observations"][k]["dimensions"]["frequency"]["state"] for k in ("D2", "D3", "D4")}
        self.assertEqual(seen, {"OBSERVED_RARE", "OBSERVED_COMMON", "UNAVAILABLE"})

    def test_truncated_row_is_an_input_error(self):
        ev, rd = rows()
        for r in ev:
            if r["observation_id"] == "D4" and r["evidence_class"] == "frequency":
                r["value"] = None                                 # what csv yields for a missing last column
        with self.assertRaises(demo.InputError):
            run(ev, rd)

    def test_malformed_frequency_is_an_input_error(self):
        for bad in ("abc", "-0.1", "1.5", "0,01"):
            ev, rd = rows()
            set_value(ev, "D2", "frequency", "value", bad)
            with self.assertRaises(demo.InputError, msg=bad):
                run(ev, rd)


class AssertionLookups(unittest.TestCase):
    def test_blank_join_not_absence(self):
        a = BASE["observations"]["D5"]["dimensions"]["assertion"]
        self.assertEqual(a["join"], "BLANK")
        self.assertEqual(a["exact_classes"], ["conflicting_pathogenicity_classifications"])
        text = demo.render(BASE).lower()
        for phrase in ("no assertion exists", "no record exists", "not in the database", "absent from the database"):
            self.assertNotIn(phrase, text)

    def test_join_states_distinct(self):
        seen = {}
        for status in ("BLANK", "NOT_QUERIED", "LOOKUP_ERROR"):
            ev, rd = rows()
            set_value(ev, "D4", "assertion_join", "status", status)
            rep = run(ev, rd)
            seen[status] = rep["observations"]["D4"]["dimensions"]["assertion"]["join"]
            self.assertEqual(state(rep, "D4"), demo.REVIEW_REQUIRED)
            self.assertTrue(any(status in r for r in rep["observations"]["D4"]["interpretations"]["rare_variant"][1]))
        self.assertEqual(len(set(seen.values())), 3)

    def test_exact_class_tokens(self):
        self.assertIn("pathogenic", "conflicting_pathogenicity_classifications")   # the substring is present
        self.assertEqual(state(BASE, "D5"), demo.REVIEW_REQUIRED)
        self.assertIn("conflicting", BASE["observations"]["D5"]["interpretations"]["rare_variant"][1][0])
        self.assertNotIn("pathogenic assertion", " ".join(BASE["observations"]["D5"]["interpretations"]["rare_variant"][1]))
        for token in ("Pathogenic", "pathogenic_like", "conflicting"):
            ev, rd = rows()
            set_value(ev, "D2", "assertion_join", "classification", token)
            with self.assertRaises(demo.InputError, msg=token):
                run(ev, rd)

    def test_different_allele_not_match(self):
        lk = BASE["observations"]["D5"]["dimensions"]["assertion"]["lookups"]
        other = [x for x in lk if x["allele_key"] != "synD:5040:G>C"]
        self.assertEqual([(x["classification"], x["exact_allele"]) for x in other], [("pathogenic", False)])
        ev, rd = rows()
        ev = drop(ev, "D5", "assertion_lookup", "look1")          # only the different-allele record remains
        rep = run(ev, rd)
        self.assertEqual(rep["observations"]["D5"]["dimensions"]["assertion"]["exact_classes"], [])
        self.assertNotIn("pathogenic assertion", " ".join(rep["observations"]["D5"]["interpretations"]["rare_variant"][1]))

    def test_exact_pathogenic_on_valid_call_means_review_not_diagnosis(self):
        ev, rd = rows()
        set_value(ev, "D5", "assertion_lookup", "classification", "pathogenic")
        rep = run(ev, rd)
        self.assertEqual(state(rep, "D5"), demo.REVIEW_REQUIRED)
        self.assertIn("not a diagnosis", rep["observations"]["D5"]["interpretations"]["rare_variant"][1][0])

    def test_lookup_preserves_history(self):
        text = demo.render(BASE)
        block = text[text.index("  D5  "):text.index("  D6  ")]
        self.assertIn("automated join BLANK", block)
        self.assertIn("lookup synD:5040:G>C conflicting_pathogenicity_classifications (exact allele)", block)


class NoRareVariantClassSilencesAnother(unittest.TestCase):
    """An exact assertion on an admissible observation is never discarded because consequence or frequency
    points the other way. Pathogenic, likely pathogenic and conflicting assertions lead to review (not a
    diagnosis); an uncertain one stays uncertain. Contrary consequence and frequency facts stay in the reasons."""

    def with_join(self, obs, cls, ev=None):
        ev = ev if ev is not None else rows()[0]
        set_value(ev, obs, "assertion_join", "status", "MATCHED")
        if any(r["observation_id"] == obs and r["evidence_class"] == "assertion_join" and r["field"] == "classification"
               for r in ev):
            set_value(ev, obs, "assertion_join", "classification", cls)
        else:
            add(ev, obs, "join", "assertion_join", {"classification": cls})
        return ev

    def rare(self, rep, obs):
        return rep["observations"][obs]["interpretations"]["rare_variant"]

    def common_moderate_d4(self):
        ev, rd = rows()
        set_value(ev, "D4", "frequency", "value", "0.35")     # MODERATE missense, observed-common
        return ev, rd

    def test_d3_profile_with_exact_pathogenic_goes_to_review(self):
        for cls in ("pathogenic", "likely_pathogenic"):
            rep = run(self.with_join("D3", cls), RD0)
            state, reasons = self.rare(rep, "D3")
            self.assertEqual(state, demo.REVIEW_REQUIRED, cls)
            self.assertIn("not a diagnosis", reasons[0])
            self.assertIn("mechanism, inheritance and zygosity still require review", reasons[0])
            self.assertTrue(any("confined to a non-principal transcript" in r for r in reasons), cls)
            self.assertTrue(any("observed-common" in r for r in reasons), cls)

    def test_moderate_common_with_exact_pathogenic_goes_to_review(self):
        ev, rd = self.common_moderate_d4()
        self.assertEqual(self.rare(run(ev, rd), "D4")[0], demo.NOT_ESTABLISHED)   # no assertion: not queued
        for cls in ("pathogenic", "likely_pathogenic"):
            ev, rd = self.common_moderate_d4()
            rep = run(self.with_join("D4", cls, ev), rd)
            state, reasons = self.rare(rep, "D4")
            self.assertEqual(state, demo.REVIEW_REQUIRED, cls)
            self.assertIn("not a diagnosis", reasons[0])
            self.assertTrue(any("observed-common" in r for r in reasons))
            self.assertTrue(any("screen alone would not have queued it" in r for r in reasons))
            self.assertIn("D4", rep["rare_variant_summary"]["review_on_assertion_only"])
            self.assertEqual(rep["rare_variant_summary"]["status"], "SCOPED_NEGATIVE_PENDING_REVIEW")

    def test_pathogenic_and_likely_pathogenic_are_equivalent(self):
        for obs, ev0 in (("D3", rows()[0]), ("D4", self.common_moderate_d4()[0])):
            a = self.rare(run(self.with_join(obs, "pathogenic", copy.deepcopy(ev0)), RD0), obs)
            b = self.rare(run(self.with_join(obs, "likely_pathogenic", copy.deepcopy(ev0)), RD0), obs)
            self.assertEqual(a, b, obs)

    def test_non_principal_consequence_cannot_suppress_conflicting(self):
        state, reasons = self.rare(run(self.with_join("D3", "conflicting_pathogenicity_classifications"), RD0), "D3")
        self.assertEqual(state, demo.REVIEW_REQUIRED)
        self.assertIn("conflicting", reasons[0])
        self.assertTrue(any("non-principal transcript" in r for r in reasons))

    def test_non_principal_consequence_cannot_promote_or_erase_a_vus(self):
        state, reasons = self.rare(run(self.with_join("D3", "uncertain_significance"), RD0), "D3")
        self.assertEqual(state, demo.VUS_RETAINED)                   # not erased into a consequence-based negative
        self.assertTrue(any("non-principal transcript" in r for r in reasons))
        ev, rd = rows()                                              # D2 (VUS) gains a non-principal HIGH record
        add(ev, "D2", "csq_np", "consequence", {"type": "truncating", "severity": "HIGH",
                                                "transcript_role": "non_principal"})
        state2, _ = self.rare(run(ev, rd), "D2")
        self.assertEqual(state2, demo.VUS_RETAINED)                  # not promoted or erased

    def test_frequency_cannot_suppress_an_exact_pathogenic_assertion(self):
        for value in ("0.35", "0.02", "0.0001", "NA"):
            for cls in ("pathogenic", "likely_pathogenic"):
                ev, rd = rows()
                set_value(ev, "D5", "frequency", "value", value)
                ev = drop(ev, "D5", "assertion_lookup")             # only the pathogenic assertion remains
                rep = run(self.with_join("D5", cls, ev), rd)
                self.assertEqual(self.rare(rep, "D5")[0], demo.REVIEW_REQUIRED, (value, cls))

    def test_d3_without_an_assertion_is_unchanged(self):
        state, reasons = self.rare(BASE, "D3")
        self.assertEqual(state, demo.NOT_ESTABLISHED)
        self.assertEqual(reasons, ["HIGH consequence on a non-principal transcript only; principal transcript: "
                                   "intronic LOW"])

    def test_failed_validity_still_gates_everything(self):
        ev, rd = rows()
        set_value(ev, "D1", "frequency", "value", "0.35")
        add(ev, "D1", "csq_np", "consequence", {"type": "truncating", "severity": "HIGH",
                                                "transcript_role": "non_principal"})
        for cls in ("pathogenic", "likely_pathogenic", "conflicting_pathogenicity_classifications",
                    "uncertain_significance", "benign"):
            rep = run(self.with_join("D1", cls, copy.deepcopy(ev)), rd)
            self.assertEqual(self.rare(rep, "D1")[0], demo.NOT_INTERPRETED, cls)
            self.assertIn("D1", rep["rare_variant_summary"]["not_queue_evaluated"])

    def test_benign_assertion_does_not_hide_discordant_consequence(self):
        state, reasons = self.rare(BASE, "D6")
        self.assertEqual(state, demo.NOT_ESTABLISHED)
        self.assertIn("discordant context kept: HIGH consequence on the principal transcript", reasons)

    def test_facts_are_computed_before_synthesis(self):
        f = demo.rare_variant_facts(BASE["observations"]["D3"]["dimensions"]["consequence"],
                                    BASE["observations"]["D3"]["dimensions"]["frequency"],
                                    BASE["observations"]["D3"]["dimensions"]["assertion"])
        self.assertEqual((f["high_non_principal_only"], f["frequency"], f["pathogenic"]),
                         (True, "OBSERVED_COMMON", False))


class PgxIsNotDiseaseEvidence(unittest.TestCase):
    """PGx evidence must not set, raise or lower the rare-variant (disease-layer) state, and a disease-layer
    assertion must not change the PGx state."""

    def rare(self, rep, obs="D6"):
        o = rep["observations"][obs]
        return o["interpretations"]["rare_variant"], o["queued"]

    def test_pgx_not_disease(self):
        d6 = BASE["observations"]["D6"]["interpretations"]
        self.assertEqual(d6["pgx"][0], demo.PGX_UNRESOLVED)
        self.assertNotIn("PGx", " ".join(d6["rare_variant"][1]))
        text = demo.render(BASE).lower()
        for word in ("diplotype:", "metabolizer", "dose", "prescrib"):
            self.assertNotIn(word, text)

    def test_removing_the_pgx_record_leaves_the_rare_variant_interpretation_unchanged(self):
        ev, rd = rows()
        ev = drop(ev, "D6", "pgx")
        set_value(ev, "D6", "observation", "layers", "rare_variant")
        rep = run(ev, rd)
        self.assertEqual(self.rare(rep), self.rare(BASE))                     # state, every reason, queue entry
        self.assertEqual(rep["observations"]["D6"]["dimensions"]["assertion"],
                         BASE["observations"]["D6"]["dimensions"]["assertion"])
        self.assertNotIn("pgx", rep["observations"]["D6"]["interpretations"])
        self.assertEqual(rep["rare_variant_summary"], BASE["rare_variant_summary"])

    def test_changing_the_pgx_record_leaves_the_rare_variant_interpretation_unchanged(self):
        for func in ("normal_function", "decreased_function", "no_function"):
            ev, rd = rows()
            set_value(ev, "D6", "pgx", "allele_function", func)
            rep = run(ev, rd)
            self.assertEqual(self.rare(rep), self.rare(BASE), func)

    def test_adding_a_pgx_record_leaves_the_rare_variant_interpretation_unchanged(self):
        for obs in ("D2", "D3", "D4", "D5"):
            ev, rd = rows()
            add(ev, obs, "pgx", "pgx", {"allele_function": "no_function", "gene_endpoint": "UNRESOLVED"})
            set_value(ev, obs, "observation", "layers", "rare_variant,pgx")
            rep = run(ev, rd)
            self.assertEqual(self.rare(rep, obs), self.rare(BASE, obs), obs)
            self.assertEqual(rep["observations"][obs]["interpretations"]["pgx"][0], demo.PGX_UNRESOLVED)

    def test_exact_pathogenic_assertion_on_d6_goes_to_review_and_pgx_is_unchanged(self):
        self.assertEqual(BASE["observations"]["D6"]["validity"]["state"], demo.CALL_RECORD_ONLY)  # not failed
        ev, rd = rows()
        set_value(ev, "D6", "assertion_join", "classification", "pathogenic")
        rep = run(ev, rd)
        state, reasons = rep["observations"]["D6"]["interpretations"]["rare_variant"]
        self.assertEqual(state, demo.REVIEW_REQUIRED)
        self.assertIn("not a diagnosis", reasons[0])
        self.assertEqual(rep["observations"]["D6"]["interpretations"]["pgx"],
                         BASE["observations"]["D6"]["interpretations"]["pgx"])

    def test_no_pgx_state_suppresses_a_disease_layer_assertion(self):
        """With and without a functional PGx record, an exact pathogenic assertion gives the same state."""
        results = []
        for keep_pgx in (True, False):
            ev, rd = rows()
            set_value(ev, "D6", "assertion_join", "classification", "likely_pathogenic")
            if not keep_pgx:
                ev = drop(ev, "D6", "pgx")
                set_value(ev, "D6", "observation", "layers", "rare_variant")
            results.append(self.rare(run(ev, rd)))
        self.assertEqual(results[0], results[1])
        self.assertEqual(results[0][0][0], demo.REVIEW_REQUIRED)

    def test_rare_variant_state_takes_no_pgx_input(self):
        import inspect
        self.assertEqual(list(inspect.signature(demo.rare_variant_state).parameters),
                         ["consequences", "freq", "assertion"])


class OneObservationOneSignal(unittest.TestCase):
    def test_one_observation(self):
        ev, rd = rows()
        dup = [dict(r) for r in ev if r["observation_id"] == "D7" and r["evidence_class"] == "pgx"]
        ev += dup                                                  # exact duplicate rows
        ev += [dict(r, record_id="pgx_copy") for r in dup]         # same content under a new record id
        ev.reverse()                                               # row order must not matter
        rep = run(ev, rd)
        self.assertEqual(rep["observation_count"], 9)
        self.assertEqual(sorted(rep["observations"]["D7"]["interpretations"]), ["common_variant", "pgx"])
        self.assertEqual(demo.render(rep), demo.render(BASE))

    def test_conflicting_duplicate_is_an_input_error(self):
        ev, rd = rows()
        add(ev, "D7", "pgx_other", "pgx", {"allele_function": "no_function", "gene_endpoint": "UNRESOLVED"})
        with self.assertRaises(demo.InputError):
            run(ev, rd)

    def test_block_counts_once(self):
        ev, rd = rows()
        add(ev, "D10", "obs", "observation", {"gene": "GENE_D08", "allele_key": "synD:8120:T>G",
                                              "zygosity": "heterozygous", "layers": "common_variant"})
        add(ev, "D10", "call", "call_record", {"status": "CALL_RECORD_ACCEPTABLE"})
        add(ev, "D10", "assoc1", "association", {"trait": "TRAIT_X", "block": "BLOCK_1",
                                                 "effect_allele_carried": "yes", "effect": "+0.05"})
        rep = run(ev, rd)
        blocks = [(g["trait"], g["block"]) for g in rep["signals"]]
        self.assertEqual(blocks, [("TRAIT_X", "BLOCK_1"), ("TRAIT_Y", "BLOCK_2")])
        self.assertEqual(len(rep["signals"][0]["members"]), 3)
        supplied = {"+0.06", "+0.04", "+0.05", "+0.12"}
        line = [l for l in demo.render(rep).splitlines() if l.startswith("  TRAIT_X BLOCK_1")][0]
        self.assertEqual(set(NUMBER.findall(line)), supplied - {"+0.12"})

    def test_association_context_only(self):
        for k in ("D7", "D8", "D9"):
            st, reasons = BASE["observations"][k]["interpretations"]["common_variant"]
            self.assertEqual(st, demo.ASSOCIATION_ONLY)
            self.assertIn("does not establish causality, a causal gene or individual risk", reasons)
        text = demo.render(BASE).lower()
        for phrase in ("risk score", "polygenic", "explains", "causes "):
            self.assertNotIn(phrase, text)

    def test_carriage_is_not_determined_here(self):
        ev, rd = rows()
        set_value(ev, "D8", "association", "effect_allele_carried", "no")
        with self.assertRaises(demo.InputError):
            run(ev, rd)


class NoAggregate(unittest.TestCase):
    FORBIDDEN = {"score", "sum", "total", "burden", "aggregate", "combined", "verdict", "weight", "prs",
                 "certainty", "overall"}
    # "mismatch_burden" is one read-level metric inside the read-validity class; "score" is the mock
    # predictor's own output inside the prediction class. Neither combines classes.
    ALLOWED_KEYS = {"mismatch_burden", "score"}

    def keys(self, obj, path=""):
        if isinstance(obj, dict):
            for k, v in obj.items():
                yield f"{path}.{k}"
                yield from self.keys(v, f"{path}.{k}")
        elif isinstance(obj, (list, tuple)):
            for v in obj:
                yield from self.keys(v, path)

    def test_no_aggregate(self):
        bad = []
        for k in self.keys(BASE):
            leaf = k.rsplit(".", 1)[-1].lower()
            if leaf in self.ALLOWED_KEYS and (leaf != "score" or ".prediction." in k + "."):
                continue
            if set(leaf.split("_")) & self.FORBIDDEN:
                bad.append(k)
        self.assertEqual(bad, [])
        self.assertNotIn("score", BASE["observations"]["D3"]["dimensions"])

    def test_every_number_in_the_report_comes_from_one_input_or_one_derivation(self):
        """No printed number is a sum or average across evidence classes or across observations."""
        allowed = {v for r in EV0 for v in NUMBER.findall(r["value"])}
        p = BASE["parameters"]
        allowed |= {f"{x:.2f}" for x in p["het_window"]}
        for k in ("D1", "D2"):
            m = BASE["observations"][k]["validity"]["metrics"]
            allowed |= {f"{m['alt_fraction']:.2f}", f"{m['bq_ref']:.1f}", f"{m['bq_alt']:.1f}",
                        f"{m['mm_ref']:.2f}", f"{m['mm_alt']:.2f}", f"{m['bq_ref'] - m['bq_alt']:.1f}",
                        f"{m['mm_alt'] - m['mm_ref']:.2f}"}
        allowed |= {str(p["rarity_threshold"])}
        found = set(NUMBER.findall(demo.render(BASE)))
        self.assertEqual(found - allowed, set())

    def test_unknown_score_fields_fail(self):
        """Each extra field is added to an existing, otherwise valid record with the correct source,
        so the only thing wrong is the field itself."""
        cases = (("D8", "assoc1", "association", "combined_score"), ("D2", "pred", "prediction", "weight"),
                 ("D1", "obs", "observation", "evidence_score"), ("D7", "pgx", "pgx", "risk_burden"))
        for obs, rid, cls, field in cases:
            ev, rd = rows()
            ev.append(dict(observation_id=obs, record_id=rid, evidence_class=cls, source=demo.SCHEMA[cls][0],
                           field=field, value="1"))
            with self.assertRaisesRegex(demo.InputError, "unknown field", msg=(cls, field)):
                run(ev, rd)
        ev, rd = rows()
        ev.append(dict(observation_id="D8", record_id="x", evidence_class="aggregate", source="any",
                       field="combined_score", value="1"))
        with self.assertRaisesRegex(demo.InputError, "unknown evidence class"):
            run(ev, rd)

    def test_inconsistent_links_fail(self):
        ev, rd = rows()
        set_value(ev, "D8", "observation", "layers", "common_variant,pgx")
        with self.assertRaises(demo.InputError):
            run(ev, rd)


class ValidityPersistsAndNegativesAreScoped(unittest.TestCase):
    def test_validity_persists(self):
        ev, rd = rows()
        set_value(ev, "D1", "frequency", "value", "0.35")       # a frequency filter alone would drop it
        rep = run(ev, rd)
        d1 = rep["observations"]["D1"]
        self.assertEqual(d1["validity"], BASE["observations"]["D1"]["validity"])
        self.assertEqual(state(rep, "D1"), demo.NOT_INTERPRETED)
        self.assertIn("D1", rep["rare_variant_summary"]["by_state"][demo.NOT_INTERPRETED])
        self.assertIn("failed: ALT fraction", demo.render(rep))

    def test_scoped_negative(self):
        s = BASE["rare_variant_summary"]
        self.assertEqual(s["status"], "SCOPED_NEGATIVE_PENDING_REVIEW")
        self.assertEqual(s["pending"], ["D4", "D5"])
        self.assertEqual(s["by_state"][demo.NOT_INTERPRETED], ["D1"])
        self.assertEqual(s["by_state"][demo.VUS_RETAINED], ["D2"])
        self.assertEqual(s["exclusions"], demo.EXCLUSIONS)
        ev, rd = rows()                                         # resolve the two pending observations
        set_value(ev, "D4", "frequency", "value", "0.35")
        set_value(ev, "D5", "assertion_lookup", "classification", "benign")
        rep = run(ev, rd)
        s2 = rep["rare_variant_summary"]
        self.assertEqual(s2["status"], "SCOPED_NEGATIVE")
        self.assertEqual(s2["by_state"][demo.NOT_INTERPRETED], ["D1"])
        self.assertEqual(s2["by_state"][demo.VUS_RETAINED], ["D2"])
        text = demo.render(rep)
        self.assertIn("status: SCOPED_NEGATIVE. No observation is established as an explanation within this scope.", text)
        self.assertIn("not assessed: " + ", ".join(demo.EXCLUSIONS), text)

    def test_negative_is_never_global(self):
        for t in (demo.render(BASE),):
            self.assertNotIn("no pathogenic variant", t.lower())
            self.assertNotIn("negative result", t.lower())


class Snapshot(unittest.TestCase):
    def test_snapshot(self):
        self.assertEqual(demo.render(demo.evaluate()), (HERE / "expected_output.txt").read_text())

    def test_standalone(self):
        """Clean copy, isolated interpreter, sockets disabled: the output is unchanged."""
        with tempfile.TemporaryDirectory() as td:
            dst = Path(td) / "case_d"
            shutil.copytree(HERE, dst, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
            guard = ("import socket, runpy, sys\n"
                     "def _blocked(*a, **k): raise OSError('network disabled for this test')\n"
                     "socket.socket = _blocked; socket.create_connection = _blocked\n"
                     "sys.argv = ['case_d_demo.py']\n"
                     "runpy.run_path('case_d_demo.py', run_name='__main__')\n")
            env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
            r = subprocess.run([sys.executable, "-I", "-B", "-c", guard], cwd=dst, env=env,
                               capture_output=True, text=True, timeout=60)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertEqual(r.stdout, (HERE / "expected_output.txt").read_text())


if __name__ == "__main__":
    unittest.main()
