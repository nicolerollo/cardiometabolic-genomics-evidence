"""Behavioral tests for Case E. Most tests change one synthetic input and check what may move and
what may not. Standard library only; no network."""
import copy
import random
import shutil
import tempfile
import unittest
from decimal import Decimal
from pathlib import Path

import case_e_demo as demo

HERE = Path(__file__).resolve().parent
SOURCES, INDIVIDUAL = demo.load()

# Test-only site on the synthetic autosomal contig. A single-field genotype is used only here, to show
# that ploidy is read from the call; it says nothing about chromosome copy number.
T_POS = "1250"
T_REF, T_ALT, T_THIRD = "G", "A", "C"
T_MARKER = "MK_T"
# Deliberately wrong recorded values for a called diploid row, and labels that are only whitespace.
WRONG_PLOIDY = (0, 1, 3, None)
OUT_OF_BOUNDS_DOSAGE = (-1, 3)
BLANK_LABELS = (" ", "   ", "\t", "\u00a0")
OUTPUT_FIELDS = {
    "observation_id", "source_id", "marker_id", "identity", "reported_effect_allele", "reported_other_allele",
    "reported_value", "measure", "direction_convention", "trait", "population_layer", "signal_label",
    "equivalence_key", "anchor_id", "aligned_effect_allele", "direction_state", "aligned_value", "record_id",
    "genotype_state", "called_ploidy", "mapping_state", "mapping_reason", "effect_orientation",
    "effect_allele_index", "effect_allele_dosage", "terminal_state"}


def study(observation_id, effect=T_REF, other=T_ALT, value="+7", source="SRC_2", pos=T_POS, build="SYNB1",
          measure="SIGNED_ADDITIVE", trait="TRAIT_A", layer="POP_A", signal="SIGNAL_T", key="", marker=T_MARKER):
    return source, {"observation_id": observation_id, "marker_id": marker, "build": build, "contig": "synE",
                    "pos": pos, "effect_allele": effect, "other_allele": other, "measure": measure,
                    "value": value, "trait": trait, "population_layer": layer, "signal_label": signal,
                    "equivalence_key": key}


def genotype(gt, ref=T_REF, alt=T_ALT, pos=T_POS, record_id="T1", origin="BIALLELIC_SITE", build="SYNB1"):
    return {"record_id": record_id, "marker_id": T_MARKER, "build": build, "contig": "synE", "pos": pos,
            "ref": ref, "alt": alt, "gt": gt, "site_origin": origin}


def sources_with(*observations, base=False, orders=("1", "2")):
    """Two effect/other sources holding only the given observations (or the fixtures plus them)."""
    if base:
        sources = copy.deepcopy(SOURCES)
    else:
        sources = [{"source_id": name, "order": order, "schema": "EFFECT_OTHER", "strand": "plus",
                    "direction_convention": "POSITIVE_HIGHER", "file": "-", "rows": []}
                   for name, order in zip(("SRC_1", "SRC_2"), orders)]
    for name, row in observations:
        target = next(s for s in sources if s["source_id"] == name)
        if target["schema"] == "PAIR_PLUS_EA":
            row = dict(row)
            effect, other = row.pop("effect_allele"), row.pop("other_allele")
            row.update(ref=other, alt=effect, ea=effect)
        target["rows"].append(row)
    return sources


def run(observations, genotypes, **kwargs):
    return demo.evaluate(sources_with(*observations, **kwargs), genotypes)


def rows_by_id(result):
    return {r["observation_id"]: r for r in result["observations"]}


def one(observation_kwargs=None, gt="0/1", **genotype_kwargs):
    result = run([study("T_A", **(observation_kwargs or {}))], [genotype(gt, **genotype_kwargs)])
    return result["observations"][0]


class DisplayedObservations(unittest.TestCase):
    def setUp(self):
        self.result = demo.evaluate()
        self.rows = rows_by_id(self.result)

    def test_s1_reference_effect_heterozygote_has_one_copy(self):
        row = self.rows["OBS_11"]
        self.assertEqual((row["effect_orientation"], row["effect_allele_dosage"]), ("EFFECT_IS_REF", 1))

    def test_s1_early_rule_would_have_said_not_carried(self):
        self.assertEqual(demo.alt_only_carrier_label("A", "C"), "CARRIES_OTHER_ALLELE")
        self.assertIn("'carrier only if effect == ALT': CARRIES_OTHER_ALLELE; effect-allele dosage: 1",
                      (HERE / "expected_output.txt").read_text(encoding="utf-8"))

    def test_s2_dosage_counts_the_effect_allele_not_alt(self):
        row = self.rows["OBS_12"]
        self.assertEqual((row["called_ploidy"], row["effect_allele_dosage"], row["effect_allele_index"]), (2, 0, 0))

    def test_s2_direction_is_not_reversed_because_the_effect_allele_is_ref(self):
        row = self.rows["OBS_12"]
        self.assertEqual((row["aligned_value"], row["direction_state"]), (Decimal("4"), "POSITIVE"))

    def test_s2_reexpressed_sign_and_dosage_move_together(self):
        row = self.rows["OBS_22"]
        self.assertEqual((row["reported_effect_allele"], row["reported_value"]), ("T", "+5"))
        self.assertEqual((row["aligned_effect_allele"], row["aligned_value"], row["effect_allele_dosage"]),
                         ("G", Decimal("-5"), 0))
        self.assertEqual(row["called_ploidy"] - row["effect_allele_dosage"], 2)   # copies of the reported allele

    def test_s3_mismatch_is_unresolved_and_the_genotype_stays_called(self):
        row = self.rows["OBS_13"]
        self.assertEqual((row["mapping_state"], row["mapping_reason"], row["terminal_state"]),
                         ("UNRESOLVED", "ALLELE_PAIR_MISMATCH", "UNRESOLVED_ALLELE_MAPPING"))
        self.assertIsNone(row["effect_allele_dosage"])
        self.assertEqual((row["genotype_state"], row["called_ploidy"]), ("CALLED", 2))

    def test_s3_keeps_its_study_facts(self):
        row = self.rows["OBS_13"]
        self.assertEqual((row["aligned_effect_allele"], row["aligned_value"], row["direction_state"],
                          row["trait"], row["population_layer"]), ("T", Decimal("6"), "POSITIVE", "TRAIT_A", "POP_A"))

    def test_layers_concordant_for_s1_and_discordant_for_s2_with_both_kept(self):
        results = {(c["first"], c["second"]): c["result"] for c in self.result["comparisons"]}
        self.assertEqual(results, {("OBS_11", "OBS_21"): "CONCORDANT", ("OBS_12", "OBS_22"): "DISCORDANT"})
        self.assertLessEqual({"OBS_12", "OBS_22"}, set(self.rows))


class DosageAndGenotype(unittest.TestCase):
    def test_one_field_call_has_ploidy_one(self):
        for gt, dosage in (("0", 1), ("1", 0)):
            row = one(gt=gt)
            self.assertEqual((row["called_ploidy"], row["effect_allele_dosage"]), (1, dosage))

    def test_one_field_sign_and_dosage_move_together(self):
        result = run([study("T_A", source="SRC_1", value="+7"),
                      study("T_B", effect=T_ALT, other=T_REF, value="+8", layer="POP_B")], [genotype("1")])
        row = rows_by_id(result)["T_B"]
        self.assertEqual((row["aligned_effect_allele"], row["aligned_value"], row["effect_allele_dosage"]),
                         (T_REF, Decimal("-8"), 0))

    def test_missing_allele_is_no_call_not_zero(self):
        for gt in ("./.", ".", "0/.", ".|1"):
            row = one(gt=gt)
            self.assertEqual((row["genotype_state"], row["terminal_state"], row["called_ploidy"],
                              row["effect_allele_dosage"]), ("NO_CALL", "NO_CALL", None, None))
            self.assertEqual(row["mapping_state"], "MAPPED")

    def test_phasing_delimiter_does_not_change_dosage(self):
        self.assertEqual(one(gt="0/1")["effect_allele_dosage"], one(gt="0|1")["effect_allele_dosage"])
        self.assertEqual(one(gt="1|0")["effect_allele_dosage"], 1)

    def test_effect_allele_equal_to_alt_is_counted(self):
        row = one({"effect": T_ALT, "other": T_REF}, gt="1/1")
        self.assertEqual((row["effect_orientation"], row["effect_allele_dosage"]), ("EFFECT_IS_ALT", 2))

    def test_no_record_is_unresolved_not_zero_and_not_no_call(self):
        result = run([study("T_A")], [])
        row = result["observations"][0]
        self.assertEqual((row["genotype_state"], row["mapping_reason"], row["terminal_state"],
                          row["effect_allele_dosage"]),
                         ("NO_RECORD", "NO_INDIVIDUAL_RECORD", "UNRESOLVED_ALLELE_MAPPING", None))

    def test_another_build_is_not_borrowed(self):
        row = one({"build": "SYNB2"})
        self.assertEqual((row["genotype_state"], row["effect_allele_dosage"]), ("NO_RECORD", None))


class AlleleIdentity(unittest.TestCase):
    def test_same_marker_and_position_with_another_pair_does_not_map(self):
        row = one({"other": T_THIRD})
        self.assertEqual((row["mapping_state"], row["effect_allele_dosage"], row["genotype_state"],
                          row["called_ploidy"]), ("UNRESOLVED", None, "CALLED", 2))

    def test_complemented_pair_is_not_guessed(self):
        row = one({"effect": "C", "other": "T"})
        self.assertEqual(row["mapping_reason"], "ALLELE_PAIR_MISMATCH")

    def test_marker_id_is_not_needed_to_match(self):
        self.assertEqual(one({"marker": "MK_OTHER"})["effect_allele_dosage"], 1)

    def test_lone_split_record_from_a_multiallelic_site_is_out_of_scope(self):
        row = one(origin="MULTIALLELIC_SITE")
        self.assertEqual((row["genotype_state"], row["terminal_state"], row["mapping_state"],
                          row["effect_allele_dosage"], row["called_ploidy"]),
                         ("OUT_OF_SCOPE", "OUT_OF_SCOPE", "NOT_ATTEMPTED", None, None))

    def test_joined_multiallelic_record_is_not_reduced_to_its_first_alt(self):
        row = one(gt="0/2", alt=f"{T_ALT},{T_THIRD}", origin="MULTIALLELIC_SITE")
        self.assertEqual((row["terminal_state"], row["effect_allele_dosage"]), ("OUT_OF_SCOPE", None))

    def test_two_pairs_at_one_position_are_out_of_scope(self):
        result = run([study("T_A")], [genotype("0/1"), genotype("0/1", alt=T_THIRD, record_id="T2")])
        self.assertEqual(result["observations"][0]["terminal_state"], "OUT_OF_SCOPE")

    def test_several_alts_declared_biallelic_stop(self):
        with self.assertRaises(demo.InputError):
            one(alt=f"{T_ALT},{T_THIRD}")

    def test_site_origin_must_be_declared(self):
        for origin in ("", "UNKNOWN"):
            with self.assertRaises(demo.InputError):
                one(origin=origin)

    def test_ambiguous_genotype_lookup_key_stops(self):
        for second in (genotype("0/0", record_id="T2"), genotype("0/0", ref=T_ALT, alt=T_REF, record_id="T2")):
            with self.assertRaises(demo.InputError):
                run([study("T_A")], [genotype("0/1"), second])


class Alignment(unittest.TestCase):
    PAIRED = [study("T_10", effect=T_ALT, other=T_REF, value="+7", source="SRC_1"),
              study("T_2", value="+8", source="SRC_1"),
              study("T_1", value="+9", source="SRC_2", layer="POP_B")]

    def test_anchor_is_lowest_id_in_first_source(self):
        rows = rows_by_id(run(self.PAIRED, [genotype("1/1")]))
        # "T_10" precedes "T_2" by code point; "T_1" is lower still but sits in the second source.
        self.assertEqual({r["anchor_id"] for r in rows.values()}, {"T_10"})
        self.assertEqual({r["aligned_effect_allele"] for r in rows.values()}, {T_ALT})
        self.assertEqual({k: r["aligned_value"] for k, r in rows.items()},
                         {"T_10": Decimal("7"), "T_2": Decimal("-8"), "T_1": Decimal("-9")})
        self.assertEqual({r["effect_allele_dosage"] for r in rows.values()}, {2})
        self.assertEqual(len(rows), 3)

    def test_declared_order_decides_the_first_source(self):
        rows = rows_by_id(run(self.PAIRED, [genotype("1/1")], orders=("2", "1")))
        self.assertEqual({r["anchor_id"] for r in rows.values()}, {"T_1"})
        self.assertEqual({r["effect_allele_dosage"] for r in rows.values()}, {0})

    def test_row_order_does_not_matter(self):
        genotypes = [genotype("1/1")]
        reference = run(self.PAIRED, genotypes)
        for seed in range(6):
            shuffled = list(self.PAIRED)
            random.Random(seed).shuffle(shuffled)
            self.assertEqual(run(shuffled, genotypes), reference)
        fixtures = copy.deepcopy(SOURCES)
        for source in fixtures:
            source["rows"].reverse()
        self.assertEqual(demo.evaluate(fixtures[::-1], INDIVIDUAL[::-1]), demo.evaluate())

    def test_study_side_does_not_depend_on_genotypes(self):
        sources = sources_with(*self.PAIRED)
        fields = ("anchor_id", "aligned_effect_allele", "aligned_value", "direction_state")
        views = []
        for genotypes in ([], [genotype("0/0")], [genotype("./.")], [genotype("0/1", origin="MULTIALLELIC_SITE")],
                          [genotype("1/1", ref=T_ALT, alt=T_REF)]):
            result = demo.evaluate(copy.deepcopy(sources), genotypes)
            views.append(([tuple(r[f] for f in fields) for r in result["observations"]], result["comparisons"]))
        self.assertTrue(all(view == views[0] for view in views))

    def test_individual_ref_alt_order_never_changes_a_sign(self):
        straight = one(gt="0/1")
        swapped = one(gt="0/1", ref=T_ALT, alt=T_REF)
        self.assertEqual(straight["aligned_value"], swapped["aligned_value"])
        self.assertEqual((straight["effect_orientation"], swapped["effect_orientation"]),
                         ("EFFECT_IS_REF", "EFFECT_IS_ALT"))

    def test_inconsistent_rows_are_rejected(self):
        result = demo.evaluate()
        sites = demo.index_individual(INDIVIDUAL)
        row = rows_by_id(result)["OBS_22"]
        for change in ({"effect_allele_dosage": 2}, {"aligned_value": Decimal("5")}, {"effect_allele_index": 1},
                       {"aligned_effect_allele": "A"}, {"direction_state": "POSITIVE"},
                       {"effect_orientation": "EFFECT_IS_ALT"}):
            with self.assertRaises(demo.InputError):
                demo.check_row({**row, **change}, sites)


class PloidyInvariant(unittest.TestCase):
    def setUp(self):
        self.sites = demo.index_individual(INDIVIDUAL)
        self.rows = rows_by_id(demo.evaluate())

    def test_corrupted_recorded_ploidy_is_rejected(self):
        for observation_id in ("OBS_11", "OBS_13"):          # a mapped row and an unresolved row
            for wrong in WRONG_PLOIDY:
                with self.assertRaisesRegex(demo.InputError, "recorded ploidy"):
                    demo.check_row({**self.rows[observation_id], "called_ploidy": wrong}, self.sites)

    def test_dosage_outside_called_ploidy_is_rejected(self):
        for wrong in OUT_OF_BOUNDS_DOSAGE:
            with self.assertRaisesRegex(demo.InputError, "outside 0 to called ploidy"):
                demo.check_row({**self.rows["OBS_11"], "effect_allele_dosage": wrong}, self.sites)

    def test_ploidy_stays_blank_without_a_valid_in_scope_call(self):
        cases = ([genotype("./.")], [genotype("0/1", origin="MULTIALLELIC_SITE")], [])
        for genotypes in cases:
            row = run([study("T_A")], genotypes)["observations"][0]
            self.assertIsNone(row["called_ploidy"])
            with self.assertRaisesRegex(demo.InputError, "recorded ploidy"):
                demo.check_row({**row, "called_ploidy": 2}, demo.index_individual(genotypes))


class DirectionAndComparison(unittest.TestCase):
    def pair(self, second_kwargs, first_kwargs=None):
        result = run([study("T_A", source="SRC_1", **(first_kwargs or {})),
                      study("T_B", **{"layer": "POP_B", **second_kwargs})], [genotype("0/1")])
        return rows_by_id(result)["T_B"], result["comparisons"][0]

    def test_zero_effect_is_measured_but_not_directional(self):
        for value in ("0", "-0", "+0.0"):
            row, comparison = self.pair({"value": value, "effect": T_ALT, "other": T_REF})
            self.assertEqual((row["direction_state"], row["aligned_value"]), ("ZERO_EFFECT", Decimal(0)))
            self.assertEqual((comparison["result"], comparison["reasons"]),
                             ("NOT_ASSESSABLE", ["T_B:ZERO_EFFECT"]))

    def test_support_only_has_no_direction(self):
        row, comparison = self.pair({"measure": "SUPPORT_ONLY", "value": ""})
        self.assertEqual((row["direction_state"], row["aligned_value"]), ("SUPPORT_ONLY", None))
        self.assertEqual(comparison["reasons"], ["T_B:SUPPORT_ONLY"])
        self.assertEqual(row["effect_allele_dosage"], 1)

    def test_unsupported_measure_is_not_negated_or_compared(self):
        row, comparison = self.pair({"measure": "OTHER_MEASURE", "value": "-9", "effect": T_ALT, "other": T_REF})
        self.assertEqual((row["direction_state"], row["aligned_value"], row["reported_value"]),
                         ("UNSUPPORTED_MEASURE", None, "-9"))
        self.assertEqual(comparison["result"], "NOT_ASSESSABLE")

    def test_unsupported_direction_convention_is_not_compared(self):
        sources = sources_with(study("T_A", source="SRC_1"), study("T_B", layer="POP_B"))
        sources[1]["direction_convention"] = "OTHER_CONVENTION"
        result = demo.evaluate(sources, [genotype("0/1")])
        self.assertEqual(rows_by_id(result)["T_B"]["direction_state"], "UNSUPPORTED_CONVENTION")
        self.assertEqual(result["comparisons"][0]["reasons"],
                         ["DIFFERENT_DIRECTION_CONVENTION", "T_B:UNSUPPORTED_CONVENTION"])

    def test_cross_trait_pair_is_not_compared(self):
        _, comparison = self.pair({"trait": "TRAIT_B"})
        self.assertEqual((comparison["result"], comparison["reasons"]), ("NOT_ASSESSABLE", ["DIFFERENT_TRAIT"]))

    def test_same_population_layer_is_not_compared(self):
        _, comparison = self.pair({"layer": "POP_A"})
        self.assertEqual(comparison["reasons"], ["SAME_POPULATION_LAYER"])

    def test_records_aligned_to_different_alleles_are_not_compared(self):
        observations = demo.harmonize_study(sources_with(study("T_A", source="SRC_1"), study("T_B", layer="POP_B")))
        observations[1]["aligned_effect_allele"] = T_ALT
        self.assertEqual(demo.compare_layers(observations)[0]["reasons"], ["DIFFERENT_ALIGNED_ALLELE"])

    def test_different_allele_identities_are_never_paired(self):
        result = run([study("T_A", source="SRC_1"), study("T_B", other=T_THIRD, layer="POP_B")], [])
        self.assertEqual(result["comparisons"], [])


class RetentionAndLimits(unittest.TestCase):
    def test_shared_equivalence_key_grants_no_match_and_no_comparison(self):
        result = run([study("T_A", effect="GT", other="G", source="SRC_1", key="EQ_1"),
                      study("T_B", effect="GTT", other="GT", key="EQ_1", layer="POP_B")],
                     [genotype("0/1", ref="G", alt="GT")])
        rows = rows_by_id(result)
        self.assertEqual((rows["T_A"]["mapping_state"], rows["T_A"]["effect_allele_dosage"]), ("MAPPED", 1))
        self.assertEqual((rows["T_B"]["mapping_state"], rows["T_B"]["effect_allele_dosage"]), ("UNRESOLVED", None))
        self.assertEqual(result["comparisons"], [])
        self.assertEqual(rows["T_B"]["anchor_id"], "T_B")
        self.assertEqual({r["equivalence_key"] for r in rows.values()}, {"EQ_1"})

    def test_identical_source_facts_under_two_ids_are_both_kept(self):
        result = run([study("T_A", key="EQ_1"), study("T_B", key="EQ_1")], [genotype("0/1")])
        self.assertEqual([r["observation_id"] for r in result["observations"]], ["T_A", "T_B"])

    def test_shared_signal_label_yields_no_count_sum_or_score(self):
        result = run([study("T_A", value="+7"), study("T_B", value="+8")], [genotype("0/1")])
        self.assertEqual([r["signal_label"] for r in result["observations"]], ["SIGNAL_T", "SIGNAL_T"])
        self.assertEqual(set(result), {"observations", "comparisons"})
        for row in result["observations"]:
            self.assertEqual(set(row), OUTPUT_FIELDS)
        self.assertEqual([r["aligned_value"] for r in result["observations"]], [Decimal("7"), Decimal("8")])

    def test_trait_population_and_source_facts_travel_unchanged(self):
        fixtures = copy.deepcopy(SOURCES)
        rows = rows_by_id(demo.evaluate())
        for source in fixtures:
            for raw in source["rows"]:
                row = rows[raw["observation_id"]]
                for field in ("trait", "population_layer", "signal_label", "marker_id", "measure"):
                    self.assertEqual(row[field], raw[field])
                self.assertEqual(row["reported_value"], raw["value"])

    def test_only_technical_terminal_states_exist(self):
        self.assertEqual(demo.TERMINAL_STATES, ("HARMONIZED_ASSOCIATION", "NO_CALL", "UNRESOLVED_ALLELE_MAPPING",
                                                "OUT_OF_SCOPE"))
        results = [demo.evaluate(), run([study("T_A")], [genotype("./.")]), run([study("T_A")], []),
                   run([study("T_A")], [genotype("0/1", origin="MULTIALLELIC_SITE")])]
        self.assertEqual({r["terminal_state"] for result in results for r in result["observations"]},
                         set(demo.TERMINAL_STATES))


class SourceSchemas(unittest.TestCase):
    def test_source_ref_column_is_not_the_genome_reference(self):
        raw = next(r for r in SOURCES[0]["rows"] if r["observation_id"] == "OBS_11")
        genome_ref = next(g for g in INDIVIDUAL if g["record_id"] == "S1")["ref"]
        self.assertNotEqual(raw["ref"], genome_ref)
        row = rows_by_id(demo.evaluate())["OBS_11"]
        self.assertEqual((row["reported_effect_allele"], row["reported_other_allele"], row["effect_orientation"]),
                         (raw["ea"], raw["ref"], "EFFECT_IS_REF"))

    def copied_fixtures(self, name, old, new):
        folder = Path(tempfile.mkdtemp())
        self.addCleanup(shutil.rmtree, folder)
        shutil.copytree(demo.FIXTURES, folder / "fixtures")
        target = folder / "fixtures" / name
        text = target.read_text(encoding="utf-8")
        self.assertIn(old, text)
        target.write_text(text.replace(old, new, 1), encoding="utf-8")
        return folder / "fixtures"

    def test_header_that_does_not_match_the_declared_schema_stops(self):
        for name, old, new in (("source_one.tsv", "\tea\t", "\teffect_allele\t"),
                               ("source_two.tsv", "effect_allele\tother_allele", "other_allele\teffect_allele"),
                               ("sources.tsv", "PAIR_PLUS_EA", "EFFECT_OTHER"),
                               ("individual.tsv", "\tsite_origin", "")):
            with self.assertRaises(demo.InputError):
                demo.load(self.copied_fixtures(name, old, new))

    def test_undeclared_strand_stops(self):
        for strand in ("", "minus"):
            sources = copy.deepcopy(SOURCES)
            sources[0]["strand"] = strand
            with self.assertRaises(demo.InputError):
                demo.evaluate(sources, INDIVIDUAL)

    def test_effect_allele_outside_the_listed_pair_stops(self):
        sources = copy.deepcopy(SOURCES)
        sources[0]["rows"][0]["ea"] = "G"
        with self.assertRaises(demo.InputError):
            demo.evaluate(sources, INDIVIDUAL)


class MalformedInput(unittest.TestCase):
    def stops(self, observations, genotypes):
        with self.assertRaises(demo.InputError):
            run(observations, genotypes)

    def test_identical_or_invalid_alleles_stop(self):
        for effect, other in ((T_REF, T_REF), ("N", T_ALT), ("", T_ALT), (f"{T_ALT},{T_THIRD}", T_REF), ("g", T_ALT)):
            self.stops([study("T_A", effect=effect, other=other)], [])
        self.stops([], [genotype("0/1", alt=T_REF)])
        self.stops([], [genotype("0/1", ref="N")])

    def test_malformed_genotypes_stop(self):
        for gt in ("", "0/1/1", "0-1", "A/G", "0/", "2/2", "0/2"):
            self.stops([], [genotype(gt)])

    def test_nonfinite_or_unparsable_effect_stops(self):
        for value in ("NaN", "inf", "-Infinity", "7e", "seven", " 7", "7_0"):
            self.stops([study("T_A", value=value)], [])
            self.stops([study("T_A", value=value, measure="OTHER_MEASURE")], [])

    def test_blank_signed_value_and_valued_support_only_stop(self):
        self.stops([study("T_A", value="")], [])
        self.stops([study("T_A", measure="SUPPORT_ONLY", value="+7")], [])

    def test_missing_study_context_stops_before_comparison(self):
        for kwargs in ({"trait": ""}, {"layer": ""}):
            self.stops([study("T_A", source="SRC_1"), study("T_B", **kwargs)], [])

    def test_whitespace_only_trait_stops_before_comparison(self):
        for blank in BLANK_LABELS:
            self.stops([study("T_A", source="SRC_1"), study("T_B", trait=blank, layer="POP_B")], [])

    def test_whitespace_only_population_layer_stops_before_comparison(self):
        for blank in BLANK_LABELS:
            self.stops([study("T_A", source="SRC_1"), study("T_B", layer=blank)], [])

    def test_valid_context_labels_are_kept_as_supplied(self):
        row = run([study("T_A", trait=" TRAIT_B ", layer="POP_B ")], [])["observations"][0]
        self.assertEqual((row["trait"], row["population_layer"]), (" TRAIT_B ", "POP_B "))

    def test_duplicate_observation_or_record_id_stops(self):
        self.stops([study("T_A", source="SRC_1"), study("T_A", layer="POP_B")], [])
        self.stops([], [genotype("0/1"), genotype("0/1", pos="1251")])

    def test_duplicate_source_order_stops(self):
        with self.assertRaises(demo.InputError):
            run([study("T_A")], [], orders=("1", "1"))


class Snapshot(unittest.TestCase):
    def test_report_equals_expected_output(self):
        text = demo.report(demo.evaluate(SOURCES, INDIVIDUAL), SOURCES, INDIVIDUAL)
        self.assertEqual(text, (HERE / "expected_output.txt").read_text(encoding="utf-8"))


if __name__ == "__main__":
    unittest.main()
