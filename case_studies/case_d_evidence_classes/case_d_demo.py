"""Case D: evidence classes are not interchangeable.

A synthetic, standard-library-only demonstration. It reads two small fixtures, derives read-level
validity for the two observations that have per-read records, keeps every evidence class in its own
dimension, and prints one report. It does not call variants, harmonize alleles, compute dosages,
build signal blocks or combine evidence into a score.

Every gene, allele, read, frequency, score, assertion and effect value here is invented.
"""
import csv
import sys
from pathlib import Path
from statistics import mean

HERE = Path(__file__).resolve().parent
FIXTURES = HERE / "fixtures"

# Demonstration parameters (toy teaching criteria). They are chosen to make this example
# readable. They are not clinical, caller-grade or historical thresholds.
HET_WINDOW = (0.30, 0.70)        # ALT fraction consistent with a heterozygous call
BQ_DEFICIT_LIMIT = 10.0            # mean ALT base quality may be at most this far below mean REF
MISMATCH_EXCESS_LIMIT = 2.0        # mean ALT mismatches elsewhere in the read may exceed REF by at most this
RARITY_THRESHOLD = 0.005         # observed frequency below this is "observed rare"
STRONG_PREDICTION = 0.80         # mock predictor band boundary, reported only

LAYERS = ("rare_variant", "pgx", "common_variant")

# Every class, its single permitted source and its permitted fields. Anything else is an input error,
# so a combined score, weight or burden field cannot enter through the fixtures.
SCHEMA = {
    "observation": ("synthetic_call_set", {"gene", "allele_key", "zygosity", "layers"}),
    "call_record": ("synthetic_call_set", {"status"}),
    "consequence": ("mock_consequence_annotator", {"type", "severity", "transcript_role"}),
    "frequency": ("mock_population_panel", {"value"}),
    "prediction": ("mock_missense_predictor", {"score"}),
    "assertion_join": ("mock_assertion_database", {"status", "classification"}),
    "assertion_lookup": ("mock_assertion_database", {"allele_key", "classification"}),
    "pgx": ("mock_pgx_allele_definitions", {"allele_function", "gene_endpoint"}),
    "association": ("mock_association_catalog", {"trait", "block", "effect_allele_carried", "effect"}),
}
SINGLE = {"observation", "call_record", "frequency", "prediction", "assertion_join", "pgx"}
REQUIRED = {"observation": {"gene", "allele_key", "zygosity", "layers"}, "call_record": {"status"},
            "consequence": {"type", "severity", "transcript_role"}, "frequency": {"value"},
            "prediction": {"score"}, "assertion_join": {"status"},
            "assertion_lookup": {"allele_key", "classification"},
            "pgx": {"allele_function", "gene_endpoint"},
            "association": {"trait", "block", "effect_allele_carried", "effect"}}

ASSERTION_CLASSES = ("pathogenic", "likely_pathogenic", "uncertain_significance",
                     "conflicting_pathogenicity_classifications", "likely_benign", "benign")
JOIN_STATUSES = ("MATCHED", "BLANK", "NOT_QUERIED", "LOOKUP_ERROR")
READ_COLUMNS = ["observation_id", "read_id", "supports", "mapping_quality", "base_quality",
                "mismatches_elsewhere"]
EVIDENCE_COLUMNS = ["observation_id", "record_id", "evidence_class", "source", "field", "value"]

# Validity states (three distinct values; only the first two are derived from reads)
READ_QC_FAILED = "READ_QC_FAILED"
READ_QC_ADMISSIBLE = "READ_QC_ADMISSIBLE"
CALL_RECORD_ONLY = "CALL_RECORD_ACCEPTABLE_READ_QC_NOT_PERFORMED"

# Demonstration labels for interpretation states
NOT_INTERPRETED = "NOT_INTERPRETED_GENOTYPE_VALIDITY_FAILED"
VUS_RETAINED = "VUS_RETAINED"
NOT_ESTABLISHED = "NOT_ESTABLISHED_EXPLANATORY_IN_SCOPE"
REVIEW_REQUIRED = "REVIEW_REQUIRED"
PGX_UNRESOLVED = "PGX_ALLELE_RELEVANT_GENE_UNRESOLVED"
ASSOCIATION_ONLY = "ASSOCIATION_CONTEXT_ONLY"

EXCLUSIONS = ["structural and copy-number variation", "repeat expansions", "noncoding variation",
              "positions without a call"]


class InputError(ValueError):
    """A fixture value or link the demonstration does not accept."""


# ---------------------------------------------------------------------------------------------
# Loading and validation
# ---------------------------------------------------------------------------------------------

def read_tsv(path):
    with open(path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = [dict(r) for r in reader]
        return reader.fieldnames, rows


def load(evidence_rows=None, read_rows=None):
    """Return (evidence_rows, read_rows), from the fixtures unless rows are supplied."""
    if evidence_rows is None:
        cols, evidence_rows = read_tsv(FIXTURES / "evidence.tsv")
        if cols != EVIDENCE_COLUMNS:
            raise InputError(f"evidence.tsv columns {cols}")
    if read_rows is None:
        cols, read_rows = read_tsv(FIXTURES / "read_evidence.tsv")
        if cols != READ_COLUMNS:
            raise InputError(f"read_evidence.tsv columns {cols}")
    return evidence_rows, read_rows


def parse_fraction(text, what):
    try:
        x = float(text)
    except ValueError:
        raise InputError(f"{what}: not a number: {text!r}")
    if not 0.0 <= x <= 1.0:
        raise InputError(f"{what}: outside 0 to 1: {text!r}")
    return x


def collect(evidence_rows):
    """Group long-format rows into records: {obs: {class: [record dict, ...]}}."""
    grouped = {}
    for r in evidence_rows:
        if set(r) != set(EVIDENCE_COLUMNS) or any(v is None for v in r.values()):
            raise InputError(f"malformed evidence row: {r}")
        cls, field, src = r["evidence_class"], r["field"], r["source"]
        if cls not in SCHEMA:
            raise InputError(f"unknown evidence class {cls!r}")
        want_src, fields = SCHEMA[cls]
        if src != want_src:
            raise InputError(f"{cls}: unexpected source {src!r}")
        if field not in fields:
            raise InputError(f"{cls}: unknown field {field!r}")
        rec = grouped.setdefault(r["observation_id"], {}).setdefault(cls, {}).setdefault(r["record_id"], {})
        value = r["value"]
        if field in rec and rec[field] != value:
            raise InputError(f"{r['observation_id']} {cls} {r['record_id']}: conflicting values for {field}")
        rec[field] = value
    out = {}
    for obs, classes in grouped.items():
        out[obs] = {}
        for cls, records in classes.items():
            unique = []
            for rid in sorted(records):
                rec = records[rid]
                missing = REQUIRED[cls] - set(rec)
                if missing:
                    raise InputError(f"{obs} {cls} {rid}: missing {sorted(missing)}")
                if rec not in unique:          # identical content from a duplicate record is one record
                    unique.append(rec)
            if cls in SINGLE and len(unique) > 1:
                raise InputError(f"{obs}: more than one distinct {cls} record")
            out[obs][cls] = unique
    return out


def read_records(read_rows, observations):
    reads = {}
    for r in read_rows:
        if set(r) != set(READ_COLUMNS) or any(v is None for v in r.values()):
            raise InputError(f"malformed read row: {r}")
        if r["observation_id"] not in observations:
            raise InputError(f"read evidence for unknown observation {r['observation_id']!r}")
        if r["supports"] not in ("REF", "ALT"):
            raise InputError(f"read {r['read_id']}: supports must be REF or ALT")
        try:
            vals = {k: int(r[k]) for k in ("mapping_quality", "base_quality", "mismatches_elsewhere")}
        except ValueError:
            raise InputError(f"read {r['read_id']}: non-integer quality or mismatch value")
        if min(vals.values()) < 0:
            raise InputError(f"read {r['read_id']}: negative value")
        reads.setdefault(r["observation_id"], []).append(dict(supports=r["supports"], **vals))
    return reads


# ---------------------------------------------------------------------------------------------
# Dimensions
# ---------------------------------------------------------------------------------------------

def read_qc(reads):
    """Derive technical admissibility from per-read records under the three toy criteria.
    Mapping quality is reported and never used as a criterion."""
    ref = [r for r in reads if r["supports"] == "REF"]
    alt = [r for r in reads if r["supports"] == "ALT"]
    if not ref or not alt:
        raise InputError("read evidence needs both REF- and ALT-supporting reads")
    m = {
        "reads": len(reads), "alt": len(alt), "ref": len(ref),
        "alt_fraction": len(alt) / len(reads),
        "bq_ref": mean(r["base_quality"] for r in ref), "bq_alt": mean(r["base_quality"] for r in alt),
        "mm_ref": mean(r["mismatches_elsewhere"] for r in ref),
        "mm_alt": mean(r["mismatches_elsewhere"] for r in alt),
        "mapq_ref": mean(r["mapping_quality"] for r in ref), "mapq_alt": mean(r["mapping_quality"] for r in alt),
    }
    lo, hi = HET_WINDOW
    criteria = [
        ("alt_fraction", lo <= m["alt_fraction"] <= hi,
         f"ALT fraction {m['alt_fraction']:.2f} outside the toy heterozygous window {lo:.2f} to {hi:.2f}"),
        ("base_quality", m["bq_ref"] - m["bq_alt"] <= BQ_DEFICIT_LIMIT,
         f"mean ALT base quality {m['bq_alt']:.1f} is {m['bq_ref'] - m['bq_alt']:.1f} below REF "
         f"(toy limit {BQ_DEFICIT_LIMIT:.0f})"),
        ("mismatch_burden", m["mm_alt"] - m["mm_ref"] <= MISMATCH_EXCESS_LIMIT,
         f"mean ALT mismatches {m['mm_alt']:.2f} exceed REF by {m['mm_alt'] - m['mm_ref']:.2f} "
         f"(toy limit {MISMATCH_EXCESS_LIMIT:.0f})"),
    ]
    reasons = [text for _, ok, text in criteria if not ok]
    return {"state": READ_QC_ADMISSIBLE if not reasons else READ_QC_FAILED,
            "basis": "derived from per-read records",
            "criteria": {name: ok for name, ok, _ in criteria},
            "reasons": reasons, "metrics": m}


def validity(obs_id, classes, zygosity, reads):
    if obs_id in reads:
        if zygosity != "heterozygous":
            raise InputError(f"{obs_id}: the toy read criteria are defined for heterozygous calls only")
        return read_qc(reads[obs_id])
    call = classes.get("call_record")
    if not call or call[0]["status"] != "CALL_RECORD_ACCEPTABLE":
        raise InputError(f"{obs_id}: no read records and no acceptable call record")
    return {"state": CALL_RECORD_ONLY, "basis": "declared call record; no read-level review performed",
            "criteria": {}, "reasons": [], "metrics": {}}


def frequency_state(classes, obs_id):
    rec = classes.get("frequency")
    if not rec:
        return None
    text = rec[0]["value"].strip()
    if text in ("", "NA"):
        return {"state": "UNAVAILABLE", "value": None}
    x = parse_fraction(text, f"{obs_id} frequency")
    return {"state": "OBSERVED_RARE" if x < RARITY_THRESHOLD else "OBSERVED_COMMON", "value": text}


def prediction_state(classes, obs_id, consequences):
    rec = classes.get("prediction")
    if not rec:
        missense = any(c["type"] == "missense" for c in consequences)
        return {"state": "NOT_SCORED" if missense else "NOT_APPLICABLE", "score": None}
    score = parse_fraction(rec[0]["score"], f"{obs_id} prediction score")
    band = "STRONG" if score >= STRONG_PREDICTION else "NOT_STRONG"
    return {"state": band, "score": rec[0]["score"]}


def check_class(text, where):
    if text not in ASSERTION_CLASSES:
        raise InputError(f"{where}: unknown assertion classification {text!r}")
    return text


def assertion_state(classes, obs_id, allele_key):
    join = classes.get("assertion_join")
    status = join[0]["status"] if join else "NOT_QUERIED"
    if status not in JOIN_STATUSES:
        raise InputError(f"{obs_id}: unknown join status {status!r}")
    join_class = join[0].get("classification", "") if join else ""
    if status == "MATCHED":
        check_class(join_class, f"{obs_id} join")
    elif join_class:
        raise InputError(f"{obs_id}: classification given for join status {status}")
    lookups, exact = [], []
    for rec in classes.get("assertion_lookup", []):
        cls = check_class(rec["classification"], f"{obs_id} lookup")
        same = rec["allele_key"] == allele_key          # exact allele only; same position is not enough
        lookups.append({"allele_key": rec["allele_key"], "classification": cls, "exact_allele": same})
        if same:
            exact.append(cls)
    if status == "MATCHED":
        exact.append(join_class)
    return {"join": status, "join_classification": join_class or None, "lookups": lookups,
            "exact_classes": sorted(set(exact))}


def check_observation(obs_id, classes):
    if "observation" not in classes:
        raise InputError(f"{obs_id}: no observation record")
    o = classes["observation"][0]
    layers = tuple(x for x in o["layers"].split(",") if x)
    if not layers or any(x not in LAYERS for x in layers) or len(set(layers)) != len(layers):
        raise InputError(f"{obs_id}: bad layers {o['layers']!r}")
    if o["zygosity"] not in ("heterozygous", "homozygous"):
        raise InputError(f"{obs_id}: bad zygosity {o['zygosity']!r}")
    links = {"rare_variant": ("consequence", "frequency"), "pgx": ("pgx",), "common_variant": ("association",)}
    for layer, needed in links.items():
        for cls in needed:
            if (layer in layers) != (cls in classes):
                raise InputError(f"{obs_id}: {cls} record and {layer} layer membership disagree")
    for c in classes.get("consequence", []):
        if c["severity"] not in ("HIGH", "MODERATE", "LOW") or c["transcript_role"] not in ("principal", "non_principal") \
                or c["type"] not in ("missense", "truncating", "intronic"):
            raise InputError(f"{obs_id}: bad consequence record {c}")
    for p in classes.get("pgx", []):
        if p["allele_function"] not in ("no_function", "decreased_function", "normal_function"):
            raise InputError(f"{obs_id}: bad allele function {p['allele_function']!r}")
        if p["gene_endpoint"] != "UNRESOLVED":
            raise InputError(f"{obs_id}: this demonstration records only unresolved gene endpoints")
    for a in classes.get("association", []):
        if a["effect_allele_carried"] != "yes":
            raise InputError(f"{obs_id}: effect-allele carriage is supplied as 'yes'; determining it is "
                             "harmonization, which this demonstration does not do")
        try:
            float(a["effect"])
        except ValueError:
            raise InputError(f"{obs_id}: association effect is not a number: {a['effect']!r}")
    return o, layers


# ---------------------------------------------------------------------------------------------
# Interpretation, one layer at a time
# ---------------------------------------------------------------------------------------------

def rare_variant_facts(consequences, freq, assertion):
    """Each rare-variant dimension stated on its own, before any synthesis."""
    high = [c for c in consequences if c["severity"] == "HIGH"]
    principal = [f"{c['type']} {c['severity']}" for c in consequences if c["transcript_role"] == "principal"]
    exact = set(assertion["exact_classes"])
    return {
        "high_any": bool(high),
        "high_non_principal_only": bool(high) and all(c["transcript_role"] == "non_principal" for c in high),
        "high_on_principal": any(c["transcript_role"] == "principal" for c in high),
        "principal": ", ".join(principal) or "none annotated",
        "frequency": freq["state"],
        "screened_in": bool(high) or freq["state"] in ("OBSERVED_RARE", "UNAVAILABLE"),
        "pathogenic": bool(exact & {"pathogenic", "likely_pathogenic"}),
        "conflicting": "conflicting_pathogenicity_classifications" in exact,
        "uncertain": "uncertain_significance" in exact,
        "benign_only": bool(exact) and exact <= {"benign", "likely_benign"},
        "join": assertion["join"],
    }


def rare_variant_state(consequences, freq, assertion):
    """Rare-variant (disease-layer) state from rare-variant dimensions only: consequence, frequency and
    clinical assertion. Pharmacogenomic records and the predictor are not inputs.

    The dimensions are stated first (rare_variant_facts) and then combined conservatively. An exact
    assertion is never discarded because consequence or frequency points another way: a pathogenic,
    likely pathogenic or conflicting assertion always leads to review, and an uncertain one stays uncertain.
    Evidence that points the other way is kept in the reasons, not used to override the assertion.
    Returns (state, reasons, screened_in), where screened_in is the consequence-and-frequency screen alone."""
    f = rare_variant_facts(consequences, freq, assertion)
    context = []
    if f["high_non_principal_only"]:
        context.append("context kept: the HIGH consequence is confined to a non-principal transcript "
                       f"(principal transcript: {f['principal']})")
    if f["frequency"] == "OBSERVED_COMMON":
        context.append("context kept: population frequency is observed-common")
    if not f["screened_in"]:
        context.append("context kept: the consequence and frequency screen alone would not have queued it")

    if f["pathogenic"]:
        reasons = ["exact-allele pathogenic or likely pathogenic assertion: an assertion is not a diagnosis; "
                   "mechanism, inheritance and zygosity still require review"]
        if f["conflicting"]:
            reasons.append("conflicting classifications also recorded")
        return REVIEW_REQUIRED, reasons + context, f["screened_in"]
    if f["conflicting"]:
        return REVIEW_REQUIRED, ["conflicting classifications preserved, not resolved by this demonstration"] + context, \
            f["screened_in"]
    if f["uncertain"]:
        return VUS_RETAINED, ["exact-allele assertion of uncertain significance; kept uncertain"] + context, \
            f["screened_in"]
    if f["benign_only"]:
        discordant = []
        if f["high_on_principal"]:
            discordant.append("discordant context kept: HIGH consequence on the principal transcript")
        return NOT_ESTABLISHED, ["exact-allele benign or likely benign assertion"] + discordant, f["screened_in"]
    # No exact classification: the consequence and frequency screen decides whether review is needed.
    if not f["screened_in"]:
        return NOT_ESTABLISHED, ["not queued for review: observed common and no HIGH consequence"], False
    if f["high_non_principal_only"]:
        return NOT_ESTABLISHED, ["HIGH consequence on a non-principal transcript only; principal transcript: "
                                 + f["principal"]], True
    reasons = []
    if f["frequency"] == "UNAVAILABLE":
        reasons.append("frequency unavailable: not evidence of rarity")
    if f["join"] in ("BLANK", "NOT_QUERIED", "LOOKUP_ERROR"):
        reasons.append(f"assertion join {f['join']}: a lookup outcome, not evidence of absence")
    reasons.append("no exact-allele classification in the recorded lookups")
    return REVIEW_REQUIRED, reasons, True


def evaluate(evidence_rows=None, read_rows=None):
    evidence_rows, read_rows = load(evidence_rows, read_rows)
    classes_by_obs = collect(evidence_rows)
    reads = read_records(read_rows, classes_by_obs)
    report = {"observations": {}, "parameters": {
        "het_window": HET_WINDOW, "bq_deficit_limit": BQ_DEFICIT_LIMIT,
        "mismatch_excess_limit": MISMATCH_EXCESS_LIMIT, "rarity_threshold": RARITY_THRESHOLD,
        "strong_prediction": STRONG_PREDICTION}}
    for obs_id in sorted(classes_by_obs):
        classes = classes_by_obs[obs_id]
        o, layers = check_observation(obs_id, classes)
        consequences = sorted(classes.get("consequence", []), key=lambda c: (c["transcript_role"] != "principal",
                                                                             c["type"], c["severity"]))
        v = validity(obs_id, classes, o["zygosity"], reads)
        dims = {
            "consequence": consequences,
            "frequency": frequency_state(classes, obs_id),
            "prediction": prediction_state(classes, obs_id, consequences) if "rare_variant" in layers else None,
            "assertion": assertion_state(classes, obs_id, o["allele_key"]) if "rare_variant" in layers else None,
            "pgx": classes.get("pgx", [None])[0],
            "association": sorted(classes.get("association", []), key=lambda a: (a["trait"], a["block"], a["effect"])),
        }
        interp = {}
        queued = None
        for layer in layers:
            if v["state"] == READ_QC_FAILED:
                interp[layer] = (NOT_INTERPRETED, ["genotype not technically admissible",
                                                   "no evidence class (prediction, frequency, assertion) is used "
                                                   "to interpret this observation",
                                                   "not a reference call: the observation is unresolved, not absent"])
            elif layer == "rare_variant":
                state, reasons, queued = rare_variant_state(consequences, dims["frequency"], dims["assertion"])
                interp[layer] = (state, reasons)
            elif layer == "pgx":
                p = dims["pgx"]
                interp[layer] = (PGX_UNRESOLVED, [f"allele function {p['allele_function']}: drug-response "
                                                  "evidence, not disease evidence",
                                                  "gene-level endpoint unresolved: one allele does not establish "
                                                  "a diplotype or phenotype"])
            else:
                traits = ", ".join(sorted({a["trait"] for a in dims["association"]}))
                interp[layer] = (ASSOCIATION_ONLY, [f"population-level association with {traits}",
                                                    "does not establish causality, a causal gene or individual risk"])
        report["observations"][obs_id] = {
            "gene": o["gene"], "allele_key": o["allele_key"], "zygosity": o["zygosity"], "layers": layers,
            "validity": v, "queued": queued, "dimensions": dims, "interpretations": interp}
    report["rare_variant_summary"] = rare_summary(report["observations"])
    report["signals"] = signals(report["observations"])
    report["observation_count"] = len(report["observations"])
    return report


def rare_summary(observations):
    rare = {k: v for k, v in observations.items() if "rare_variant" in v["layers"]}
    by_state = {}
    for k, v in rare.items():
        by_state.setdefault(v["interpretations"]["rare_variant"][0], []).append(k)
    pending = by_state.get(REVIEW_REQUIRED, [])
    return {
        "observations": sorted(rare),
        "genes": sorted({v["gene"] for v in rare.values()}),
        "read_reviewed": sorted(k for k, v in rare.items() if v["validity"]["state"] != CALL_RECORD_ONLY),
        "queued": sorted(k for k, v in rare.items() if v["queued"]),
        "not_queue_evaluated": sorted(k for k, v in rare.items() if v["queued"] is None),
        "review_on_assertion_only": sorted(k for k, v in rare.items() if v["queued"] is False
                                           and v["interpretations"]["rare_variant"][0] in (REVIEW_REQUIRED, VUS_RETAINED)),
        "by_state": {s: sorted(ids) for s, ids in sorted(by_state.items())},
        "exclusions": list(EXCLUSIONS),
        "status": "SCOPED_NEGATIVE" if not pending else "SCOPED_NEGATIVE_PENDING_REVIEW",
        "pending": sorted(pending),
    }


def signals(observations):
    """Group supplied association records by (trait, supplied block label). A block counts once;
    its member records are listed with their effects as supplied and are never summed."""
    groups = {}
    for obs_id, v in observations.items():
        if v["validity"]["state"] == READ_QC_FAILED:
            continue
        for a in v["dimensions"]["association"]:
            groups.setdefault((a["trait"], a["block"]), set()).add((obs_id, a["effect"]))
    return [{"trait": t, "block": b, "members": sorted(m)} for (t, b), m in sorted(groups.items())]


# ---------------------------------------------------------------------------------------------
# Report
# ---------------------------------------------------------------------------------------------

def render(report):
    p = report["parameters"]
    obs = report["observations"]
    out = ["CASE D: EVIDENCE CLASSES ARE NOT INTERCHANGEABLE (synthetic demonstration)", ""]
    out += ["[1] Toy validity criteria (demonstration parameters, not clinical or historical thresholds)",
            f"  ALT fraction within {p['het_window'][0]:.2f} to {p['het_window'][1]:.2f}",
            f"  mean ALT base quality no more than {p['bq_deficit_limit']:.0f} below mean REF",
            f"  mean ALT mismatches elsewhere in the read no more than {p['mismatch_excess_limit']:.0f} above mean REF",
            "  mapping quality is reported, never used to pass a criterion", ""]
    out += ["[2] Read-level validity, derived from per-read records",
            "  obs  reads  ALT  fraction  base quality  mismatches   MAPQ    state",
            "                             REF / ALT     REF / ALT    REF/ALT"]
    for k, v in obs.items():
        if v["validity"]["basis"].startswith("derived"):
            m = v["validity"]["metrics"]
            out.append(f"  {k:<4} {m['reads']:>5}  {m['alt']:>3}  {m['alt_fraction']:>8.2f}  "
                       f"{m['bq_ref']:>5.1f} / {m['bq_alt']:<5.1f} {m['mm_ref']:>4.2f} / {m['mm_alt']:<4.2f}  "
                       f"{m['mapq_ref']:.0f}/{m['mapq_alt']:.0f}  {v['validity']['state']}")
            for r in v["validity"]["reasons"]:
                out.append(f"       failed: {r}")
    others = [k for k, v in obs.items() if v["validity"]["state"] == CALL_RECORD_ONLY]
    out += ["", f"  {', '.join(others)}: {CALL_RECORD_ONLY}",
            "    (declared call record only; no read-level review; not equivalent to READ_QC_ADMISSIBLE)", ""]
    out.append("[3] Observations: each evidence class in its own dimension")
    for k, v in obs.items():
        out.append(f"  {k}  {v['gene']}  {v['allele_key']}  {v['zygosity']}  layers: {', '.join(v['layers'])}")
        out.append(f"    validity      {v['validity']['state']}")
        d = v["dimensions"]
        for c in d["consequence"]:
            out.append(f"    consequence   {c['type']} {c['severity']} ({c['transcript_role'].replace('_', '-')} transcript)")
        if d["frequency"]:
            f = d["frequency"]
            shown = f"{f['value']}; " if f["value"] is not None else ""
            out.append(f"    frequency     {f['state']} ({shown}demonstration threshold {p['rarity_threshold']})")
        if d["prediction"]:
            pr = d["prediction"]
            shown = f" {pr['score']}" if pr["score"] is not None else ""
            out.append(f"    prediction    {pr['state']}{shown} (mock missense predictor; supporting only, never sets a state)")
        if d["assertion"]:
            a = d["assertion"]
            join = a["join"] + (f" {a['join_classification']}" if a["join_classification"] else "")
            out.append(f"    assertion     automated join {join}")
            for lk in a["lookups"]:
                tag = "exact allele" if lk["exact_allele"] else "different allele, not a match"
                out.append(f"                  lookup {lk['allele_key']} {lk['classification']} ({tag})")
        if d["pgx"]:
            out.append(f"    pgx           allele function {d['pgx']['allele_function']}; gene endpoint {d['pgx']['gene_endpoint']}")
        for a in d["association"]:
            out.append(f"    association   {a['trait']} {a['block']} effect {a['effect']} (effect allele carried, as supplied)")
        for layer, (state, reasons) in v["interpretations"].items():
            out.append(f"    -> {layer}: {state}")
            for r in reasons:
                out.append(f"         {r}")
    s = report["rare_variant_summary"]
    out += ["", "[4] Rare-variant layer summary",
            f"  scope: observations {', '.join(s['observations'])}",
            f"         synthetic genes {', '.join(s['genes'])}",
            f"         called coding variants with consequence annotation; demonstration rarity threshold {p['rarity_threshold']}",
            f"  review coverage: queued by consequence or frequency {', '.join(s['queued']) or 'none'}; reviewed on an "
            f"exact assertion only {', '.join(s['review_on_assertion_only']) or 'none'}",
            f"                   not queue-evaluated {', '.join(s['not_queue_evaluated']) or 'none'} (validity failed)",
            f"                   read-reviewed {', '.join(s['read_reviewed']) or 'none'}; others call-record level only"]
    for state, ids in s["by_state"].items():
        out.append(f"  {state}: {', '.join(ids)}")
    out.append(f"  not assessed: {', '.join(s['exclusions'])}")
    if s["status"] == "SCOPED_NEGATIVE":
        out.append("  status: SCOPED_NEGATIVE. No observation is established as an explanation within this scope.")
    else:
        out.append(f"  status: {s['status']}. No observation is established as an explanation, but a scoped")
        out.append(f"          negative is not yet supported: {', '.join(s['pending'])} still require review.")
    out += ["", "[5] Common-variant signals (block labels supplied as input)"]
    for g in report["signals"]:
        members = "; ".join(f"{o} effect {e}" for o, e in g["members"])
        out.append(f"  {g['trait']} {g['block']}: one signal; records {members}; effects listed, not summed")
    multi = [k for k, v in obs.items() if len(v["layers"]) > 1]
    out += ["", "[6] Synthesis",
            f"  underlying observations: {report['observation_count']}"]
    for k in multi:
        out.append(f"  {k}: one observation, {len(obs[k]['layers'])} interpretations ({', '.join(obs[k]['layers'])})")
    out += ["  no field combines evidence classes; no score, burden, sign count or overall verdict", "",
            "Invariant: an observation is interpreted only within its own evidence class, and not at all once its",
            "genotype has failed technical validation; no class is converted into another, one observation counts",
            "once across layers, and nothing is summed into an aggregate."]
    return "\n".join(out) + "\n"


def main():
    try:
        sys.stdout.write(render(evaluate()))
    except InputError as e:
        sys.stderr.write(f"input error: {e}\n")
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
