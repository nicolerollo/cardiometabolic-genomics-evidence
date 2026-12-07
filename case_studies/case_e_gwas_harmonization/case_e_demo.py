"""Case E: harmonizing association evidence with a genotype.

A synthetic, standard-library-only demonstration. Association records from two sources with different
column meanings are aligned to one effect allele per exact allele identity. Only then is a genotype
counted, as copies of that allele. Study-side steps never receive a genotype.

It does not normalize or lift over alleles, infer strand, handle multiallelic dosage, compute linkage,
combine effects or produce a score. Every identifier, allele, genotype, trait and value is invented.
"""
import csv
import re
import sys
from decimal import Decimal
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXTURES = HERE / "fixtures"

SUPPORTED_MEASURE = "SIGNED_ADDITIVE"      # signed additive effect per copy of the effect allele
SUPPORT_ONLY = "SUPPORT_ONLY"              # evidence of association with no direction
SUPPORTED_CONVENTION = "POSITIVE_HIGHER"   # a positive value means a higher trait value
DIRECTIONAL = ("POSITIVE", "NEGATIVE")
ORIGINS = ("BIALLELIC_SITE", "MULTIALLELIC_SITE")
TERMINAL_STATES = ("HARMONIZED_ASSOCIATION", "NO_CALL", "UNRESOLVED_ALLELE_MAPPING", "OUT_OF_SCOPE")

TAIL = ["measure", "value", "trait", "population_layer", "signal_label", "equivalence_key"]
HEAD = ["observation_id", "marker_id", "build", "contig", "pos"]
# Each source declares which schema it uses. The same word can mean different things: in PAIR_PLUS_EA,
# "ref" and "alt" are only the two listed alleles, and "ea" names the effect allele. "ref" is not the
# genome reference.
SCHEMAS = {"PAIR_PLUS_EA": HEAD + ["ref", "alt", "ea"] + TAIL,
           "EFFECT_OTHER": HEAD + ["effect_allele", "other_allele"] + TAIL}
SOURCE_COLUMNS = ["source_id", "order", "schema", "strand", "direction_convention", "file"]
INDIVIDUAL_COLUMNS = ["record_id", "marker_id", "build", "contig", "pos", "ref", "alt", "gt", "site_origin"]

ALLELE = re.compile(r"[ACGT]+")
IDENT = re.compile(r"[A-Za-z0-9_]+")
NUMBER = re.compile(r"[+-]?(\d+(\.\d*)?|\.\d+)([eE][+-]?\d{1,3})?", re.ASCII)
GENOTYPE = re.compile(r"(\.|\d+)([/|](\.|\d+))?", re.ASCII)


class InputError(ValueError):
    """An input the demonstration does not accept. The run stops."""


def require(condition, message):
    if not condition:
        raise InputError(message)


def read_table(path, columns):
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    require(bool(rows) and rows[0] == columns, f"{Path(path).name}: header does not match its declared schema")
    require(all(len(r) == len(columns) for r in rows[1:]), f"{Path(path).name}: wrong number of fields")
    return [dict(zip(columns, r)) for r in rows[1:]]


def load(folder=FIXTURES):
    """Read the fixtures. Returns (sources, individual); each source holds its raw rows."""
    folder = Path(folder)
    sources = read_table(folder / "sources.tsv", SOURCE_COLUMNS)
    for source in sources:
        require(source["schema"] in SCHEMAS, f"unknown schema {source['schema']!r}")
        source["rows"] = read_table(folder / source["file"], SCHEMAS[source["schema"]])
    return sources, read_table(folder / "individual.tsv", INDIVIDUAL_COLUMNS)


def locus(record):
    for field in ("build", "contig"):
        require(bool(record[field]), f"missing {field}")
    require(re.fullmatch(r"[1-9][0-9]*", record["pos"]) is not None, f"bad position {record['pos']!r}")
    return record["build"], record["contig"], int(record["pos"])


def check_pair(first, second):
    for allele in (first, second):
        require(ALLELE.fullmatch(allele) is not None, f"invalid allele {allele!r}")
    require(first != second, f"identical alleles {first!r}")


# ------------------------------------------------------------------------------------------------
# Study side. Nothing here receives a genotype.
# ------------------------------------------------------------------------------------------------

def read_observation(raw, source):
    """Interpret one source row according to that source's own schema."""
    if source["schema"] == "PAIR_PLUS_EA":
        check_pair(raw["ref"], raw["alt"])
        require(raw["ea"] in (raw["ref"], raw["alt"]), f"ea {raw['ea']!r} is not one of the listed alleles")
        effect, other = raw["ea"], raw["alt"] if raw["ea"] == raw["ref"] else raw["ref"]
    else:
        effect, other = raw["effect_allele"], raw["other_allele"]
        check_pair(effect, other)
    require(IDENT.fullmatch(raw["observation_id"]) is not None, "bad observation ID")
    # a label of only whitespace is missing context; a valid label is kept exactly as supplied
    require(bool(raw["trait"].strip()) and bool(raw["population_layer"].strip()),
            f"{raw['observation_id']}: missing study context")
    require(bool(raw["measure"]), f"{raw['observation_id']}: missing effect measure")
    value = raw["value"]
    if value:
        require(NUMBER.fullmatch(value) is not None, f"{raw['observation_id']}: effect is not a finite number")
    require(not (raw["measure"] == SUPPORTED_MEASURE and not value), f"{raw['observation_id']}: signed effect is blank")
    require(not (raw["measure"] == SUPPORT_ONLY and value), f"{raw['observation_id']}: support-only record has a value")
    build, contig, pos = locus(raw)
    return {"observation_id": raw["observation_id"], "source_id": source["source_id"],
            "marker_id": raw["marker_id"], "identity": (build, contig, pos, tuple(sorted((effect, other)))),
            "reported_effect_allele": effect, "reported_other_allele": other, "reported_value": value,
            "measure": raw["measure"], "direction_convention": source["direction_convention"],
            "trait": raw["trait"], "population_layer": raw["population_layer"],
            "signal_label": raw["signal_label"], "equivalence_key": raw["equivalence_key"]}


def direction_of(observation):
    """Return (direction_state, aligned_value). A measured zero is not the same as no direction."""
    if observation["measure"] == SUPPORT_ONLY:
        return "SUPPORT_ONLY", None
    if observation["measure"] != SUPPORTED_MEASURE:
        return "UNSUPPORTED_MEASURE", None
    if observation["direction_convention"] != SUPPORTED_CONVENTION:
        return "UNSUPPORTED_CONVENTION", None
    value = Decimal(observation["reported_value"])
    if value == 0:
        return "ZERO_EFFECT", Decimal(0)
    if observation["aligned_effect_allele"] != observation["reported_effect_allele"]:
        value = value.copy_negate()      # the allele the number refers to changed, so the sign changes
    return ("POSITIVE" if value > 0 else "NEGATIVE"), value


def harmonize_study(sources):
    """Align every observation of one exact allele identity to one effect allele.

    The anchor is the observation with the lowest ID in the first-ordered source that has the identity.
    IDs are compared as text by code point. Row order and genotypes play no part.
    """
    rank, observations, seen = {}, [], set()
    for source in sources:
        require(source["strand"] == "plus", f"{source['source_id']}: strand is not declared plus")
        require(re.fullmatch(r"[0-9]+", source["order"]) is not None, "source order must be an integer")
        require(source["source_id"] not in rank and int(source["order"]) not in rank.values(),
                "source IDs and orders must be unique")
        rank[source["source_id"]] = int(source["order"])
        for raw in source["rows"]:
            observation = read_observation(raw, source)
            require(observation["observation_id"] not in seen, f"duplicate observation ID {observation['observation_id']}")
            seen.add(observation["observation_id"])
            observations.append(observation)
    anchors = {}
    for observation in sorted(observations, key=lambda o: (rank[o["source_id"]], o["observation_id"])):
        anchors.setdefault(observation["identity"], observation)
    for observation in observations:
        anchor = anchors[observation["identity"]]
        observation["anchor_id"] = anchor["observation_id"]
        observation["aligned_effect_allele"] = anchor["reported_effect_allele"]
        observation["direction_state"], observation["aligned_value"] = direction_of(observation)
    return sorted(observations, key=lambda o: o["observation_id"])


def compare_layers(study):
    """Compare effect direction between population layers, for pairs sharing one exact allele identity."""
    comparisons = []
    for i, first in enumerate(study):
        for second in study[i + 1:]:
            if first["identity"] != second["identity"]:
                continue
            reasons = []
            if first["population_layer"] == second["population_layer"]:
                reasons.append("SAME_POPULATION_LAYER")
            if first["aligned_effect_allele"] != second["aligned_effect_allele"]:
                reasons.append("DIFFERENT_ALIGNED_ALLELE")
            if first["trait"] != second["trait"]:
                reasons.append("DIFFERENT_TRAIT")
            if first["direction_convention"] != second["direction_convention"]:
                reasons.append("DIFFERENT_DIRECTION_CONVENTION")
            for item in (first, second):
                if item["direction_state"] not in DIRECTIONAL:
                    reasons.append(f"{item['observation_id']}:{item['direction_state']}")
            if reasons:
                result = "NOT_ASSESSABLE"
            else:
                result = "CONCORDANT" if first["direction_state"] == second["direction_state"] else "DISCORDANT"
            comparisons.append({"first": first["observation_id"], "second": second["observation_id"],
                                "result": result, "reasons": reasons})
    return comparisons


# ------------------------------------------------------------------------------------------------
# Individual side
# ------------------------------------------------------------------------------------------------

def read_genotype(raw):
    """One individual record. REF and ALT are ordered: genotype index 0 is REF and 1 is ALT."""
    require(raw["site_origin"] in ORIGINS, f"{raw['record_id']}: site origin must be declared")
    alts = raw["alt"].split(",")
    for alt in alts:
        check_pair(raw["ref"], alt)
    require(len(set(alts)) == len(alts), f"{raw['record_id']}: repeated ALT")
    require(len(alts) == 1 or raw["site_origin"] == "MULTIALLELIC_SITE",
            f"{raw['record_id']}: several ALTs declared as a biallelic site")
    require(GENOTYPE.fullmatch(raw["gt"]) is not None, f"{raw['record_id']}: malformed genotype {raw['gt']!r}")
    fields = re.split(r"[/|]", raw["gt"])
    require(all(f == "." or int(f) <= len(alts) for f in fields), f"{raw['record_id']}: allele index out of range")
    return {"record_id": raw["record_id"], "marker_id": raw["marker_id"], "locus": locus(raw),
            "ref": raw["ref"], "alts": alts, "origin": raw["site_origin"],
            "called": None if "." in fields else [int(f) for f in fields]}


def index_individual(rows):
    sites, ids, keys = {}, set(), set()
    for raw in rows:
        record = read_genotype(raw)
        key = (record["locus"], frozenset([record["ref"], *record["alts"]]))
        require(record["record_id"] not in ids, f"duplicate record ID {record['record_id']}")
        require(key not in keys, f"{record['record_id']}: two genotype records share one lookup key")
        ids.add(record["record_id"])
        keys.add(key)
        sites.setdefault(record["locus"], []).append(record)
    return sites


def join_one(observation, sites):
    """Individual-side facts for one observation. Study facts are copied, never changed."""
    row = dict(observation)
    row.update(record_id=None, genotype_state="NO_RECORD", called_ploidy=None, mapping_state="UNRESOLVED",
               mapping_reason="NO_INDIVIDUAL_RECORD", effect_orientation="UNRESOLVED",
               effect_allele_index=None, effect_allele_dosage=None, terminal_state="UNRESOLVED_ALLELE_MAPPING")
    build, contig, pos, pair = observation["identity"]
    records = sites.get((build, contig, pos), [])       # the marker ID is never used to match
    if not records:
        return row
    if len(records) > 1 or records[0]["origin"] == "MULTIALLELIC_SITE":
        row.update(record_id=",".join(sorted(r["record_id"] for r in records)), genotype_state="OUT_OF_SCOPE",
                   mapping_state="NOT_ATTEMPTED", mapping_reason="MULTIALLELIC_SITE", terminal_state="OUT_OF_SCOPE")
        return row
    record = records[0]
    called = record["called"]
    row.update(record_id=record["record_id"], genotype_state="NO_CALL" if called is None else "CALLED",
               called_ploidy=None if called is None else len(called))
    alleles = [record["ref"], record["alts"][0]]
    if set(alleles) != set(pair):
        row["mapping_reason"] = "ALLELE_PAIR_MISMATCH"
        return row
    index = alleles.index(observation["aligned_effect_allele"])
    row.update(mapping_state="MAPPED", mapping_reason=None, effect_allele_index=index,
               effect_orientation="EFFECT_IS_REF" if index == 0 else "EFFECT_IS_ALT",
               terminal_state="NO_CALL" if called is None else "HARMONIZED_ASSOCIATION")
    if called is not None:
        row["effect_allele_dosage"] = sum(1 for allele_index in called if allele_index == index)
    return row


def check_row(row, sites):
    """Reject a row whose aligned allele, aligned value, genotype index, ploidy and dosage disagree."""
    flipped = row["aligned_effect_allele"] != row["reported_effect_allele"]
    require(row["aligned_effect_allele"] in (row["reported_effect_allele"], row["reported_other_allele"]),
            "aligned allele is not one of the reported alleles")
    if row["direction_state"] in DIRECTIONAL:
        reported = Decimal(row["reported_value"])
        expected = reported.copy_negate() if flipped else reported
        require(row["aligned_value"] == expected, "aligned value does not match the allele")
        require((row["direction_state"] == "POSITIVE") == (expected > 0), "direction does not match the value")
    else:
        require(row["aligned_value"] is None or row["aligned_value"] == 0, "a value without a direction")
    # Ploidy and dosage are checked for every row, mapped or not.
    records = sites.get(row["identity"][:3], [])
    in_scope = len(records) == 1 and records[0]["origin"] != "MULTIALLELIC_SITE"
    call = records[0]["called"] if in_scope else None
    require(row["called_ploidy"] == (None if call is None else len(call)), "recorded ploidy does not match the call")
    dosage, ploidy = row["effect_allele_dosage"], row["called_ploidy"]
    if dosage is not None:
        require(ploidy is not None and 0 <= dosage <= ploidy, "dosage is outside 0 to called ploidy")
    if row["mapping_state"] != "MAPPED":
        require(row["effect_allele_dosage"] is None, "dosage without a mapped allele")
        return
    record = sites[row["identity"][:3]][0]
    alleles = [record["ref"], record["alts"][0]]
    require(alleles[row["effect_allele_index"]] == row["aligned_effect_allele"], "index does not name the aligned allele")
    require(row["effect_orientation"] == ("EFFECT_IS_REF" if row["effect_allele_index"] == 0 else "EFFECT_IS_ALT"),
            "orientation does not match the index")
    if record["called"] is None:
        require(row["effect_allele_dosage"] is None, "dosage for a no-call")
    else:
        copies = [alleles[i] for i in record["called"]].count(row["aligned_effect_allele"])
        require(row["effect_allele_dosage"] == copies, "dosage does not count the aligned allele")


def evaluate(sources=None, individual=None):
    if sources is None or individual is None:
        loaded = load()
        sources = loaded[0] if sources is None else sources
        individual = loaded[1] if individual is None else individual
    study = harmonize_study(sources)
    comparisons = compare_layers(study)
    sites = index_individual(individual)
    rows = [join_one(observation, sites) for observation in study]
    for row in rows:
        check_row(row, sites)
    return {"observations": rows, "comparisons": comparisons}


# ------------------------------------------------------------------------------------------------
# Shortcuts, shown only for contrast
# ------------------------------------------------------------------------------------------------

def alt_only_carrier_label(effect_allele, alt):
    """Reconstruction of an early rule applied to a carried ALT: a carrier only if effect == ALT."""
    return "CARRIES_EFFECT_ALLELE" if effect_allele == alt else "CARRIES_OTHER_ALLELE"


# ------------------------------------------------------------------------------------------------
# Report
# ------------------------------------------------------------------------------------------------

def show(value):
    if value is None or value == "":
        return "-"
    if isinstance(value, Decimal):
        return "0" if value == 0 else f"{value:+f}"
    return str(value)


def identity_text(identity):
    build, contig, pos, pair = identity
    return f"{build} {contig}:{pos} {{{','.join(pair)}}}"


def report(result, sources, individual):
    rows = result["observations"]
    out = ["CASE E: ASSOCIATION HARMONIZATION (synthetic data)", "", "[1] Sources and what their columns mean"]
    for source in sorted(sources, key=lambda s: int(s["order"])):
        meaning = ("ref, alt = the two listed alleles (ref is NOT the genome reference); ea = effect allele"
                   if source["schema"] == "PAIR_PLUS_EA" else "effect_allele, other_allele")
        out.append(f"  {source['source_id']}  order {source['order']}  strand {source['strand']}  {meaning}")
    out += ["", "[2] Study side: one aligned effect allele per exact allele identity (no genotype used)"]
    for r in rows:
        out.append(f"  {r['observation_id']}  {identity_text(r['identity'])}  {r['trait']} {r['population_layer']} "
                   f"{r['signal_label']}")
        out.append(f"          reported {r['reported_effect_allele']} {show(r['reported_value'])}  ->  aligned "
                   f"{r['aligned_effect_allele']} {show(r['aligned_value'])}  {r['direction_state']} "
                   f"(anchor {r['anchor_id']})")
    out += ["", "[3] Direction between population layers (study side only)"]
    for c in result["comparisons"]:
        extra = f"  {'; '.join(c['reasons'])}" if c["reasons"] else ""
        out.append(f"  {c['first']} vs {c['second']}  {c['result']}{extra}")
    out += ["", "[4] Individual side: copies of the aligned effect allele"]
    raw = {r["record_id"]: r for r in individual}
    for r in rows:
        genotype = raw.get(r["record_id"])
        shown = f"{r['record_id']} REF={genotype['ref']} ALT={genotype['alt']} GT={genotype['gt']}" if genotype else "-"
        out.append(f"  {r['observation_id']}  {shown}")
        out.append(f"          genotype {r['genotype_state']}  ploidy {show(r['called_ploidy'])}  mapping "
                   f"{r['mapping_state']}{' (' + r['mapping_reason'] + ')' if r['mapping_reason'] else ''}")
        out.append(f"          {r['effect_orientation']}  dosage {show(r['effect_allele_dosage'])}  "
                   f"-> {r['terminal_state']}")
    out += ["", "[5] What a shortcut would have said"]
    by_id = {r["observation_id"]: r for r in rows}
    s1, s2, s3 = by_id["OBS_11"], by_id["OBS_12"], by_id["OBS_13"]
    out.append(f"  S1  'carrier only if effect == ALT': "
               f"{alt_only_carrier_label(s1['aligned_effect_allele'], raw['S1']['alt'])}; "
               f"effect-allele dosage: {show(s1['effect_allele_dosage'])}")
    out.append(f"  S2  counting ALT copies: {raw['S2']['gt'].count('1')}; "
               f"effect-allele dosage: {show(s2['effect_allele_dosage'])}")
    same_marker = "same" if raw["S3"]["marker_id"] == s3["marker_id"] else "different"
    out.append(f"  S3  marker ID and position: {same_marker}; allele pair: {s3['mapping_reason']}; "
               f"dosage: {show(s3['effect_allele_dosage'])}")
    out += ["", "No effects are added or counted across rows; no score, causal or individual-risk statement."]
    return "\n".join(out) + "\n"


def main():
    try:
        sources, individual = load()
        sys.stdout.write(report(evaluate(sources, individual), sources, individual))
    except InputError as error:
        print(f"input error: {error}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
