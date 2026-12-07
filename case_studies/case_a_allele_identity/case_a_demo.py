#!/usr/bin/env python3
"""Case A: allele identity during build conversion (synthetic demonstration).

Two invented sites are converted from source build SYN-A (where the reads are)
to target build SYN-B (the build a downstream tool expects). At both sites the
reads support only the source-build REF base. The conversion moves both
coordinates successfully. At one site it also reports a REF/ALT swap.

Two adjudication functions turn the source-build evidence into a target-build
genotype:

  adjudicate_naive       clean-room reconstruction of the failure class: the
                         swap status is present in the conversion record but
                         is never read, so source-REF support becomes 0/0.
  adjudicate_swap_aware  carries the swap forward as an explicit field and
                         records whether the carried allele is the target-build
                         REF or ALT.

check_allele_identity is the invariant: the bases the target-build genotype
encodes must be the bases observed in the source build.

Scope: one biallelic SNV per site, autosomal and diploid, and only evidence in
which every read supports the source-build REF. Anything else is refused.
Standard library only. Run: python3 case_a_demo.py
"""
import csv
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Tuple

HERE = Path(__file__).resolve().parent
READS_TSV = HERE / "fixtures" / "source_build_reads.tsv"
CONVERSION_VCF = HERE / "fixtures" / "conversion_record.vcf"

MIN_DEPTH = 10  # demonstration threshold, not a recommendation

# Adjudication states, named as in the Stage 02 public methods.
READ_SUPPORTED_REFERENCE = "read-supported reference"
SWAP_RECONSTRUCTED_NON_REFERENCE = "swap-reconstructed non-reference"


class OutOfScope(ValueError):
    """Evidence or a conversion record this demonstration does not adjudicate."""


@dataclass(frozen=True)
class SourceObservation:
    sample_id: str
    site_id: str
    build: str
    contig: str
    pos: int
    ref: str
    alt: str
    ref_reads: int
    alt_reads: int


@dataclass(frozen=True)
class ConversionRecord:
    site_id: str
    contig: str  # target build
    pos: int
    ref: str
    alt: str
    original_contig: str  # source build
    original_pos: int
    original_alleles: Optional[Tuple[str, str]]
    swapped: bool  # SwappedAlleles flag


@dataclass(frozen=True)
class TargetCall:
    sample_id: str
    site_id: str
    contig: str
    pos: int
    ref: str
    alt: str
    gt: str
    state: str
    carried_allele_target_role: Optional[str]  # "REF", "ALT", or None if not recorded


# ---------------------------------------------------------------- loading

def load_observations(path=READS_TSV):
    with open(path, newline="") as f:
        return {
            r["site_id"]: SourceObservation(
                r["sample_id"], r["site_id"], r["build"], r["contig"], int(r["pos"]),
                r["source_ref"], r["source_alt"],
                int(r["source_ref_reads"]), int(r["source_alt_reads"]),
            )
            for r in csv.DictReader(f, delimiter="\t")
        }


def load_conversion(path=CONVERSION_VCF):
    records = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            chrom, pos, vid, ref, alt, _q, _flt, info = line.rstrip("\n").split("\t")
            fields = {}
            for item in info.split(";"):
                key, _, value = item.partition("=")
                fields[key] = value if value else True
            orig = fields.get("OriginalAlleles")
            records[vid] = ConversionRecord(
                site_id=vid, contig=chrom, pos=int(pos), ref=ref, alt=alt,
                original_contig=fields["OriginalContig"],
                original_pos=int(fields["OriginalStart"]),
                original_alleles=tuple(orig.split(",")) if orig else None,
                swapped="SwappedAlleles" in fields,
            )
    return records


# ---------------------------------------------------------------- adjudication

def source_supports_reference(obs):
    """True only for adequate depth with every read on the source-build REF."""
    depth = obs.ref_reads + obs.alt_reads
    if depth < MIN_DEPTH or obs.alt_reads > 0:
        raise OutOfScope(f"{obs.site_id}: evidence other than clean source-REF support is outside Case A")
    return True


def adjudicate_naive(obs, conv):
    """Failure class. The conversion record is used for its coordinate only."""
    source_supports_reference(obs)
    return TargetCall(obs.sample_id, obs.site_id, conv.contig, conv.pos, conv.ref, conv.alt,
                      gt="0/0", state=READ_SUPPORTED_REFERENCE, carried_allele_target_role=None)


def swap_semantics(obs, conv):
    """Validate the conversion record against the source observation; return the swap flag.

    A record whose target alleles differ from the source alleles is accepted only
    if the conversion reported a swap and the alleles are exactly reversed.
    """
    if (conv.original_contig, conv.original_pos) != (obs.contig, obs.pos):
        raise OutOfScope(f"{obs.site_id}: conversion record does not point back to the observed source position")
    source = (obs.ref, obs.alt)
    target = (conv.ref, conv.alt)
    if conv.swapped:
        if conv.original_alleles is not None and conv.original_alleles != source:
            raise OutOfScope(f"{obs.site_id}: OriginalAlleles disagree with the source observation")
        if target != (source[1], source[0]):
            raise OutOfScope(f"{obs.site_id}: SwappedAlleles set but target REF/ALT are not the source REF/ALT reversed")
    elif target != source:
        raise OutOfScope(f"{obs.site_id}: target alleles differ from source alleles and no swap was reported")
    return conv.swapped


def adjudicate_swap_aware(obs, conv):
    """Correction. Allele semantics are carried through the conversion explicitly."""
    source_supports_reference(obs)
    swapped = swap_semantics(obs, conv)
    carried = obs.ref  # the base the reads support, in source-build terms
    role = "REF" if carried == conv.ref else "ALT"
    assert (role == "ALT") == swapped
    if role == "REF":
        gt, state = "0/0", READ_SUPPORTED_REFERENCE
    else:
        gt, state = "1/1", SWAP_RECONSTRUCTED_NON_REFERENCE
    return TargetCall(obs.sample_id, obs.site_id, conv.contig, conv.pos, conv.ref, conv.alt,
                      gt=gt, state=state, carried_allele_target_role=role)


# ---------------------------------------------------------------- invariants

def observed_bases(obs):
    source_supports_reference(obs)
    return (obs.ref, obs.ref)


def encoded_bases(call):
    alleles = (call.ref, call.alt)
    return tuple(alleles[int(i)] for i in call.gt.replace("|", "/").split("/"))


def check_allele_identity(obs, call):
    """Invariant: the target-build genotype encodes the bases observed in the source build."""
    return sorted(encoded_bases(call)) == sorted(observed_bases(obs))


def check_coordinate(conv, call):
    """Coordinate check only: the call sits where the conversion put the site."""
    return (call.contig, call.pos) == (conv.contig, conv.pos)


# ---------------------------------------------------------------- report

def _row(cells, widths):
    return "  ".join(str(c).ljust(w) for c, w in zip(cells, widths)).rstrip()


def render(obs_by_site=None, conv_by_site=None):
    obs_by_site = obs_by_site or load_observations()
    conv_by_site = conv_by_site or load_conversion()
    sites = sorted(obs_by_site)
    sample = obs_by_site[sites[0]].sample_id
    src_build = obs_by_site[sites[0]].build
    out = [
        "CASE A: ALLELE IDENTITY DURING BUILD CONVERSION (synthetic data)",
        f"Sample {sample}. Source build {src_build} holds the reads; target build SYN-B is the tool input.",
        "",
        "[1] Source-build evidence",
    ]
    w = (10, 10, 4, 4, 10, 10, 8)
    out.append(_row(("site", "position", "REF", "ALT", "REF reads", "ALT reads", "carried"), w))
    for s in sites:
        o = obs_by_site[s]
        out.append(_row((s, f"{o.contig}:{o.pos}", o.ref, o.alt, o.ref_reads, o.alt_reads, "/".join(observed_bases(o))), w))

    out += ["", "[2] Conversion record (source -> target)"]
    w = (10, 10, 10, 4, 4, 15)
    out.append(_row(("site", "source", "target", "REF", "ALT", "SwappedAlleles"), w))
    for s in sites:
        c = conv_by_site[s]
        out.append(_row((s, f"{c.original_contig}:{c.original_pos}", f"{c.contig}:{c.pos}", c.ref, c.alt,
                         "yes" if c.swapped else "no"), w))

    results = {}
    for label, fn in (("naive", adjudicate_naive), ("swap-aware", adjudicate_swap_aware)):
        title = "swap status not read" if label == "naive" else "swap status carried forward"
        out += ["", f"[{3 if label == 'naive' else 4}] {label.capitalize()} adjudication ({title})"]
        w = (10, 10, 4, 7, 33, 13, 22)
        out.append(_row(("site", "target", "GT", "encodes", "state", "carried role", "allele identity"), w))
        coord_ok = ident_ok = 0
        for s in sites:
            o, c = obs_by_site[s], conv_by_site[s]
            call = fn(o, c)
            ok = check_allele_identity(o, call)
            coord_ok += check_coordinate(c, call)
            ident_ok += ok
            verdict = "PASS" if ok else f"FAIL carried {'/'.join(observed_bases(o))}"
            out.append(_row((s, f"{call.contig}:{call.pos}", call.gt, "/".join(encoded_bases(call)), call.state,
                             call.carried_allele_target_role or "not recorded", verdict), w))
        results[label] = (coord_ok, ident_ok)

    n = len(sites)
    out += ["", "[5] Summary"]
    for label, (coord_ok, ident_ok) in results.items():
        out.append(f"{label:<11} coordinates at the converted position {coord_ok}/{n}; allele identity preserved {ident_ok}/{n}")
    out.append("Both runs place every site at the same converted coordinate. Only the swap-aware run")
    out.append("writes the allele the reads support. Coordinate identity is not allele identity.")
    return "\n".join(out) + "\n"


if __name__ == "__main__":
    sys.stdout.write(render())
