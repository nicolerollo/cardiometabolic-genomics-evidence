#!/usr/bin/env python3
"""Case B: a site absent from a variants-only VCF is not automatically reference.

A downstream tool requires a fixed set of allele definitions. The sample's
variants-only VCF records only observed non-reference calls, so most required
sites are simply absent. Four rules decide which absent sites may be written
into the tool input as homozygous reference (0/0):

  absent_as_reference   every absent site becomes 0/0
  depth_only            0/0 when usable depth meets the threshold
  first_alt_only        allele-specific evidence, but only the first defined
                        ALT at each site is tested
  allele_specific       allele-specific evidence for every defined ALT, then a
                        site-level gate: 0/0 only if every allele definition at
                        the site was adjudicated exactly once and is
                        read-supported reference

The first three are clean-room reconstructions of shortcuts, not original code.
Read evidence is samtools mpileup output on invented reads
(fixtures/read_evidence.pileup; regenerate with make_read_evidence.sh).

The site gate itself refuses an incomplete or duplicated set of allele
states. The shortcut first_alt_only therefore cannot use it; it uses
gate_examined_states, which only looks at the states it is given.

Two checks over any rule's output:
  check_reference_write     a written 0/0 must have adequate depth and no ALT
                            signal for every defined ALT at the site
  check_allele_conservation every defined allele tested exactly once

Scope: autosomal, diploid; SNV and simple indel definitions only.
Standard library only. Run: python3 case_b_demo.py
"""
import csv
import sys
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIX = HERE / "fixtures"
REQUIRED_TSV = FIX / "required_alleles.tsv"
VARIANTS_VCF = FIX / "variants_only.vcf"
PILEUP = FIX / "read_evidence.pileup"

MIN_DEPTH = 10               # usable reads; demonstration threshold
ALT_SIGNAL_FRACTION = 0.05   # demonstration threshold, not a recommendation

# Adjudication states, named as in the Stage 02 public methods.
READ_SUPPORTED_REFERENCE = "read-supported reference"
LOW_DEPTH_NO_CALL = "low-depth no-call"
ALT_SIGNAL_REVIEW = "ALT-signal review"
COMPLEX_ALLELE_REVIEW = "complex-allele review"
NOT_TESTED = "not tested"
NOT_EXAMINED = "not examined"

REFERENCE_GT, MISSING_GT = "0/0", "."


class OutOfScope(ValueError):
    """Evidence or a definition this demonstration does not adjudicate."""


class IncompleteAdjudication(ValueError):
    """The site gate was given allele states that do not cover every definition exactly once."""


@dataclass(frozen=True)
class AlleleDefinition:
    def_id: str
    site_id: str
    contig: str
    pos: int
    ref: str
    alt: str
    kind: str  # SNV, deletion or insertion


@dataclass
class SitePileup:
    contig: str
    pos: int
    ref_base: str
    depth: int = 0
    bases: Counter = field(default_factory=Counter)   # base observed at this position
    indels: Counter = field(default_factory=Counter)  # ("-", "T") or ("+", "A") starting after this position


@dataclass(frozen=True)
class AlleleEvidence:
    definition: AlleleDefinition
    depth: int
    alt_reads: int

    @property
    def alt_fraction(self):
        return self.alt_reads / self.depth if self.depth else 0.0


@dataclass(frozen=True)
class SiteDecision:
    site_id: str
    gt: str
    states: tuple  # (def_id, state) for every definition at the site
    tested: tuple  # def_ids whose allele-specific evidence was examined


# ---------------------------------------------------------------- loading

def load_definitions(path=REQUIRED_TSV):
    with open(path, newline="") as f:
        return [AlleleDefinition(r["def_id"], r["site_id"], r["contig"], int(r["pos"]), r["ref"], r["alt"], r["kind"])
                for r in csv.DictReader(f, delimiter="\t")]


def by_site(defs):
    sites = {}
    for d in defs:
        sites.setdefault(d.site_id, []).append(d)
    return sites


def load_vcf_positions(path=VARIANTS_VCF):
    with open(path) as f:
        return {(c[0], int(c[1])) for c in (l.split("\t") for l in f if not l.startswith("#"))}


def absent_sites(defs, vcf_positions):
    """Required sites with no record in the variants-only VCF, in definition order."""
    seen, out = set(), []
    for d in defs:
        key = (d.contig, d.pos)
        if key not in vcf_positions and d.site_id not in seen:
            seen.add(d.site_id)
            out.append(d.site_id)
    return out


def parse_pileup_bases(ref_base, bases):
    """Parse one samtools mpileup base column. Returns (depth, base counts, indel counts)."""
    counts, indels, depth, i = Counter(), Counter(), 0, 0
    while i < len(bases):
        c = bases[i]
        if c == "^":          # read start; next character is the mapping quality
            i += 2
            continue
        if c == "$":          # read end
            i += 1
            continue
        if c in "+-":         # indel starting after this position: +2AC, -1T
            j = i + 1
            while bases[j].isdigit():
                j += 1
            n = int(bases[i + 1:j])
            indels[(c, bases[j:j + n].upper())] += 1
            i = j + n
            continue
        if c in ".,":
            base = ref_base.upper()
        elif c in "*#":       # this position is deleted in the read
            base = "*"
        else:
            base = c.upper()
        counts[base] += 1
        depth += 1
        i += 1
    return depth, counts, indels


def load_pileup(path=PILEUP):
    piles = {}
    with open(path) as f:
        for line in f:
            contig, pos, ref_base, depth, bases = line.rstrip("\n").split("\t")[:5]
            p = SitePileup(contig, int(pos), ref_base)
            if int(depth) > 0:
                p.depth, p.bases, p.indels = parse_pileup_bases(ref_base, bases)
                if p.depth != int(depth):
                    raise ValueError(f"{contig}:{pos}: parsed depth {p.depth} != reported {depth}")
            piles[(contig, int(pos))] = p
    return piles


# ---------------------------------------------------------------- evidence

def allele_evidence(d, pile):
    """Reads supporting this exact defined ALT, out of the usable reads at the site."""
    if pile.ref_base.upper() != d.ref[0].upper():
        raise OutOfScope(f"{d.def_id}: definition REF does not match the reference base")
    if d.kind == "SNV":
        alt = pile.bases[d.alt.upper()]
    elif d.kind == "deletion" and d.alt == d.ref[0] and len(d.ref) > 1:
        alt = pile.indels[("-", d.ref[1:].upper())]
    elif d.kind == "insertion" and d.ref == d.alt[0] and len(d.alt) > 1:
        alt = pile.indels[("+", d.alt[1:].upper())]
    else:
        raise OutOfScope(f"{d.def_id}: only SNV and simple anchored indel definitions are in scope")
    return AlleleEvidence(d, pile.depth, alt)


def adjudicate_definition(ev):
    if ev.depth < MIN_DEPTH:
        return LOW_DEPTH_NO_CALL
    if ev.alt_fraction >= ALT_SIGNAL_FRACTION:
        return ALT_SIGNAL_REVIEW if ev.definition.kind == "SNV" else COMPLEX_ALLELE_REVIEW
    return READ_SUPPORTED_REFERENCE


def site_gate(defs, adjudicated):
    """Corrected site-level gate.

    adjudicated: (def_id, state) pairs. Refuses unless they cover every allele
    definition at the site exactly once; then writes reference only if every
    state is read-supported reference.
    """
    defined = Counter(d.def_id for d in defs)
    given = Counter(i for i, _s in adjudicated)
    if given != defined:
        raise IncompleteAdjudication(
            f"{defs[0].site_id}: missing {sorted(defined - given)}, duplicated or unknown {sorted(given - defined)}")
    return REFERENCE_GT if all(s == READ_SUPPORTED_REFERENCE for _i, s in adjudicated) else MISSING_GT


def gate_examined_states(states):
    """Shortcut gate: reference if every state it is given is read-supported reference.

    It cannot tell whether the states cover every allele definition at the site.
    """
    return REFERENCE_GT if states and all(s == READ_SUPPORTED_REFERENCE for s in states) else MISSING_GT


# ---------------------------------------------------------------- rules

def absent_as_reference(defs, pile):
    return SiteDecision(defs[0].site_id, REFERENCE_GT, tuple((d.def_id, NOT_EXAMINED) for d in defs), ())


def depth_only(defs, pile):
    ok = pile.depth >= MIN_DEPTH
    state = f"depth {pile.depth} {'>=' if ok else '<'} {MIN_DEPTH}"
    return SiteDecision(defs[0].site_id, REFERENCE_GT if ok else MISSING_GT,
                        tuple((d.def_id, state) for d in defs), ())


def first_alt_only(defs, pile):
    tested = defs[:1]
    states = [adjudicate_definition(allele_evidence(d, pile)) for d in tested]
    return SiteDecision(defs[0].site_id, gate_examined_states(states),
                        tuple((d.def_id, s) for d, s in zip(tested, states)) +
                        tuple((d.def_id, NOT_TESTED) for d in defs[1:]),
                        tuple(d.def_id for d in tested))


def allele_specific(defs, pile):
    adjudicated = tuple((d.def_id, adjudicate_definition(allele_evidence(d, pile))) for d in defs)
    return SiteDecision(defs[0].site_id, site_gate(defs, adjudicated), adjudicated,
                        tuple(d.def_id for d in defs))


RULES = (
    ("absent_as_reference", absent_as_reference, "every absent site is written as reference"),
    ("depth_only", depth_only, f"reference if usable depth >= {MIN_DEPTH}"),
    ("first_alt_only", first_alt_only, "allele-specific evidence, first defined ALT per site only"),
    ("allele_specific", allele_specific, "every defined ALT tested, then the site-level gate"),
)


# ---------------------------------------------------------------- checks

def check_reference_write(defs, pile, decision):
    """A written 0/0 needs adequate depth and no ALT signal for every defined ALT at the site."""
    if decision.gt != REFERENCE_GT:
        return True
    for d in defs:
        ev = allele_evidence(d, pile)
        if ev.depth < MIN_DEPTH or ev.alt_fraction >= ALT_SIGNAL_FRACTION:
            return False
    return True


def check_allele_conservation(defs_by_site, decisions):
    """Every defined allele at an adjudicated site tested exactly once.

    Returns (defined alleles tested, defined alleles, duplicated or unknown test records).
    """
    defined = {d.def_id for s in decisions for d in defs_by_site[s]}
    tested = Counter(t for dec in decisions.values() for t in dec.tested)
    extra = sum(n - 1 for n in tested.values() if n > 1) + sum(n for t, n in tested.items() if t not in defined)
    return len(set(tested) & defined), len(defined), extra


def run_rule(fn, defs_by_site, piles, sites):
    out = {}
    for s in sites:
        defs = defs_by_site[s]
        out[s] = fn(defs, piles[(defs[0].contig, defs[0].pos)])
    return out


def tool_input(defs_by_site, vcf_positions, decisions):
    """Observed VCF records plus written reference records; everything else stays missing."""
    rows = []
    for s, defs in defs_by_site.items():
        key = (defs[0].contig, defs[0].pos)
        if key in vcf_positions:
            rows.append((s, key, "observed call", "from the variants-only VCF"))
        elif decisions[s].gt == REFERENCE_GT:
            rows.append((s, key, "0/0", "written reference record"))
        else:
            rows.append((s, key, "missing", "left missing"))
    return rows


# ---------------------------------------------------------------- report

def _row(cells, widths):
    return "  ".join(str(c).ljust(w) for c, w in zip(cells, widths)).rstrip()


def render():
    defs = load_definitions()
    defs_by_site = by_site(defs)
    vcf = load_vcf_positions()
    piles = load_pileup()
    sites = absent_sites(defs, vcf)

    out = [
        "CASE B: AN ABSENT SITE IS NOT AUTOMATICALLY REFERENCE (synthetic data)",
        f"Thresholds (demonstration values): usable depth >= {MIN_DEPTH}; ALT signal at ALT fraction >= {ALT_SIGNAL_FRACTION:.2f}.",
        "",
        "[1] Required allele definitions and the variants-only VCF",
    ]
    w = (6, 13, 10, 4, 4, 9, 14)
    out.append(_row(("def", "site", "position", "REF", "ALT", "kind", "in VCF"), w))
    for d in defs:
        out.append(_row((d.def_id, d.site_id, f"{d.contig}:{d.pos}", d.ref, d.alt, d.kind,
                         "yes (observed)" if (d.contig, d.pos) in vcf else "absent"), w))
    out.append(f"Required sites: {len(defs_by_site)}; present in the VCF: {len(defs_by_site) - len(sites)}; absent: {len(sites)}.")

    out += ["", "[2] Read evidence at absent sites (samtools mpileup, MAPQ >= 20, base quality >= 20)"]
    w = (13, 6, 5, 4, 9, 9, 16)
    out.append(_row(("site", "depth", "def", "ALT", "ALT reads", "fraction", "bases observed"), w))
    for s in sites:
        p = piles[(defs_by_site[s][0].contig, defs_by_site[s][0].pos)]
        for k, d in enumerate(defs_by_site[s]):
            ev = allele_evidence(d, p)
            seen = " ".join(f"{b}:{n}" for b, n in sorted(p.bases.items())) or "none"
            out.append(_row((s if k == 0 else "", p.depth if k == 0 else "", d.def_id,
                             d.alt if d.kind == "SNV" else (f"-{d.ref[1:]}" if d.kind == "deletion" else f"+{d.alt[1:]}"), ev.alt_reads,
                             f"{ev.alt_fraction:.3f}", seen if k == 0 else ""), w))

    results = {}
    for n, (name, fn, desc) in enumerate(RULES, 3):
        dec = run_rule(fn, defs_by_site, piles, sites)
        out += ["", f"[{n}] Rule {name}: {desc}"]
        w = (13, 4, 56, 12)
        out.append(_row(("site", "GT", "states", "reference"), w))
        written = unsafe = 0
        for s in sites:
            ds = defs_by_site[s]
            ok = check_reference_write(ds, piles[(ds[0].contig, ds[0].pos)], dec[s])
            written += dec[s].gt == REFERENCE_GT
            unsafe += not ok
            states = "; ".join(f"{i} {st}" for i, st in dec[s].states)
            verdict = "-" if dec[s].gt != REFERENCE_GT else ("supported" if ok else "UNSUPPORTED")
            out.append(_row((s, dec[s].gt, states, verdict), w))
        tested, defined, extra = check_allele_conservation(defs_by_site, dec)
        passed = tested == defined and extra == 0
        out.append(f"Reference records written: {written}; unsupported by the read evidence: {unsafe}; "
                   f"defined ALTs tested: {tested}/{defined}, duplicated: {extra} ({'PASS' if passed else 'FAIL'} allele conservation)")
        results[name] = (written, unsafe, tested, defined, dec)

    final = results["allele_specific"][4]
    out += ["", "[7] Tool input under allele_specific"]
    w = (13, 10, 14, 26)
    out.append(_row(("site", "position", "genotype", "source"), w))
    rows = tool_input(defs_by_site, vcf, final)
    for s, (c, p), gt, src in rows:
        out.append(_row((s, f"{c}:{p}", gt, src), w))
    coords = [k for _s, k, gt, _src in rows if gt != "missing"]
    out.append(f"Duplicate coordinates in tool input: {len(coords) - len(set(coords))}")

    out += ["", "[8] Summary"]
    for name, (written, unsafe, tested, defined, _d) in results.items():
        out.append(f"{name:<20} reference written {written}/{len(sites)}; unsupported {unsafe}; ALTs tested {tested}/{defined}")
    out.append("Absence from a variants-only VCF says only that no variant was called. Depth shows the site")
    out.append("was covered, not which alleles the reads carry. A reference record is written only where")
    out.append("every defined allele at the site has been tested and favors reference; the rest stay missing.")
    return "\n".join(out) + "\n"


def main(argv):
    if argv[1:] == ["--absent-sites"]:
        defs = load_definitions()
        dbs = by_site(defs)
        for s in absent_sites(defs, load_vcf_positions()):
            sys.stdout.write(f"{dbs[s][0].contig}\t{dbs[s][0].pos}\n")
        return 0
    sys.stdout.write(render())
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
