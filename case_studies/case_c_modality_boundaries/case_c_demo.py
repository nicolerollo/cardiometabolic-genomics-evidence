#!/usr/bin/env python3
"""Case C: specialized loci and data-modality boundaries. Synthetic demonstration.

A method that completes is not automatically interpretable. This script reads four synthetic
inputs and contrasts two ways of using them:

  face_value  every completed output is used as reported
  boundary    each output is admitted only if the method's preconditions hold at that locus;
              otherwise the locus ends in an explicit non-genotype state

STRUCT_LOCUS   a structural-locus caller completed, but its model assumes data this input is not
PARALOG_SITE   a PASS heterozygous call whose ALT reads carry a paralog-consistent signature
UNIQUE_SITE    an ordinary heterozygous call in unique sequence (control)
TYPED_LOCUS    a generic tool reports "unknown"; an external specialized typing exists

All values are invented. Standard library only. Run: python3 case_c_demo.py
"""
import re
import sys
from pathlib import Path

FIX = Path(__file__).resolve().parent / "fixtures"

# Demonstration parameters, not recommendations.
MIN_MAPQ = 20                    # applied by samtools when the pileup was made (make_read_evidence.sh)
HET_BAND = (0.30, 0.70)          # ALT fraction consistent with a heterozygous call
LINKED_SHARE = 0.80              # share of ALT reads that must carry a mismatch for it to count as linked

STRUCTURAL_NO_CALL = "structural no-call"
REJECTED = "rejected observation: mapping ambiguity"
REVIEW = "under review: ALT signal"
VALIDATED = "observed call, read evidence consistent"
DEFERRED = "deferred to specialized source"


# ---------------------------------------------------------------- inputs

def read_tsv(name):
    lines = (FIX / name).read_text().splitlines()
    head = lines[0].split("\t")
    return [dict(zip(head, l.split("\t"))) for l in lines[1:] if l]


def read_reference():
    seq = "".join(l.strip() for l in (FIX / "syn_ref.fa").read_text().splitlines() if not l.startswith(">"))
    return seq


def read_alignments():
    """Header modality (@RG DS) and alignments by read name."""
    modality, aln = None, {}
    for line in (FIX / "reads.sam").read_text().splitlines():
        f = line.split("\t")
        if line.startswith("@RG"):
            modality = next((x[3:] for x in f if x.startswith("DS:")), None)
        elif not line.startswith("@"):
            tags = dict((t[:2], t[5:]) for t in f[11:])
            aln[f[0]] = {"flag": int(f[1]), "pos": int(f[3]), "mapq": int(f[4]), "seq": f[9], "xa": tags.get("XA")}
    return modality, aln


def read_observed_calls():
    calls = []
    for line in (FIX / "observed_calls.vcf").read_text().splitlines():
        if line.startswith("#"):
            continue
        f = line.split("\t")
        calls.append({"contig": f[0], "pos": int(f[1]), "id": f[2], "ref": f[3], "alt": f[4],
                      "filter": f[6], "gt": f[9].split(":")[0]})
    return calls


def pileup_bases(s):
    out, i = [], 0
    while i < len(s):
        c = s[i]
        if c == "^":
            i += 2
            continue
        if c == "$":
            i += 1
            continue
        if c in "+-":
            m = re.match(r"[+-](\d+)", s[i:])
            i += len(m.group(0)) + int(m.group(1))
            continue
        out.append(c)
        i += 1
    return out


def read_pileup():
    """samtools mpileup -q 20 -Q 20 with per-read QNAME, MAPQ, NM, XA (see make_read_evidence.sh)."""
    sites = {}
    for line in (FIX / "read_evidence.pileup").read_text().splitlines():
        f = line.split("\t")
        bases = pileup_bases(f[4])
        # QNAME and MAPQ lists are comma-separated; tag lists (NM, XA) use the '|' set by --output-sep
        names, mapqs = f[6].split(","), f[7].split(",")
        nms, xas = f[8].split("|"), f[9].split("|")
        if not (len(bases) == len(names) == len(mapqs) == len(nms) == len(xas) == int(f[3])):
            raise ValueError(f"pileup columns disagree at {f[0]}:{f[1]}")
        reads = []
        for b, n, q, nm, xa in zip(bases, names, mapqs, nms, xas):
            reads.append({"name": n, "base": f[2] if b in ".," else b.upper(),
                          "reverse": b in "," or b.islower(), "mapq": int(q), "nm": int(nm),
                          "xa": None if xa == "*" else xa})
        sites[int(f[1])] = {"ref": f[2], "reads": reads}
    return sites


# ---------------------------------------------------------------- boundary 1: model and data

def structural_boundary(record, input_modality):
    """Admit a structural-locus result only if the run completed, the input is the kind of data
    the model assumes, and a genotype was reported. Completion is necessary but never sufficient.
    Reported values such as the copy number are shown as QC symptoms; this demonstration does
    not judge their plausibility."""
    completed = record["run_status"] == "completed" and record["exit_code"] == "0"
    assumes = record["model_assumes"]
    compatible = input_modality is not None and assumes == input_modality
    has_gt = record["genotype"] not in (".", "", "none")
    findings = [("run completed", completed),
                (f"model assumes {assumes}; input is {input_modality}", compatible),
                ("genotype reported", has_gt)]
    admitted = completed and compatible and has_gt
    return (None if admitted else STRUCTURAL_NO_CALL), findings


# ---------------------------------------------------------------- boundary 2: mapping ambiguity

def other_mismatches(read, aln, ref, site):
    a = aln[read["name"]]
    return {a["pos"] + i for i, b in enumerate(a["seq"])
            if a["pos"] + i != site and ref[a["pos"] + i - 1] != b}


def read_evidence(site, pile, call, aln, ref):
    reads = pile["reads"]
    ref_r = [r for r in reads if r["base"] == call["ref"]]
    alt_r = [r for r in reads if r["base"] == call["alt"]]
    aligned = [a for a in aln.values() if a["pos"] <= site < a["pos"] + len(a["seq"])]
    alt_any = sum(1 for a in aligned if a["seq"][site - a["pos"]] == call["alt"])
    mean = lambda xs: sum(xs) / len(xs) if xs else 0.0
    other = {r["name"]: other_mismatches(r, aln, ref, site) for r in reads}
    counts = {}
    for r in alt_r:
        for p in other[r["name"]]:
            counts[p] = counts.get(p, 0) + 1
    linked = sorted(p for p, n in counts.items() if alt_r and n / len(alt_r) >= LINKED_SHARE)
    return {
        "site": site, "id": call["id"], "depth": len(reads), "ref_n": len(ref_r), "alt_n": len(alt_r),
        "aligned_any_mapq": len(aligned), "alt_any_mapq": alt_any,
        "fraction": len(alt_r) / len(reads) if reads else 0.0,
        "alt_fwd": sum(not r["reverse"] for r in alt_r), "alt_rev": sum(r["reverse"] for r in alt_r),
        "mapq_ref": mean([r["mapq"] for r in ref_r]), "mapq_alt": mean([r["mapq"] for r in alt_r]),
        "mm_ref": mean([len(other[r["name"]]) for r in ref_r]), "mm_alt": mean([len(other[r["name"]]) for r in alt_r]),
        "xa_ref": sum(r["xa"] is not None for r in ref_r), "xa_alt": sum(r["xa"] is not None for r in alt_r),
        "linked": linked,
        "linked_in_ref": sum(1 for r in ref_r if linked and set(linked) <= other[r["name"]]),
        "alt_reads": alt_r,
    }


def paralog_match(ev, aln, ref):
    """For each ALT read with an alternate hit, compare its bases at the site and at the linked
    positions with the reference at the alternate hit. Returns (reads matching, reads checked)."""
    checked = matched = 0
    for r in ev["alt_reads"]:
        if not r["xa"]:
            continue
        a = aln[r["name"]]
        hit = r["xa"].split(";")[0].split(",")
        if hit[0] != "syn3" or (hit[1][0] == "-") != bool(a["flag"] & 16):
            continue  # this demonstration handles same-orientation copies only
        start = int(hit[1][1:])
        checked += 1
        positions = [ev["site"]] + ev["linked"]
        if all(a["seq"][p - a["pos"]] == ref[start + (p - a["pos"]) - 1] for p in positions):
            matched += 1
    return matched, checked


def adjudicate_call(ev, para):
    matched, checked = para
    if ev["linked"] and checked and matched / len(ev["alt_reads"]) >= LINKED_SHARE:
        return REJECTED
    lo, hi = HET_BAND
    if not lo <= ev["fraction"] <= hi:
        return REVIEW
    return VALIDATED


# ---------------------------------------------------------------- synthesis

def endpoint(kind, text, source):
    return {"kind": kind, "text": text, "source": source}


def face_value(record, calls):
    eps = {
        "STRUCT_LOCUS": endpoint("COPY_NUMBER", f"copy number {record['total_copy_number']}; no genotype "
                                 "reported, read as no variant (reference function)", "structural caller"),
        "TYPED_LOCUS": endpoint("UNKNOWN", "unknown", "generic tool"),
    }
    tool_input = []
    for c in calls:
        if c["filter"] == "PASS" and c["gt"] in ("0/1", "1/1"):
            eps[c["id"]] = endpoint("GENOTYPE", f"{c['gt']} {c['ref']}>{c['alt']}", "variant caller")
            tool_input.append(c["id"])
    return eps, tool_input


def boundary(record, struct_state, calls, states, generic, specialized):
    eps, tool_input = {}, []
    valid_special = {s["locus"]: s for s in specialized if s["status"] == "typed"}
    gen = {g["locus"]: g["result"] for g in generic}
    for locus in sorted(gen):
        if locus in valid_special:
            s = valid_special[locus]
            eps[locus] = endpoint("SPECIALIZED", f"{s['result']} ({DEFERRED}; generic result "
                                  f"'{gen[locus]}' retained as that tool's own result)", s["source_id"])
        elif locus == record["locus"] and struct_state:
            eps[locus] = endpoint("UNRESOLVED", f"unresolved ({struct_state}; copy number and genotype "
                                  "not used; no specialized result available)", "structural caller")
        else:
            eps[locus] = endpoint("UNRESOLVED", f"unresolved (generic result '{gen[locus]}')", "generic tool")
    for c in calls:
        st = states[c["id"]]
        if st == VALIDATED:
            eps[c["id"]] = endpoint("GENOTYPE", f"{c['gt']} {c['ref']}>{c['alt']} ({st})", "variant caller")
            tool_input.append(c["id"])
        else:
            eps[c["id"]] = endpoint("REJECTED" if st == REJECTED else "REVIEW",
                                    f"no genotype ({st}); kept out of tool input, not written as reference",
                                    "QC record")
    return eps, tool_input


# ---------------------------------------------------------------- checks

def check_no_forced_result(eps, struct_state, locus="STRUCT_LOCUS"):
    """A locus whose method failed its boundary must not carry that method's output or an implied reference."""
    if not struct_state:
        return []
    e = eps.get(locus)
    return [] if e and e["kind"] == "UNRESOLVED" else [f"{locus}: {e['kind'] if e else 'missing'} endpoint from a failed method"]


def check_rejected_observation(eps, tool_input, states):
    bad = []
    for cid, st in states.items():
        if st in (REJECTED, REVIEW):
            if cid in tool_input:
                bad.append(f"{cid}: {st} in tool input")
            if eps.get(cid, {}).get("kind") in ("GENOTYPE", "REFERENCE"):
                bad.append(f"{cid}: reported as a genotype")
    return bad


def check_specialized_precedence(eps, specialized):
    bad = []
    valid = {s["locus"]: s["source_id"] for s in specialized if s["status"] == "typed"}
    for locus, sid in valid.items():
        e = eps.get(locus)
        if not e or e["kind"] != "SPECIALIZED" or e["source"] != sid:
            bad.append(f"{locus}: specialized source {sid} not used")
    for locus, e in eps.items():
        if e["kind"] == "SPECIALIZED" and valid.get(locus) != e["source"]:
            bad.append(f"{locus}: specialized source applied outside its locus")
    return bad


# ---------------------------------------------------------------- report

def run():
    record = {r["field"]: r["value"] for r in read_tsv("structural_caller_record.tsv")}
    generic = read_tsv("generic_tool_results.tsv")
    specialized = read_tsv("specialized_sources.tsv")
    modality, aln = read_alignments()
    ref = read_reference()
    calls = read_observed_calls()
    pile = read_pileup()

    struct_state, findings = structural_boundary(record, modality)
    evid = {c["id"]: read_evidence(c["pos"], pile[c["pos"]], c, aln, ref) for c in calls}
    para = {cid: paralog_match(ev, aln, ref) for cid, ev in evid.items()}
    states = {cid: adjudicate_call(evid[cid], para[cid]) for cid in evid}
    rules = {"face_value": face_value(record, calls),
             "boundary": boundary(record, struct_state, calls, states, generic, specialized)}
    checks = {name: {"no_forced_result": check_no_forced_result(eps, struct_state),
                     "rejected_observation": check_rejected_observation(eps, ti, states),
                     "specialized_precedence": check_specialized_precedence(eps, specialized)}
              for name, (eps, ti) in rules.items()}
    return {"record": record, "modality": modality, "struct_state": struct_state, "findings": findings,
            "evid": evid, "para": para, "states": states, "calls": calls, "rules": rules, "checks": checks,
            "generic": generic, "specialized": specialized}


def report(r):
    o = []
    rec = r["record"]
    o.append("Case C: specialized loci and data-modality boundaries (synthetic)")
    o.append("")
    o.append("[1] Inputs")
    o.append(f"input modality (reads.sam @RG DS)   {r['modality']}")
    o.append("observed calls (observed_calls.vcf)  " + "; ".join(f"{c['id']} {c['gt']} {c['ref']}>{c['alt']} FILTER={c['filter']}" for c in r["calls"]))
    o.append("generic tool results                 " + "; ".join(f"{g['locus']} {g['result']}" for g in r["generic"]))
    o.append("specialized sources                  " + "; ".join(f"{s['source_id']} for {s['locus']}, {s['produced_by']}" for s in r["specialized"]))
    o.append("")
    o.append("[2] STRUCT_LOCUS: the structural caller completed")
    for k in ("method", "run_status", "exit_code", "total_copy_number", "genotype", "warning",
              "coverage_dispersion", "locus_mean_depth", "model_assumes"):
        o.append(f"  {k:<22} {rec[k]}")
    o.append("  boundary checks")
    for text, ok in r["findings"]:
        o.append(f"    {'yes' if ok else 'NO ':<4} {text}")
    o.append(f"  QC symptoms shown, not used as criteria: total copy number {rec['total_copy_number']}; warning '{rec['warning']}'")
    o.append(f"  state: {r['struct_state'] or 'admitted'}. A mean depth of {rec['locus_mean_depth']} at the locus does not repair a model-data mismatch.")
    o.append("")
    o.append(f"[3] Read evidence at the observed heterozygous calls (samtools mpileup, MAPQ >= {MIN_MAPQ}, base quality >= 20)")
    o.append(f"{'site':<14}{'depth':>6}{'ALT':>5}{'fraction':>10}  {'ALT strands':<13}{'mean MAPQ':<11}{'other mismatches':<18}{'alternate hits'}")
    o.append(f"{'':<14}{'':>6}{'':>5}{'':>10}  {'fwd/rev':<13}{'REF/ALT':<11}{'per read, REF/ALT':<18}{'REF / ALT'}")
    for cid, ev in r["evid"].items():
        strands = f"{ev['alt_fwd']}/{ev['alt_rev']}"
        mq = f"{ev['mapq_ref']:.0f}/{ev['mapq_alt']:.0f}"
        mm = f"{ev['mm_ref']:.1f}/{ev['mm_alt']:.1f}"
        xa = f"{ev['xa_ref']}/{ev['ref_n']} / {ev['xa_alt']}/{ev['alt_n']}"
        o.append(f"{cid:<14}{ev['depth']:>6}{ev['alt_n']:>5}{ev['fraction']:>10.3f}  {strands:<13}{mq:<11}{mm:<18}{xa}")
    for cid, ev in r["evid"].items():
        o.append(f"{cid}: reads over the site at any MAPQ {ev['aligned_any_mapq']}, carrying ALT {ev['alt_any_mapq']}; "
                 f"after the MAPQ filter {ev['depth']}, carrying ALT {ev['alt_n']}")
    o.append("")
    o.append("[4] Linked mismatches and the paralogous copy")
    for cid, ev in r["evid"].items():
        m, c = r["para"][cid]
        if ev["linked"]:
            pos = ", ".join(str(p) for p in ev["linked"])
            o.append(f"{cid}: mismatches shared by at least {LINKED_SHARE:.0%} of ALT reads at {pos}; "
                     f"REF reads carrying them: {ev['linked_in_ref']}/{ev['ref_n']}")
            o.append(f"{'':<{len(cid) + 2}}ALT reads whose site and linked bases equal the reference at their alternate hit: {m}/{ev['alt_n']}")
        else:
            o.append(f"{cid}: no mismatch shared by ALT reads; ALT reads with an alternate hit: {ev['xa_alt']}/{ev['alt_n']}")
    o.append("")
    o.append("[5] Observed calls")
    for cid, st in r["states"].items():
        o.append(f"{cid:<14}{st}")
    o.append("")
    o.append("[6] Endpoints")
    for name, (eps, ti) in r["rules"].items():
        o.append(f"rule {name}")
        for locus in ("STRUCT_LOCUS", "PARALOG_SITE", "UNIQUE_SITE", "TYPED_LOCUS"):
            e = eps[locus]
            o.append(f"  {locus:<14}{e['text']}")
        o.append(f"  tool input: {', '.join(ti) if ti else 'none'}")
    o.append("")
    o.append("[7] Checks")
    for name, cs in r["checks"].items():
        o.append(f"rule {name}")
        for cname, bad in cs.items():
            o.append(f"  {cname:<24}{'PASS' if not bad else 'FAIL: ' + '; '.join(bad)}")
    o.append("")
    o.append("[8] Summary")
    for name, cs in r["checks"].items():
        failed = sum(1 for b in cs.values() if b)
        eps, ti = r["rules"][name]
        o.append(f"{name:<11} checks failed {failed}/3; tool input {', '.join(ti)}; "
                 f"STRUCT_LOCUS {eps['STRUCT_LOCUS']['kind'].lower()}; TYPED_LOCUS {eps['TYPED_LOCUS']['kind'].lower()}")
    bc = r["checks"]["boundary"]
    held = not (bc["no_forced_result"] or bc["rejected_observation"])
    o.append(f"invariant under rule boundary: {'HOLDS' if held else 'BROKEN'}. A completed method that fails its "
             "boundary does not have its own output promoted to a genotype, copy number or implied reference.")
    return "\n".join(o) + "\n"


if __name__ == "__main__":
    sys.stdout.write(report(run()))
