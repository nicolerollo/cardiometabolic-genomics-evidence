#!/usr/bin/env python3
"""Writes the synthetic fixtures for Case C. Deterministic; standard library only.

fixtures/syn_ref.fa                    invented contig syn3 with a target segment and a paralogous copy
fixtures/reads.sam                     invented single-end alignments, as an aligner would report them
fixtures/observed_calls.vcf            the sample's variants-only VCF (two heterozygous calls)
fixtures/structural_caller_record.tsv  hand-written record of a structural-locus caller run
fixtures/generic_tool_results.tsv      results of a generic short-variant tool at two loci
fixtures/specialized_sources.tsv       an external specialized typing record

fixtures/read_evidence.pileup is not written here. It is samtools output; see make_read_evidence.sh.

The read sequences, the NM tags and the mismatch counts in the XA tags are consistent with
syn_ref.fa. The MAPQ values are assigned by a simple stated rule, not computed by an aligner.
Run: python3 make_fixtures.py
"""
import random
from pathlib import Path

FIX = Path(__file__).resolve().parent / "fixtures"
CONTIG, LENGTH, SAMPLE = "syn3", 3000, "SYNTH-03"
READ_LEN = 80
MODALITY = "synthetic exome capture"

UNIQUE_SITE, UNIQUE_REF, UNIQUE_ALT = 600, "C", "T"
PARALOG_SITE, PARALOG_REF, PARALOG_ALT = 1400, "A", "G"
# The paralogous copy: target segment [1340, 1460] copied to start at PARALOG_COPY_START.
SEG_START, SEG_END, PARALOG_COPY_START = 1340, 1460, 2340
# Fixed differences between the target segment and the paralogous copy, as offsets from PARALOG_SITE.
# LINKED: the ALT reads carry the paralog base here (with the site itself).
# OTHER: the paralog reference differs here, but the ALT reads carry the target base.
LINKED = (-17, 24)
OTHER = (-33, 9, 28, 40)
XA_LIMIT_NM = 6  # an alternate hit is reported when it has at most this many mismatches


def shift(base):
    return "ACGT"[("ACGT".index(base) + 1) % 4]


def reference():
    rng = random.Random(20261004)
    seq = [rng.choice("ACGT") for _ in range(LENGTH)]
    seq[UNIQUE_SITE - 1] = UNIQUE_REF
    seq[PARALOG_SITE - 1] = PARALOG_REF
    for p in range(SEG_START, SEG_END + 1):
        seq[PARALOG_COPY_START + (p - SEG_START) - 1] = seq[p - 1]
    para = lambda off: PARALOG_COPY_START + (PARALOG_SITE + off - SEG_START) - 1
    seq[para(0)] = PARALOG_ALT
    for off in LINKED + OTHER:
        seq[para(off)] = shift(seq[PARALOG_SITE + off - 1])
    return "".join(seq)


def to_paralog(pos):
    return PARALOG_COPY_START + (pos - SEG_START)


def mismatches(read, ref, start):
    return sum(1 for i, b in enumerate(read) if ref[start - 1 + i] != b)


def mapq(target_nm, alt_nm):
    """Assigned, not computed: 0 for a tie, lower when the alternate hit is close."""
    if alt_nm is None:
        return 60
    gap = alt_nm - target_nm
    return {0: 0, 1: 27, 2: 35, 3: 45}.get(gap, 60)


def record(name, flag, start, seq, ref):
    nm = mismatches(seq, ref, start)
    tags = [f"NM:i:{nm}"]
    alt_nm = None
    if SEG_START <= start and start + READ_LEN - 1 <= SEG_END:
        pstart = to_paralog(start)
        alt_nm = mismatches(seq, ref, pstart)
        if alt_nm <= XA_LIMIT_NM:
            strand = "-" if flag & 16 else "+"
            tags.append(f"XA:Z:{CONTIG},{strand}{pstart},{READ_LEN}M,{alt_nm};")
        else:
            alt_nm = None
    q = mapq(nm, alt_nm)
    if q == 60 and alt_nm is not None and alt_nm < nm:
        raise AssertionError("a read would align better to the paralog")
    return (start, name, flag, q, seq, tags + ["RG:Z:rg1"])


def reads(ref):
    out = []
    # UNIQUE_SITE: an ordinary heterozygote in unique sequence
    for i in range(40):
        offset = 8 + (i * 11) % 64
        start = UNIQUE_SITE - offset
        seq = ref[start - 1:start - 1 + READ_LEN]
        if i % 2:
            seq = seq[:offset] + UNIQUE_ALT + seq[offset + 1:]
        out.append(record(f"uniq_{i:03d}", 16 if (i // 2) % 2 else 0, start, seq, ref))
    # PARALOG_SITE, reads from the target segment (reference allele)
    for i in range(48):
        offset = 20 + (i * 7) % 41  # site at read index 20..60, read inside the segment
        start = PARALOG_SITE - offset
        seq = ref[start - 1:start - 1 + READ_LEN]
        out.append(record(f"para_t_{i:03d}", 16 if i % 2 else 0, start, seq, ref))
    # PARALOG_SITE, ALT reads with a paralog-consistent signature: the paralog base at the site and
    # at the two LINKED positions, the target base at the OTHER positions (a hybrid, not a copy of the
    # paralog reference). Their target alignment has fewer mismatches than, or as many as, the paralog alignment.
    offsets = [33, 34, 35, 36, 37, 39, 36, 33, 35, 37, 34, 31, 30, 29]
    for i, offset in enumerate(offsets):
        start = PARALOG_SITE - offset
        seq = list(ref[start - 1:start - 1 + READ_LEN])
        seq[offset] = PARALOG_ALT
        for off in LINKED:
            seq[offset + off] = ref[to_paralog(PARALOG_SITE + off) - 1]
        out.append(record(f"para_p_{i:03d}", 16 if i % 2 else 0, start, "".join(seq), ref))
    out.sort(key=lambda r: (r[0], r[1]))
    return out


def main():
    FIX.mkdir(exist_ok=True)
    ref = reference()
    with open(FIX / "syn_ref.fa", "w") as f:
        f.write(f">{CONTIG} invented synthetic contig\n")
        for k in range(0, LENGTH, 60):
            f.write(ref[k:k + 60] + "\n")
    with open(FIX / "reads.sam", "w") as f:
        f.write("@HD\tVN:1.6\tSO:coordinate\n")
        f.write(f"@SQ\tSN:{CONTIG}\tLN:{LENGTH}\n")
        f.write(f"@RG\tID:rg1\tSM:{SAMPLE}\tDS:{MODALITY}\n")
        for start, name, flag, q, seq, tags in reads(ref):
            f.write("\t".join([name, str(flag), CONTIG, str(start), str(q), f"{READ_LEN}M", "*", "0", "0",
                               seq, "I" * len(seq)] + tags) + "\n")
    with open(FIX / "observed_calls.vcf", "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("##source=hand-written synthetic variants-only VCF (observed non-reference calls only)\n")
        f.write(f"##contig=<ID={CONTIG},length={LENGTH}>\n")
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{SAMPLE}\n")
        f.write(f"{CONTIG}\t{UNIQUE_SITE}\tUNIQUE_SITE\t{UNIQUE_REF}\t{UNIQUE_ALT}\t.\tPASS\t.\tGT\t0/1\n")
        f.write(f"{CONTIG}\t{PARALOG_SITE}\tPARALOG_SITE\t{PARALOG_REF}\t{PARALOG_ALT}\t.\tPASS\t.\tGT\t0/1\n")
    with open(FIX / "structural_caller_record.tsv", "w") as f:
        f.write("field\tvalue\n")
        for k, v in [("locus", "STRUCT_LOCUS"),
                     ("method", "depth-normalized structural-locus caller (synthetic stand-in)"),
                     ("run_status", "completed"),
                     ("exit_code", "0"),
                     ("total_copy_number", "11"),
                     ("genotype", "."),
                     ("warning", "uneven coverage; copy-number calls may be unreliable"),
                     ("coverage_dispersion", "0.41"),
                     ("locus_mean_depth", "120"),
                     ("model_assumes", "whole-genome sequencing")]:
            f.write(f"{k}\t{v}\n")
    with open(FIX / "generic_tool_results.tsv", "w") as f:
        f.write("locus\tresult\tnote\n")
        f.write("STRUCT_LOCUS\tunknown\tnot resolvable from short-variant input\n")
        f.write("TYPED_LOCUS\tunknown\tnot resolvable from short-variant input\n")
    with open(FIX / "specialized_sources.tsv", "w") as f:
        f.write("source_id\tlocus\tresult\tproduced_by\tstatus\n")
        f.write("EXT-TYPING-01\tTYPED_LOCUS\tSYN-A / SYN-B\tseparate earlier project (external input)\ttyped\n")


if __name__ == "__main__":
    main()
