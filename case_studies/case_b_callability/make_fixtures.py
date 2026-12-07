#!/usr/bin/env python3
"""Writes the synthetic fixtures for Case B. Deterministic; standard library only.

fixtures/syn_ref.fa            invented reference contig syn2
fixtures/reads.sam             invented single-end reads, coordinate-sorted
fixtures/required_alleles.tsv  allele definitions a downstream tool requires
fixtures/variants_only.vcf     the sample's variants-only VCF (observed calls only)

fixtures/read_evidence.pileup is not written here. It is samtools output;
see make_read_evidence.sh.
Run: python3 make_fixtures.py
"""
import random
from pathlib import Path

FIX = Path(__file__).resolve().parent / "fixtures"
CONTIG, LENGTH, SAMPLE = "syn2", 2400, "SYNTH-02"
READ_LEN, MAPQ = 60, 60

# site_id, pos, REF, defined ALTs, read plan {allele: reads}; "del" = one-base deletion after the anchor
SITES = [
    ("SITE_PRESENT", 300, "G", ["A"], {"G": 16, "A": 14}),
    ("SITE_REF", 600, "C", ["T"], {"C": 31, "T": 1}),
    ("SITE_LOWFRAC", 900, "T", ["C"], {"T": 34, "C": 6}),
    ("SITE_MULTI", 1200, "A", ["G", "C"], {"A": 31, "C": 5}),
    ("SITE_REPEAT", 1500, "AT", ["A"], {"ref": 27, "del": 7}),
    ("SITE_LOWDP", 1800, "G", ["T"], {"G": 6}),
    ("SITE_NOCOV", 2100, "C", ["A"], {}),
]
REPEAT_RUN = 7  # SITE_REPEAT: anchor A followed by a run of seven T


def reference():
    rng = random.Random(20261003)
    seq = [rng.choice("ACGT") for _ in range(LENGTH)]
    for site_id, pos, ref, _alts, _plan in SITES:
        seq[pos - 1] = ref[0]
    p = 1500
    seq[p - 1] = "A"
    for k in range(REPEAT_RUN):
        seq[p + k] = "T"
    seq[p + REPEAT_RUN] = "G"
    for q in (p - 1, p - 2):  # keep the anchor from extending a run
        if seq[q - 1] in "AT":
            seq[q - 1] = "C"
    return "".join(seq)


def reads(ref):
    out = []
    for site_id, pos, _ref, _alts, plan in SITES:
        i = 0
        for allele, n in plan.items():
            for _ in range(n):
                offset = 10 + (i * 7) % 40  # 0-based index of the site within the read
                start = pos - offset          # 1-based leftmost reference position
                flag = 16 if i % 2 else 0
                name = f"{site_id.lower()}_{i:03d}"
                if allele == "del":
                    left = offset + 1          # through the anchor
                    right = READ_LEN - left
                    seq = ref[start - 1:pos] + ref[pos + 1:pos + 1 + right]
                    cigar = f"{left}M1D{right}M"
                else:
                    seq = ref[start - 1:start - 1 + READ_LEN]
                    if allele != "ref" and allele != ref[pos - 1]:
                        seq = seq[:offset] + allele + seq[offset + 1:]
                    cigar = f"{READ_LEN}M"
                out.append((start, name, flag, cigar, seq))
                i += 1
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
        f.write(f"@RG\tID:rg1\tSM:{SAMPLE}\n")
        for start, name, flag, cigar, seq in reads(ref):
            f.write("\t".join([name, str(flag), CONTIG, str(start), str(MAPQ), cigar, "*", "0", "0",
                               seq, "I" * len(seq), "RG:Z:rg1"]) + "\n")
    with open(FIX / "required_alleles.tsv", "w") as f:
        f.write("def_id\tsite_id\tcontig\tpos\tref\talt\tkind\n")
        k = 0
        for site_id, pos, r, alts, _plan in SITES:
            for a in alts:
                k += 1
                kind = "SNV" if len(r) == len(a) == 1 else ("deletion" if len(r) > len(a) else "insertion")
                f.write(f"DEF{k:02d}\t{site_id}\t{CONTIG}\t{pos}\t{r}\t{a}\t{kind}\n")
    with open(FIX / "variants_only.vcf", "w") as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("##source=hand-written synthetic variants-only VCF (observed non-reference calls only)\n")
        f.write(f"##contig=<ID={CONTIG},length={LENGTH}>\n")
        f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        f.write('##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n')
        f.write('##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n')
        f.write(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{SAMPLE}\n")
        f.write(f"{CONTIG}\t300\tSITE_PRESENT\tG\tA\t.\tPASS\t.\tGT:AD:DP\t0/1:16,14:30\n")


if __name__ == "__main__":
    main()
