#!/usr/bin/env bash
# Regenerates fixtures/read_evidence.pileup from the synthetic reads with samtools.
# Requires samtools (1.24 was used for the committed file) and python3 on PATH.
# Reads pileup only at required sites that are absent from the variants-only VCF.
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cp fixtures/syn_ref.fa "$tmp/syn_ref.fa"
samtools faidx "$tmp/syn_ref.fa"
samtools view -b -o "$tmp/reads.bam" fixtures/reads.sam
samtools index "$tmp/reads.bam"
python3 case_b_demo.py --absent-sites > "$tmp/absent_sites.tsv"
# -a: report absent sites with zero usable reads; -B: no BAQ recalibration;
# -q 20 / -Q 20: minimum mapping and base quality.
samtools mpileup -a -B -q 20 -Q 20 -f "$tmp/syn_ref.fa" -l "$tmp/absent_sites.tsv" \
    "$tmp/reads.bam" > fixtures/read_evidence.pileup 2> "$tmp/mpileup.log"
echo "wrote fixtures/read_evidence.pileup"
