#!/usr/bin/env bash
# Regenerates fixtures/read_evidence.pileup from the synthetic alignments with samtools.
# Requires samtools (1.24 was used for the committed file) on PATH.
# Reads pileup at the two observed heterozygous calls in fixtures/observed_calls.vcf.
set -euo pipefail
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
cp fixtures/syn_ref.fa "$tmp/syn_ref.fa"
samtools faidx "$tmp/syn_ref.fa"
samtools view -b -o "$tmp/reads.bam" fixtures/reads.sam
samtools index "$tmp/reads.bam"
grep -v '^#' fixtures/observed_calls.vcf | cut -f1,2 > "$tmp/sites.tsv"
# -B: no BAQ recalibration; -q 20 / -Q 20: minimum mapping and base quality;
# --output-extra: per-read name, mapping quality, mismatch count (NM) and alternate hits (XA),
# separated by '|' because XA values contain commas.
samtools mpileup -B -q 20 -Q 20 --output-extra QNAME,MAPQ,NM,XA --output-sep '|' -f "$tmp/syn_ref.fa" -l "$tmp/sites.tsv" \
    "$tmp/reads.bam" > fixtures/read_evidence.pileup 2> "$tmp/mpileup.log"
echo "wrote fixtures/read_evidence.pileup"
