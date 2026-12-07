# Cardiometabolic Genomics & Evidence

**A technically successful genomic pipeline is not necessarily a biologically valid one.**

A case study of how one individual's clinical exome was reanalyzed across four evidence layers, what failed, and how the method changed. It publishes no genotype, variant or gene-level result from that individual. Every example is synthetic.

## Question

How can exome-derived information be evaluated across phenotype-driven, pharmacogenomic, rare/Mendelian, and common-variant evidence without treating technically valid output as automatically biologically valid?

## Data constraints

- One clinical exome from a commercial laboratory, aligned to GRCh37/hg19: a variants-only VCF plus aligned reads. No gVCF and no genome sequencing.
- A site absent from that VCF leaves the genotype unresolved. Reads can support a call only where the applicable evidence and callability gates are satisfied.
- Key public resources are on GRCh38, forcing build conversion in both directions.
- Two non-public external inputs: HLA typing from a separate earlier project, and an independent clinical pharmacogenomic assay used only as a post-freeze comparator.

## Workflow

[![Workflow: one foundation, three layers, one synthesis](docs/figures/workflow.svg)](docs/figures/workflow.svg)

[Full-size figure](docs/figures/workflow.svg)

## Why the layers stay separate

A rare-variant review, a pharmacogenomic allele and a GWAS association answer different questions, so layers are combined only at synthesis, with no aggregate score ([evidence framework](docs/evidence-framework.md)).

## What happened, how it was found, what changed

| Case and demonstration | What happened | How it was found | What changed |
|---|---|---|---|
| [A. Allele identity](case_studies/case_a_allele_identity/README.md) | Build conversion reported REF/ALT swaps, but adjudication never read them, so swapped sites were written as homozygous reference. | Discordance with the post-freeze comparator, traced to the swap report. | Swap-aware adjudication; carried alleles tracked in later conversions. |
| [B. Callability](case_studies/case_b_callability/README.md) | A first genotyping pass tested one ALT per multiallelic site. Absent-as-reference or depth-only shortcuts would also have been unsupported. | Allele-conservation test; design review; allele-specific read evidence. | Evidence for every defined ALT, a site-level gate, unresolved sites left missing. |
| [C. Specialized loci](case_studies/case_c_modality_boundaries/README.md) | A cross-mapped heterozygous call reached tool input. A structural caller's output and a generic HLA "unknown" also risked being read at face value. | Comparator-prompted read review; an implausible QC value; an existing specialized source. | Call removed; structural no-call; specialized source supersedes at synthesis. |
| [D. Evidence classes](case_studies/case_d_evidence_classes/README.md) | In a first, unfrozen pass, a candidate call had a genotype-validity problem. | Read-level validation before interpretation. | Genotype validity first; classes kept separate. The frozen rebuild did not carry that disposition forward. |
| [E. GWAS harmonization](case_studies/case_e_gwas_harmonization/README.md) | One source's `ref` column was not the genome reference, schemas were assumed uniform, and a verification query returned a false zero. An ALT-only carrier script stopped before writing output. | Schema inspection, reference-aware normalization, direct column inspection. | Dosage of the harmonized effect allele; per-source schema notes; source observations retained. |

The demonstrations are later illustrations on invented data, not the historical workflow code.

## What could and could not be concluded

| Layer | Could be concluded | Could not be concluded |
|---|---|---|
| Pharmacogenomics | Calls for genes whose defining positions were callable, and which genes stayed unresolved | Structural-locus diplotypes, function for unresolved genes, prescribing guidance |
| Rare / Mendelian | A scoped negative for called coding SNVs and indels in the panel, with uncertain variants kept uncertain | A diagnosis or its exclusion; structural, repeat, noncoding, homology-region or uncovered variation |
| Common variant | Effect-allele dosages at frozen association signals | Individual risk, causal genes, or negative evidence outside the roster |

[Limitations](docs/limitations.md) include an empty clinical-assertion join of undiagnosed cause and a literature-defined layer that was not genotype-blind.

## What I built and what I used

**Used:** GATK and Picard, UCSC liftOver, bcftools, samtools, htslib, tabix, PharmCAT, SnpEff, SnpSift, echtvar, ClinVar, gnomAD, AlphaMissense, dbSNP, Ensembl, Reactome, KEGG and public GWAS summary statistics. Versions are in the [methods](docs/methods.md#7-what-i-built-and-what-i-used). None of these was reimplemented.

**Built (workflow logic):** orchestration, preprocessing and targeted extraction around those tools; panel and pathway-roster construction; liftover accounting and swap-aware allele adjudication; pharmacogenomic input reconstruction with a read-evidence callability gate; rare-variant classification and per-candidate adjudication; GWAS schema, allele and effect-direction harmonization; and read-level QC, explicit no-call states, versioned checksummed freezes and the integrated synthesis.

**Separate:** this workflow did not generate, map or type HLA.

## Run the demonstrations

Ordinary runs need only the committed fixtures and Python's standard library.

```sh
cd case_studies/case_a_allele_identity
python3 case_a_demo.py      # compare with expected_output.txt
python3 -m unittest -v
```

Repeat per directory with its `case_<letter>_demo.py`. Matching `expected_output.txt` validates the report. The behavioral tests validate each case's methodological decisions, including keeping outcomes unresolved where applicable.

**Linux (Python 3.8, 3.10, 3.13), without samtools:** all five reports matched. Of 171 tests found (A 12, B 19, C 20, D 59, E 61), 169 passed, 2 skipped (one samtools test each in B and C) and none failed.

**Native Windows (Python 3.13.6):** all five reports matched after normalizing console line endings. The complete test suites do not pass there: Cases B and C each fail one byte-exact fixture-regeneration test, because their generators write CRLF line endings. Use `python` if `python3` is unavailable.

macOS was not tested. Optionally, Cases B and C can regenerate their pileups with Bash and samtools (Case B's script also calls `python3`).

This is a research reanalysis and methods case study. It is not a diagnostic test, a clinical variant classification or decision support.

## License

Copyright 2026 Nicole Rollo, in her original contributions, to the extent copyright applies. Those contributions to the code, documentation, synthetic fixtures and workflow figure are licensed under the [Apache License 2.0](LICENSE) (SPDX identifier `Apache-2.0`). Third-party tools, data resources and publications named here are not distributed with this repository and remain under their own terms.
