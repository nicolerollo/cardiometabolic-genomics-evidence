# Limitations and Interpretation Boundaries

**Project:** Cardiometabolic Genomics & Evidence
**Companion documents:** [Methods](methods.md) · [Evidence framework](evidence-framework.md) · [Repository overview](../README.md)

The limitations in §3 were identified when the completed analysis was reconstructed. They are stated as limitations of the frozen result. None was addressed by rerunning analysis, because the analysis is frozen and this case study does not reopen discovery.

---

## 1. Research-use boundary

This is a research reanalysis and a methods case study. It is not a diagnostic test, a clinical variant classification, or decision support, and it is not intended to direct treatment. Clinical testing and qualified clinical interpretation take precedence over anything here.

## 2. Modality and design boundaries

- **Exome modality.** Copy-number and structural variation, repeat expansions, noncoding and regulatory variation, homologous or paralogous regions, and poorly captured regions are not comprehensively assayed. They are reported as exclusions or unresolved states, never as negative findings.
- **Variants-only VCF.** Absence from the VCF is not evidence of homozygous reference. Read evidence was used where a required absent position was adjudicated individually; positions that could not be supported stayed missing or no-call. This is not a callability model for the whole exome.
- **Build and allele representation.** Coordinate conversion does not guarantee preserved biological meaning. After the PGx failure described in Case A, carried-allele identity was tracked explicitly in later conversions; in the common-variant universe this required rerunning the conversion with provenance tags after the first run showed swaps without traceable origin.
- **Specialized loci.** Generic short-variant methods were not used as substitutes for dedicated analysis of structurally complex or highly polymorphic loci. A specialized caller whose model the data violate does not justify a forced result.
- **Single exome, single individual.** Inheritance was assessed from gene mechanism and zygosity, not from segregation in relatives.
- **External resources.** Public databases and summary statistics each have their own schema, build, ancestry composition, and version. A join that runs without error can still be wrong if those assumptions are not reconciled, so resource version, coordinate system, allele representation, effect-allele definition, and source schema are treated as part of the method.

## 3. Limitations of the frozen result

**L1. Clinical-assertion evidence is limited to the candidates that received per-candidate review.** The automated exact-allele join against the clinical-assertion database returned no matches across the candidate table, but later per-candidate lookups identified clinical-assertion records for reviewed alleles that the automated join had left blank. The automated result therefore cannot be interpreted as evidence that unmatched candidates lacked database records. The cause of the empty join was not diagnosed. Candidates excluded before per-candidate adjudication did not receive an executed per-candidate clinical-assertion review, so the scoped negative does not exclude a frequency-filtered candidate solely on the basis of absent clinical-assertion evidence. The scoped negative rests on consequence, population frequency, transcript and mechanism review, and per-candidate adjudication of the queued candidates.

**L2. A read-level validity finding from the unfrozen first pass is not carried into the frozen rare-variant table.** In the first pass, read-level validation identified a validity problem with a candidate call (the Case D example). The frozen rebuild did not carry that disposition forward. This does not change the layer's frozen conclusion, but it leaves an incomplete evidence trail: a reader of the frozen table alone would not learn of the earlier finding.

**L3. The literature-defined common-variant layer is not genotype-blind.** Some genotypes had been viewed before it was assembled. Only the systematic layer froze its evidence before genotype intersection.

**L4. PGx results were produced without outside calls.** The planned outside-call path was never executed. PharmCAT's HLA "unknown" is reported as PharmCAT's own limitation, and the specialized HLA typing enters the PGx endpoint only at synthesis.

**L5. One read-level re-check during the rare-variant rebuild did not execute.** Read decoding failed on one chromosome during the rebuild because the reference sequence could not be resolved. The read-level evidence that stands for the affected call is the earlier pileup against the source reference, whose identity was later confirmed by sequence checksum.

**L6. The common-variant universe is ascertained on carried ALT alleles.** Effect alleles that are the reference allele in a homozygous-reference genotype are not represented by construction. Read-based recovery was applied to simple SNVs only.

**L7. Comparator timing and reporting.** The primary PGx output was frozen before the comparator report was brought into the analysis; whether the report had been read earlier is not recorded. Comparator results are reported as defect mechanisms only, without genes or counts.

**L8. Validators were part of the risk.** Validation logic produced false failures and false zeros at least four times ([evidence framework](evidence-framework.md#6-validation), §6). Three were caught during the analysis before any evidence was changed. The fourth, a false reference-identity mismatch caused by hashing soft-masked sequence without uppercasing, was not recognized during the analysis: it led to a substitute reference cache for later read decoding. The later source audit confirmed that the original reference was the exact one and that earlier read-level evidence stands. A passing or failing check is itself a claim to be verified.

## 4. What could and could not be concluded

| Layer | Could be concluded | Could not be concluded |
|---|---|---|
| Targeted | Where the rare-variant review looked | Anything about genes outside the panel |
| PGx | Calls for genes whose defining positions were callable; which genes stayed unresolved; the defect mechanisms behind comparator differences | Structural-locus diplotypes from exome data; function for unresolved genes; prescribing guidance |
| Rare / Mendelian | A scoped negative for called coding SNVs and indels in the panel, with VUS retained as uncertain | Exclusion of structural, repeat, noncoding, homology-region, or uncovered variation; a diagnosis or its exclusion; a clinical-assertion screen of frequency-filtered candidates (L1) |
| Common variant | Effect-allele dosages at frozen association signals, by trait and ancestry layer | Individual risk, a polygenic score, causal genes, or negative evidence outside the roster |
| Synthesis | Which layer each statement belongs to and how certain it is | A single combined score or verdict |

## 5. Privacy boundary

The public repository contains no real genomic records, genotypes, HLA or PGx results, candidate variants, medical chronology, clinical reports, subject or family identifiers, sample or vendor identifiers, private filesystem information, raw logs, internal manifests, or lightly redacted biological examples. Synthetic examples reproduce the structure of a failure, not the private biological facts that revealed it.

## 6. Interpretation rule

A negative statement is valid only with its scope and exclusions stated. An unresolved statement is preferable to an unsupported confident call. Different evidence classes may be discussed together, but they are never converted into a single measure of certainty.
