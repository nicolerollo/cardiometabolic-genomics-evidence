# Public Methods

**Project:** Cardiometabolic Genomics & Evidence
**Companion documents:** [Evidence framework](evidence-framework.md) · [Limitations and boundaries](limitations.md) · [Repository overview](../README.md)

This document describes how a completed, private reanalysis of one exome was designed, executed, validated, and bounded. It reports methods, failure classes, and evidence rules. It reports no genotype, variant, gene-level result, subject-derived count, or phenotype for the individual whose data were analyzed. Each layer's conclusion is stated only in qualitative form. It is not a clinical document.

---

## 1. Question and thesis

**Question.** How can exome-derived information be evaluated across phenotype-driven, pharmacogenomic, rare/Mendelian, and common-variant evidence without treating technically valid output as automatically biologically valid?

**Thesis.** A technically successful genomic pipeline is not necessarily a biologically valid one. Allele identity, callability, evidence class, validation, and terminal state have to be checked explicitly, because each can fail while every command exits cleanly.

## 2. Data and constraints

| Constraint | Consequence for the design |
|---|---|
| One individual's clinical exome from a commercial laboratory, aligned to GRCh37/hg19 | Single-sample analysis; inheritance assessed from mechanism and zygosity, not segregation |
| Delivered as a **variants-only VCF** plus aligned reads (CRAM); no gVCF, no genome sequencing | A site absent from the VCF leaves the genotype unresolved; reads can support a call only where the applicable evidence and callability gates are satisfied, and examining them does not necessarily resolve it |
| Exome capture | Coverage is uneven and absent outside targeted regions; structurally complex loci exceed what generic short-read methods resolve |
| Key public resources are on GRCh38 (population frequencies, missense predictions, the pharmacogenomic allele definitions, some GWAS summary statistics) | Build conversion in both directions was unavoidable, so allele identity across builds had to be tracked |
| Two non-public external inputs: HLA typing from a separate earlier project, and an independent clinical pharmacogenomic assay report | HLA enters only as a specialized source (§6); the assay is used only as a post-freeze comparator (§3.4) |
| The analysis is complete and frozen | This write-up documents it. No biological analysis was rerun; gaps found during reconstruction are stated as limitations |

The private data, intermediate files, and results are not distributed. Every example in the public repository is synthetic.

## 3. Design

### 3.1 Four evidence layers and a synthesis

1. **Phenotype-driven targeted analysis.** A bounded candidate-gene universe and the symbol, coordinate, and build foundation for the other layers.
2. **Pharmacogenomics (PGx).** PharmCAT on a reconstructed, callability-controlled input; a specialized caller for one structural locus; post-freeze comparison with an independent clinical assay.
3. **Rare/Mendelian.** Coding candidates within the panel, annotated on separate consequence, frequency, prediction, and clinical-assertion dimensions, then queued for per-candidate adjudication.
4. **Common variant / complex trait.** A literature-defined layer and a systematic pathway-roster layer across four cardiometabolic trait domains, harmonized against public trait-specific GWAS summary statistics. No polygenic score was built.
5. **Integrated synthesis.** An evidence matrix that keeps the layers as separate dimensions.

The [workflow figure](figures/workflow.svg) shows the layers and where each case study arose.

### 3.2 Why the layers were separated

Each layer answers a different question with different evidence, failure modes, and standards of support. A Mendelian finding asks whether a rare allele could plausibly cause disease by a known mechanism; a GWAS association asks whether an allele is statistically associated with a trait in a population; a PGx allele asks how a drug-metabolism gene is expected to function. The layers also use different units: a PharmCAT allele definition, a consequence-annotated variant, and a GWAS source association identify different things even at the same coordinate. Mixing them invites specific errors: a predictor score read as a validated genotype, a blank database join read as absence, an association read as causation. Two of the preconditions arose in this project, a candidate call with a read-level validity problem (§5, Case D) and an automated clinical-assertion join that returned nothing ([limitations](limitations.md), L1). These three conclusions were guarded against by explicit rules; they were not identified in the reviewed record as executed errors. The layers therefore share the technical foundation and are combined only at synthesis, with no aggregate score ([evidence framework](evidence-framework.md)).

### 3.3 Build handling

The source build is GRCh37/hg19. Genome-wide conversion to GRCh38 used GATK LiftoverVcf with REF/ALT swap recovery enabled and a UCSC chain. PGx-required positions were converted in the reverse direction (GRCh38 to hg19) so that reads could be examined in the source build. Conversions were reconciled record for record (input = lifted + rejected), and rejected records overlapping the panel were read-checked rather than discarded silently.

### 3.4 Ordering rules

- **Evidence before genotypes.** In the systematic common-variant layer, pathway rosters, evidence protocols, and extracted external GWAS evidence were each frozen before any intersection with the individual's genotypes. The literature-defined layer was assembled after some genotypes had been viewed and is not described as genotype-blind.
- **Primary output before comparison.** The primary PharmCAT output was frozen and hashed before the independent clinical assay report was brought into the analysis. Whether that report had been read earlier is not recorded.
- **Discordance triggers investigation, not conformity.** A difference from the comparator led to read-level and allele-level investigation. Results changed only where a workflow defect was identified.
- **Corrections are new versions.** A correction produces a new frozen version; the earlier frozen output is retained unchanged. Freezes record SHA-256 hashes of the frozen files; the synthesis freeze also re-hashed its dependencies.

## 4. Layer methods (as executed)

### 4.1 Phenotype-driven targeted analysis

- A targeted candidate-gene panel was assembled as a phenotype-driven hypothesis set from disease-mechanism and pharmacogenomic considerations, in three tiers: diagnostic, modifier, and PGx. HLA genes were excluded because HLA typing already existed from a separate project. One PGx gene was routed to a specialized structural caller.
- Gene symbols were resolved against the Ensembl GRCh37.87 annotation. A panel gene renamed between annotation versions failed to resolve; it was handled with an explicit historical-alias layer rather than by editing the canonical panel.
- Genome-wide liftover with accounting (§3.3). Panel-overlapping rejects were read-checked, and low-depth calls stayed no-call regardless of read concordance.

The panel defines where the rare-variant layer looked. It is a hypothesis set, not a validated clinical panel and not a systematic gene universe; the systematic expansion is the pathway roster (§4.4).

### 4.2 Pharmacogenomics

1. Release-matched PharmCAT (3.4.0) and its positions file, after an outdated release was caught and replaced.
2. Identify required positions absent from the variants-only VCF. Nearly all were absent.
3. Reverse-convert those positions to the source build.
4. Measure site depth and, for every position adjudicated individually, allele-specific read evidence for every defined ALT. Positions at the structural locus were handled by the gene-level no-call boundary instead.
5. Adjudicate each PharmCAT allele definition individually into an explicit state: read-supported reference, swap-reconstructed non-reference, structural no-call, low-depth no-call, complex-allele review, or ALT-signal review.
6. Apply the site-level gate: write a reference record for a physical site only if every allele definition at that site is read-supported reference; reconstruct validated non-reference states explicitly; leave unresolved, review, and no-call sites missing.
7. Run leakage and duplicate-coordinate tests, then PharmCAT.
8. Freeze the output with checksums.

**Structural locus.** A specialized caller for a structurally complex pharmacogene completed on the exome reads but returned an implausible total copy number and no genotype, because exome capture violates the depth model it assumes. The locus was closed as no-call with a QC record.

**Versions.** The original output and each corrected output were frozen as separate versions. The final corrected version is authoritative; earlier versions are retained.

**Comparator.** The independent clinical assay was compared only after the primary output was frozen. Investigation of the differences found workflow defects, which were corrected: a build-conversion polarity error (Case A) and a heterozygous call at a paralog-adjacent locus that read evidence identified as a cross-mapping artifact (Case C). Differences for which no workflow defect was identified were kept as differences. Genes and counts for the comparison are not reported.

**Endpoint.** Genes whose defining positions could not all be resolved are reported as unresolved, not as normal function.

### 4.3 Rare / Mendelian

A first pass ran and was not frozen; the frozen result comes from a rebuild from the preserved panel annotation.

1. **Candidate universe.** Variants with a HIGH or MODERATE consequence (SnpEff, GRCh37.87) on a protein-coding transcript within the panel. A column-index error in the first extraction produced an implausibly small count and was corrected before freezing.
2. **Traceable build conversion.** Identifiers encode the source-build allele. Candidates whose carried source-build ALT became the GRCh38 reference allele were recorded as REF-carried and excluded from automated ALT annotation.
3. **Separate automated dimensions.** Population frequency (gnomAD v3.1.2 via echtvar), missense prediction (AlphaMissense), and an exact-allele clinical-assertion join (ClinVar). Missing frequency was kept as "unavailable", never as "rare". The clinical-assertion join returned no matches across the candidate table ([limitations](limitations.md), L1).
4. **Review queue.** Candidates that were observed-rare, frequency-unavailable, HIGH-consequence, or REF-carried. HIGH-consequence rows in the HLA region were deferred to the specialized HLA typing with a documented reason.
5. **Per-candidate adjudication** of every queued candidate not deferred to the HLA typing: exact allele and transcript context, gene mechanism and inheritance, zygosity, population evidence, and a per-candidate clinical-assertion lookup in a dated local database release. Severe consequences confined to non-principal transcripts were not accepted as gene-level mechanism.
6. **Freeze** with a source manifest and the result's own stated exclusions.

**Result form.** A scoped negative: no reviewed coding SNV or indel was established as a high-penetrance explanation within the panel. Variants of uncertain significance were retained without promotion. Functional PGx alleles surfaced by the screen are assigned to the PGx layer rather than treated as Mendelian explanations.

### 4.4 Common variant / complex trait

**Literature-defined layer.** Published loci resolved to GRCh37, each given an explicit state: called in the VCF, covered by reads but not called, no usable coverage, or inadequate coverage. Loci without usable coverage were not interpreted.

**Systematic layer.**
1. Pathway rosters from Reactome, KEGG, and a supplementary curated gene set, frozen with provenance before any genotype intersection.
2. Carried-ALT universe within the roster, with record-identity reconciliation: duplicate records and repeated gene intervals collapsed to unique variant-gene pairs.
3. Build conversion rerun with provenance tags after the first run showed swaps without traceable origin; allele-aware mapping where a coordinate carries more than one allele.
4. rsID-resolved literature universe (dbSNP), frozen.
5. Per trait domain: evidence protocol frozen; external GWAS evidence extracted within roster intervals and frozen; alleles harmonized; genotypes intersected as the dosage of the harmonized effect allele (0, 1, or 2 copies); correlated markers grouped into descriptive physical blocks, which are not LD clumps; then reconciliation of the literature-defined layer against the systematic layer.

Harmonization rules are in the evidence framework (§5 there). No roster expansion was made after intersection.

### 4.5 Integrated synthesis

- An evidence matrix across the Mendelian, PGx, specialized-HLA, and common-variant layers, each layer a separate dimension.
- One genotype that appears in two layers is recorded as one observation with two interpretations, not as two independent pieces of evidence.
- A specialized source supersedes a generic tool's "unknown" at its locus, with provenance stated (§6).
- A pre-freeze audit with dependency re-hashing preceded the freeze. One audit failure was a defect in the audit itself; the audit was fixed and the conclusions were unchanged.

## 5. What went wrong and how the methodology changed

| Case | What failed | How it was detected | Revised rule |
|---|---|---|---|
| **A. Allele identity in build conversion** | The PGx reverse conversion reported its REF/ALT swaps correctly, but the adjudication logic never read that status. Swapped sites were classified as read-supported reference and written into the tool input as homozygous reference, although under the swap the source-build reference allele that the reads supported is the target-build ALT. | Discordance with the independent post-freeze comparator, traced back to the conversion's own swap report | Swap-aware adjudication; carried-allele semantics recorded for converted candidates in later layers (the common-variant conversion was rerun with provenance tags to make its swaps traceable); REF-carried records excluded from automated annotation; the earlier frozen output retained |
| **B. Variants-only VCF and callability** | Two shortcuts were close at hand: write absent sites as reference, and test one ALT per site. Adequate depth alone was insufficient: at positions that met the depth threshold, allele-specific evidence showed low-fraction ALT signal or indel evidence at a repeat, either of which a depth-only rule would have overwritten with 0/0. The first constrained genotyping pass tested one ALT per multiallelic site. | Design review rejected the absent-to-reference option; allele-specific read evidence; an allele-conservation test caught the multiallelic skip | Allele-specific evidence for every defined ALT; site-level gate; unresolved sites left missing |
| **C. Specialized loci and modality limits** | A heterozygous call near a paralog was passed by the variant caller and was in the tool input when the primary output was frozen. Two other generic outputs were at risk of being taken at face value: a structural caller's copy number and a generic tool's "unknown" for HLA | An implausible QC value; read review, prompted by the post-freeze comparator, that found a low ALT fraction with a recurrent mismatch pattern and alternate alignments to the paralog; the existence of a specialized source | No-call at the structural locus; the cross-mapped call removed to a mapping-ambiguity QC table; the specialized source supersedes at synthesis |
| **D. Evidence classes are not interchangeable** | A candidate call in the first rare-variant pass had a genotype-validity problem | Read-level validation, before biological interpretation | Genotype validity before any other evidence class; dimensions kept separate; "unavailable" distinct from "rare"; no aggregate score |
| **E. GWAS harmonization** | An early carrier script was written to flag an effect allele only when it equaled the VCF ALT; it stopped on an unrelated error before writing output, so the rule produced no result. One source's `ref` column was not the genome reference. Schemas were assumed uniform. A verification query read the wrong field and returned a false zero during a proposed deletion of normalized-equivalent source records. | Schema inspection; reference-aware normalization; direct column inspection | Dosage of the harmonized effect allele; per-source schema notes; source observations retained when they normalize to the same allele |

Each case is reproduced on invented loci in the synthetic demonstrations: [A](../case_studies/case_a_allele_identity/README.md) · [B](../case_studies/case_b_callability/README.md) · [C](../case_studies/case_c_modality_boundaries/README.md) · [D](../case_studies/case_d_evidence_classes/README.md) · [E](../case_studies/case_e_gwas_harmonization/README.md).

## 6. Specialized loci and the HLA provenance boundary

Some loci, HLA among them, are structurally complex and are not resolved by generic short-variant processing of exome data. Three boundaries were enforced: a model-data mismatch closes a locus as no-call (the structural locus in §4.2); a call explained by paralog cross-mapping is removed from tool input; and a generic "unknown" is not the endpoint when a specialized source exists.

**HLA provenance.** The HLA typing was produced by a separate, earlier project and supplied as an input. This workflow did not generate, map, or type HLA. The typing entered at four points only:

1. Excluding HLA genes from the targeted panel.
2. Cross-checking the comparator assay's targeted HLA results.
3. Deferring HLA-region HIGH-consequence rows in the rare-variant layer.
4. Superseding PharmCAT's HLA "unknown" at synthesis.

A PharmCAT outside-call path for specialized-source results was planned but never executed; every PharmCAT run used only the reconstructed VCF. No HLA allele appears in this repository.

## 7. What I built and what I used

**Used: selected established tools and resources.** GATK 4.6.2.0 and Picard 3.4.0 (LiftoverVcf); UCSC liftOver and chain files; bcftools, samtools, and htslib 1.24; tabix; PharmCAT 3.4.0; SnpEff (GRCh37.87) and SnpSift; echtvar 0.2.4; ClinVar; gnomAD v3.1.2; AlphaMissense; dbSNP (NCBI Variation API and VCF); Ensembl GRCh37.87 annotation and REST API; GRCh37/hg19, GRCh38, and hs37d5 references; Reactome and KEGG; public trait-specific GWAS summary statistics. Non-public inputs: an independent clinical PGx assay report (comparator only) and HLA typing from a separate project.

**Built: the workflow logic connecting and auditing them.**
- Workflow orchestration, preprocessing and cleanup around the external tools, targeted extraction of the positions and regions each layer needed, and reporting.
- Panel assembly, tiering, and symbol and alias reconciliation; pathway-roster construction with provenance.
- Liftover accounting and allele-semantics tracking, including swap-aware adjudication and carried-allele classification.
- PGx input reconstruction: absent-site identification, reverse conversion, allele-specific read evidence for all ALTs, per-allele adjudication, the site-level gate, and leakage tests.
- Read-level validation and mapping-ambiguity adjudication; explicit no-call, review, and unresolved states.
- Rare-variant candidate classification, review-queue rules, and per-candidate adjudication.
- Evidence protocols frozen before genotype intersection; GWAS schema, allele, and effect-direction harmonization; ancestry-layer comparison; effect-allele dosage; descriptive signal blocking; reconciliation of the literature-defined and systematic layers.
- Checksummed freezes, versioned corrections, pre-freeze audits, and the integrated evidence synthesis.

None of the external tools was reimplemented. The project's contribution is how they were combined, checked, and bounded.

**Later synthetic demonstrations.** The programs in [`case_studies/`](../README.md#run-the-demonstrations) were written after the analysis to illustrate the five failure classes. They are not the historical workflow code, and the historical scripts are not distributed.
