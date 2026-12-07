# Evidence Framework

**Project:** Cardiometabolic Genomics & Evidence
**Companion documents:** [Methods](methods.md) · [Limitations and boundaries](limitations.md) · [Repository overview](../README.md)

The framework below is a public description of the rules the completed workflow applied. The five axes are an organizing frame for those rules, not a claim that the workflow ran as a five-axis state machine.

---

## 1. Five axes

| Axis | Question | Typical failure when skipped |
|---|---|---|
| **Allele identity** | Which exact allele, in which build, does the individual carry? | A coordinate converts cleanly while REF/ALT meaning inverts |
| **Callability** | Can these data support a statement at this site, for this allele? | Absence from a variants-only VCF read as reference |
| **Evidence class** | What kind of question does this evidence answer? | A predictor score or a GWAS association read as pathogenicity |
| **Validation** | Has the observation survived the checks its method requires? | A called genotype that is a mapping or sequencing artifact |
| **Terminal state** | What is the strongest endpoint the evidence supports? | A confident call manufactured to keep a pipeline moving |

A result does not move between axes by implication. Strong read support does not establish pathogenicity, and a pathogenic database assertion does not show that the individual's allele was called correctly.

**Weakest-link rule.** A conclusion is no stronger than the weakest required link: correct allele identity, sufficient callability, the appropriate evidence class, passed validation, and an honest terminal state.

## 2. Allele identity

A variant is identified by build, contig, position, REF, and ALT, and, for interpretation, by which allele the individual carries. Build conversion can move a coordinate correctly while inverting REF/ALT polarity, so that the target build's reference base is the source build's ALT. Annotating the target-build ALT then describes the wrong allele, and writing a target-build homozygous-reference genotype asserts that the individual lacks an allele they carry.

Rules applied after the Case A failure ([methods](methods.md#5-what-went-wrong-and-how-the-methodology-changed), §5):

1. A swap reported by the conversion tool is carried forward as an explicit allele-semantics field, never discarded.
2. Every converted candidate records whether the carried allele is the target-build ALT or the target-build REF.
3. REF-carried records are excluded from automated ALT annotation and adjudicated manually.
4. A coordinate carrying more than one allele is converted and mapped allele by allele, with provenance tags linking each converted allele to its source allele.
5. An rsID or coordinate match is not allele identity at multiallelic sites.

REF/ALT swaps appeared in the PGx reverse conversion, in both rare-variant passes, and in the common-variant universe.

## 3. Callability

A variants-only VCF records observed non-reference calls. A required site that is absent may be homozygous reference, uncovered, poorly mapped, filtered, or carry an allele the caller did not emit. Three propositions are kept separate:

| Proposition | Evidence required |
|---|---|
| The site is covered | Usable read depth at the position after mapping- and base-quality filtering |
| The evidence favors reference | Allele-specific evidence for the defined ALT favors the reference genotype. Low-level ALT observations do not by themselves establish a non-reference call; a concerning or representation-sensitive ALT signal is sent to review |
| It is safe to write a reference genotype | Adequate depth and reference-favoring evidence for **every** allele definition at the site, with no unresolved complex, structural, mapping, or review caveat |

Rules applied to the required PGx positions absent from the VCF:

- No absent site is converted to reference by default.
- Depth is necessary but not sufficient. Every read-supported reference state in the executed gate rests on allele-specific read evidence. Positions at the structural locus were closed as no-call at the gene level, without a per-position read call.
- Read evidence tests **every** defined ALT at a multiallelic site.
- A reference record is written for a physical site only when every allele definition at that site is read-supported reference. Validated non-reference states are reconstructed explicitly. Unresolved, review, and no-call sites stay missing.
- Low-depth sites stay no-call even when every read agrees.

## 4. Evidence classes

| Evidence class | What it answers | What it does not answer | Rule applied |
|---|---|---|---|
| Read-level genotype evidence | Is this allele present at this callable site in these reads? | Any biological effect | Required before other classes are interpreted for a questionable call |
| Consequence annotation | What could this allele do to a transcript? | Pathogenicity; gene-level mechanism when the severe consequence is on a non-principal transcript | Candidate generation and queue entry only |
| Population frequency | How common is this exact allele in reference populations? | Rarity when the allele could not be matched | "Unavailable" is its own state, never "rare" |
| Computational missense prediction | How damaging does a model predict a missense change to be? | Whether the genotype is real; disease causation | Supporting evidence only |
| Clinical-assertion database | What have submitters asserted for this allele and condition? | Absence of assertions, when the lookup returned nothing | Matching on the same normalized allele; a different allele at the same or a nearby position is not a match; conflicting and uncertain classifications preserved |
| PGx allele and phenotype | Expected drug-metabolism function from defined alleles | Disease risk; alleles outside the tool's definitions; structural loci | Valid only where the defining positions were callable |
| Specialized typing (HLA) | Typed alleles at a locus generic tools cannot resolve | Anything outside that locus | Supersedes a generic tool's "unknown" at that locus |
| GWAS association | Population-level association of an effect allele with a trait, in a given ancestry sample | Causality; individual risk; the causal gene | Oriented to the effect allele; correlated markers grouped, not counted; never summed |

No class is converted into another, and no aggregate score combines them.

### Rare/Mendelian interpretation rules

- Consequence severity is a review flag, interpreted with allele identity, transcript context, frequency, inheritance, mechanism, and zygosity.
- A computational prediction cannot rescue a genotype that fails read-level validation.
- A variant of uncertain significance stays uncertain; a predictor score does not promote it.
- A negative is scoped: it describes what was not established within the analyzed genes, variant classes, filters, and callability limits.

## 5. Common-variant harmonization rules

These are the rules of the frozen harmonization. Several were adopted after the Case E failures recorded in the [methods](methods.md#5-what-went-wrong-and-how-the-methodology-changed), §5.

- **Effect allele is explicit.** The source's effect allele is harmonized to the representation used for the individual. Carriage is the dosage of the harmonized effect allele computed from the genotype; VCF ALT is never assumed to be the effect allele, and the effect allele can be the individual's reference allele.
- **Source schemas are read, not assumed.** Column labels are interpreted from each source's documentation. In one source a column named `ref` was not the genome reference, its coordinates were on GRCh38, and the effect allele was a separate field. Per-file schemas are checked before concatenation.
- **Direction follows the harmonized allele.** REF/ALT-swapped source pairs are sign-reversed on harmonization.
- **Mismatches are normalized before judgment.** Apparent cross-ancestry allele mismatches were normalized against the reference: most proved to be different alleles, and a few were representation-equivalent.
- **Source observation is not biological allele.** Two source records that normalize to the same allele remain two source observations. A proposed deletion of such records was rejected, and every source association was kept in the frozen universe.
- **Ancestry context is retained.** Ancestry-matched and cross-ancestry evidence are separate layers compared for direction; direction-discordant variants are retained and flagged. The significance threshold is not relaxed to obtain evidence from an ancestry-matched source; each source's result is reported as it stands at the stated threshold.
- **Support is not direction.** A trans-ancestry Bayes factor is treated as support for association, not as evidence of direction.
- **Correlated markers are not independent events.** Rows in one physical signal are grouped into descriptive blocks, which are not LD clumps.
- **Trait specificity is retained.** Associations for different traits remain separate.
- **No home-made polygenic score.** Association rows are not summed into a risk score, sign count, or burden.
- **Selection precedes intersection.** In the systematic layer, rosters and evidence were frozen before genotype intersection, and the roster was not expanded afterward.

## 6. Validation

| Check | What it detects | Where used |
|---|---|---|
| Accounting identity (input = lifted + rejected) | Silent record loss in conversion | Build conversions |
| Allele conservation | An input allele dropped or duplicated by a transformation | PGx targeted genotyping and adjudication |
| Leakage and duplicate-coordinate tests | An unresolved site entering tool input; duplicate records | PGx input reconstruction |
| Count checks against known totals | Plausible-looking but wrong tables | Candidate extraction, artifact recovery, record-identity reconciliation |
| Read-level validation (pileup with quality filters, mismatch burden, alternate alignments) | Calls that are technical artifacts | PGx, rare-variant, and common-variant layers |
| Reference identity by uppercase-sequence MD5 | Reads decoded or checked against the wrong reference | CRAM-based read work |
| Freeze before external comparison | Results shaped by the comparator | PGx |
| Evidence frozen before intersection | Genotype-conditioned evidence selection | Systematic common-variant layer |
| Independent comparator | Defects invisible to internal checks | PGx |
| Pre-freeze audit with dependency re-hash | Inconsistent or unhashed dependencies at freeze | Synthesis |

**Validators can be wrong.** Validation logic was itself wrong at least four times: a reference-identity check reported a false mismatch because soft-masked sequence was hashed without uppercasing; a panel-overlap flag returned zero because a chromosome column was read as a gene symbol; a verification query returned a false zero because it read the wrong field; and a pre-freeze audit failed on a line break inside an audit string. A failed check is a disagreement to investigate, not permission to change evidence. A faulty validator is corrected and rerun, and the frozen artifact it was checking is not edited.

**Comparator independence.** In the recorded workflow, comparator-driven reconciliation began after the primary output was frozen. Whether the comparator report had been read earlier is not recorded. Discordance then triggered investigation of allele identity, read evidence, method scope, and representation rather than conformity; results were not edited to agree with the comparator. Agreement reached by fixing an identified defect shows the defect mattered. A difference with no identified defect can be a legitimate method- or assay-specific difference.

## 7. Terminal states

Public names are descriptive. The frozen private tables use their own labels; the mapping is kept in the private record.

| State | Layer | Meaning | Must not be read as |
|---|---|---|---|
| Read-supported reference | PGx | Allele-specific reads support reference for this allele definition | Reference inferred from VCF absence |
| Reconstructed non-reference | PGx | Non-reference state restored after a build-conversion swap was recognized | A call made by the original caller |
| Structural no-call | PGx | The allele definition lies in a structurally complex locus | Reference |
| Low-depth no-call | PGx, targeted | Too few usable reads, even if all agree | Weak evidence for either allele |
| Under review (complex allele or ALT signal) | PGx | An indel, complex allele, or unexplained ALT signal outside simple pileup | Resolved |
| Rejected observation | PGx | A call that failed read-level or mapping validation and was removed from tool input | A genotype |
| Unresolved gene | PGx | Defining positions not all callable; no diplotype | Normal function |
| REF-carried | Rare variant | The carried source allele is the target-build reference | Annotatable as the target-build ALT |
| Frequency unavailable | Rare variant | The allele could not be matched to the population resource | Rare |
| VUS retained | Rare variant | Uncertain significance; kept, not promoted | Explanatory or benign |
| Deferred to specialized source | Rare variant, PGx | Interpreted by specialized typing, not generic annotation | Negative |
| Scoped negative | Rare variant | Nothing established within a stated scope | Global negative |
| No usable coverage | Common variant | Locus not interpretable from these data | Absence of the effect allele |
| Outside frozen roster | Common variant | Not examined by design | Negative evidence |

Unresolved, no-call, deferred, and out-of-scope states are legitimate outcomes. Each layer was allowed to stop at its method boundary, and the synthesis carries these states forward rather than dropping them.

## 8. Synthesis rule

The synthesis places the layers side by side as separate dimensions. One genotype that appears in two layers is one observation with two interpretations. Negative, unresolved, and method-limited results stay visible. The layers are never converted into a single score, verdict, or implied diagnostic certainty.
