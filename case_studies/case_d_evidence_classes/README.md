# Case D: Evidence classes are not interchangeable

**Each kind of genomic evidence answers its own question.** A read-level check asks whether an allele is really present. A consequence annotation asks what the allele could do to a transcript. A population frequency, a computational prediction, a clinical-assertion record, a pharmacogenomic allele definition and a GWAS association each answer something else. A strong result in one class does not stand in for a missing or failed result in another.

Invariant: an observation is interpreted only within its own evidence class, and not at all once its genotype has failed technical validation; no class is converted into another, one observation counts once across layers, and nothing is summed into an aggregate. Only two observations here have read-level evidence; the others carry a call-record state that is labeled as such and is never presented as read-level validation.

Everything here is synthetic: the contig name (`synD`), positions, alleles, genes, reads, frequencies, predictor outputs, assertion records, pharmacogenomic records, traits, signal blocks and effects are invented. The sources are named generically (for example "mock missense predictor") and are not records from any real tool or database. Nothing is derived from a real locus, genotype or result.

## The question

Nine synthetic observations are evaluated by one program. It keeps every evidence class as a separate dimension and assigns a state per evidence layer (rare variant, pharmacogenomic, common variant). The question at each step is narrow: which class is allowed to decide this, and what does each other class not decide?

## Run it

Python 3.8 or later, standard library only. No network access and no external tools are needed.

```sh
python3 case_d_demo.py        # prints the report (identical to expected_output.txt)
python3 -m unittest -v        # 59 tests
```

## The setup

| File | What it represents |
|---|---|
| `fixtures/evidence.tsv` | Long format: one row per observation, record, evidence class, generic source, field and value. Classes: observation, call record, consequence, frequency, prediction, assertion join, assertion lookup, pharmacogenomic allele, association |
| `fixtures/read_evidence.tsv` | Abstract per-read records for D1 and D2 only: which allele the read supports, mapping quality, base quality at the site, and mismatches elsewhere in the read. These are teaching inputs, not alignments or tool output |
| `case_d_demo.py` | The evaluator and report |
| `test_case_d.py` | Behavioral tests that change one input at a time |

The fixture schema is closed. An unknown evidence class, field, source, state word, assertion classification or malformed number stops the program with an input error, so a combined score or weight cannot be slipped in through the data.

## Genotype validity is derived, and it comes first

Only D1 and D2 have per-read records. For them, admissibility is computed from those records under three toy teaching criteria:

```text
[1] Toy validity criteria (demonstration parameters, not clinical or historical thresholds)
  ALT fraction within 0.30 to 0.70
  mean ALT base quality no more than 10 below mean REF
  mean ALT mismatches elsewhere in the read no more than 2 above mean REF
  mapping quality is reported, never used to pass a criterion
```

These parameters make the example deterministic and readable. They are not recommendations and are not the criteria used in the original analysis.

```text
  D1      25    5      0.20   39.0 / 9.0   0.00 / 5.00  50/50  READ_QC_FAILED
       failed: ALT fraction 0.20 outside the toy heterozygous window 0.30 to 0.70
       failed: mean ALT base quality 9.0 is 30.0 below REF (toy limit 10)
       failed: mean ALT mismatches 5.00 exceed REF by 5.00 (toy limit 2)
  D2      24   12      0.50   39.0 / 39.0  0.00 / 0.00  50/50  READ_QC_ADMISSIBLE
```

D1's ALT reads are placed with the same high mapping quality as its REF reads, yet they are too few for a heterozygote, have much lower base quality at the site and carry more mismatches elsewhere. High mapping quality does not repair that. D2, its matched control, has the same predictor output and passes.

The other seven observations have no read records. Their validity is a declared call-record state, deliberately named so that it cannot be mistaken for a read-level result:

```text
  D3, D4, D5, D6, D7, D8, D9: CALL_RECORD_ACCEPTABLE_READ_QC_NOT_PERFORMED
    (declared call record only; no read-level review; not equivalent to READ_QC_ADMISSIBLE)
```

## A strong prediction does not rescue a failed genotype

```text
  D1  GENE_D01  synD:1040:G>A  heterozygous  layers: rare_variant
    validity      READ_QC_FAILED
    prediction    STRONG 0.91 (mock missense predictor; supporting only, never sets a state)
    -> rare_variant: NOT_INTERPRETED_GENOTYPE_VALIDITY_FAILED
         genotype not technically admissible
         no evidence class (prediction, frequency, assertion) is used to interpret this observation
         not a reference call: the observation is unresolved, not absent
```

D1 is observed-rare and strongly predicted, so neither frequency nor the predictor would hold it back. Read validity does. The prediction is still shown: a model output stays a model output, but it is not used to interpret an observation whose genotype is not admissible. `NOT_INTERPRETED_GENOTYPE_VALIDITY_FAILED` is a demonstration label. It says nothing about whether the allele is absent.

The converse is also tested. If D1's reads are edited to meet all three criteria, D1 proceeds to review, and its state is the same whether its predictor output is 0.0 or 1.0. Good reads make an observation admissible; they do not make it pathogenic.

## Each class answers its own question

**Prediction does not promote an uncertain classification.** D2 passes read review and has the same strong predictor output as D1:

```text
    assertion     automated join MATCHED uncertain_significance
    -> rare_variant: VUS_RETAINED
         exact-allele assertion of uncertain significance; kept uncertain
```

**Consequence severity is a screen, not a mechanism.** D3 has a HIGH consequence, but only on a non-principal transcript:

```text
    consequence   intronic LOW (principal transcript)
    consequence   truncating HIGH (non-principal transcript)
    -> rare_variant: NOT_ESTABLISHED_EXPLANATORY_IN_SCOPE
         HIGH consequence on a non-principal transcript only; principal transcript: intronic LOW
```

The HIGH annotation correctly brings D3 into review. Review does not accept it as gene-level mechanism. Extra transcript annotations never add observations.

**Unavailable is not rare. A blank lookup is not absence.** D4's allele could not be matched to the population panel, and the automated assertion join returned nothing:

```text
    frequency     UNAVAILABLE (demonstration threshold 0.005)
    -> rare_variant: REVIEW_REQUIRED
         frequency unavailable: not evidence of rarity
         assertion join BLANK: a lookup outcome, not evidence of absence
```

A blank join, a join that was not run and a lookup error are three different states. A missing frequency stays unavailable; a malformed one is an input error, never a zero.

**Assertions match the exact allele and keep their own classification.** D5's automated join was blank; a later per-item lookup found two records at the same position:

```text
    assertion     automated join BLANK
                  lookup synD:5040:G>C conflicting_pathogenicity_classifications (exact allele)
                  lookup synD:5040:G>T pathogenic (different allele, not a match)
    -> rare_variant: REVIEW_REQUIRED
         conflicting classifications preserved, not resolved by this demonstration
```

The pathogenic record is for a different allele at the same position, so it does not apply to D5. The exact-allele record is conflicting, and a conflicting classification is not read as pathogenic because the word appears inside it. Both the blank join and the later lookup stay in the record.

**Pharmacogenomic evidence is not disease evidence, in either direction.** D6 has a HIGH consequence in a pharmacogene, a defined no-function allele and an exact-allele likely benign assertion:

```text
    assertion     automated join MATCHED likely_benign
    pgx           allele function no_function; gene endpoint UNRESOLVED
    -> rare_variant: NOT_ESTABLISHED_EXPLANATORY_IN_SCOPE
         exact-allele benign or likely benign assertion
         discordant context kept: HIGH consequence on the principal transcript
    -> pgx: PGX_ALLELE_RELEVANT_GENE_UNRESOLVED
         allele function no_function: drug-response evidence, not disease evidence
         gene-level endpoint unresolved: one allele does not establish a diplotype or phenotype
```

D6's rare-variant state comes only from rare-variant evidence, here the benign assertion. The PGx record is not an input to that state, so it can neither support nor rule out a disease explanation. Removing, adding or changing a PGx record leaves the rare-variant interpretation exactly as it was; an exact pathogenic assertion on D6 moves its rare-variant state to review and leaves its PGx state unchanged.

**No rare-variant class silences another.** The rare-variant state is built from the consequence, frequency and assertion dimensions after each has been stated on its own. An exact pathogenic or likely pathogenic assertion on an admissible observation always leads to `REVIEW_REQUIRED`, never to a diagnosis and never to a negative, even when the HIGH consequence sits only on a non-principal transcript or the allele is observed-common; those facts are listed in the reasons as context. A conflicting assertion also leads to review, and an uncertain one stays `VUS_RETAINED`. A benign assertion closes the question within scope but keeps discordant evidence visible, as D6 shows above. Without an exact assertion, D3's non-principal HIGH consequence still ends `NOT_ESTABLISHED_EXPLANATORY_IN_SCOPE`.

**A difference is not automatically an error.** When a result is compared with an independent assay, a difference with no identified defect can be a legitimate method- or assay-specific difference. If an allele lies outside an assay's definition, that assay did not test that allele; this is neither a negative call nor evidence of a workflow defect. This demonstration contains no comparator record; the rule is stated here because it belongs with the others.

## One observation, two interpretations; one signal, not a sum

D7 has a pharmacogenomic record and an association record. It is one observation with one interpretation in each layer, not two pieces of independent evidence. Duplicating its records or reordering the fixture changes nothing.

```text
  D7: one observation, 2 interpretations (pgx, common_variant)
```

D8 and D9 are two association records in one signal block. The block label is supplied as input; building blocks is outside this case. A block counts once, and its effects are listed as supplied, never added:

```text
  TRAIT_X BLOCK_1: one signal; records D8 effect +0.06; D9 effect +0.04; effects listed, not summed
```

Every association state reads the same way:

```text
    -> common_variant: ASSOCIATION_CONTEXT_ONLY
         does not establish causality, a causal gene or individual risk
```

## The layer summary: a negative has a scope and can be premature

```text
  NOT_ESTABLISHED_EXPLANATORY_IN_SCOPE: D3, D6
  NOT_INTERPRETED_GENOTYPE_VALIDITY_FAILED: D1
  REVIEW_REQUIRED: D4, D5
  VUS_RETAINED: D2
  not assessed: structural and copy-number variation, repeat expansions, noncoding variation, positions without a call
  status: SCOPED_NEGATIVE_PENDING_REVIEW. No observation is established as an explanation, but a scoped
          negative is not yet supported: D4, D5 still require review.
```

The summary always states its scope, review coverage and what it does not assess. It reports a scoped negative only when no observation in the layer is still pending review; a test resolves D4 and D5 and checks that the status becomes `SCOPED_NEGATIVE` with the same scope and exclusions. D1 stays listed, with its validity state and reasons, even if its frequency is changed so that a frequency filter alone would drop it.

```text
  no field combines evidence classes; no score, burden, sign count or overall verdict
```

## The tests

Most tests change one input and check what may and may not move:

- D1's validity changes when, and only when, its read records are edited; each criterion can fail on its own; mapping quality never rescues it.
- Raising D1's predictor output to the maximum, adding a pathogenic assertion for its allele, or making it rarer leaves it not interpreted.
- Setting every predictor output to 0.0 or 1.0 changes no state anywhere.
- Removing D2's frequency, or giving it a missing marker, yields unavailable; a malformed value raises an input error.
- Blank, not-queried and lookup-error joins stay distinct; unknown or near-miss classification words are rejected.
- An exact pathogenic or likely pathogenic assertion added to a profile like D3's, or to an observed-common MODERATE profile, gives `REVIEW_REQUIRED` with the contrary facts kept as context; a conflicting assertion is not silenced by the transcript rule; an uncertain one stays uncertain; frequency never suppresses a pathogenic assertion; a failed genotype still blocks all of it.
- Removing, adding or changing a PGx record never changes a rare-variant interpretation, and an exact pathogenic assertion on D6 goes to review whether or not its PGx record is present, with its PGx state unchanged.
- Extra transcript annotations, duplicated records and reordered rows leave the observation count and the report unchanged.
- Adding a third record to a block leaves one signal, and every number in the report is an input value, a demonstration parameter or a value derived within one observation's read records.
- A field named like a score, weight or burden, added to any class, fails.
- The full report equals `expected_output.txt`, including when run from a clean copy with network access disabled.

## How this relates to the case study

In the original analysis, read-level validation during a first, unfrozen rare-variant pass identified a validity problem with a candidate call, before that call was interpreted biologically.

Technical validity comes before biological interpretation. When a genotype is not technically admissible, no prediction or database assertion can be used to interpret that observation. A model output remains a model output and an assertion remains an assertion about an allele; what fails is their use for that observation.

The rebuilt, frozen rare-variant table did not carry forward that earlier validity disposition. Carrying the validity state through every downstream step, as this demonstration does, is a stricter rule motivated by that gap. It was not fully implemented in the original analysis.

The other confusions this case guards against (missing frequency read as rarity, a blank lookup read as absence, a pharmacogenomic allele read as a disease explanation, one genotype counted twice, an association read as a cause, scores summed) were prevented by explicit rules in the workflow. These were not identified in the reviewed record as executed errors.

The evaluator, its states and every fixture were written for this demonstration. None of it is original project code, and the toy criteria are not the criteria used in the original analysis.

## What this demonstration does not show

- It is not a variant caller, read-validation tool, consequence annotator, frequency resource, predictor, assertion database, pharmacogenomic caller or GWAS method. Each is represented only by records it might produce.
- Its read criteria fit these synthetic reads and nothing else. It does not model mapping ambiguity or alternate alignments (Case C) or sites absent from a variants-only file (Case B).
- It does not convert genome builds or check allele identity across builds (Case A), and it does not harmonize effect alleles, determine carriage, compute dosages, compare ancestry layers or build signal blocks (Case E). Carriage and block labels are supplied.
- It does not adjudicate mechanism, inheritance or zygosity; observations that need that review stay `REVIEW_REQUIRED`.
- It makes no clinical, diagnostic, risk or prescribing statement, and it says nothing about how often these patterns occur in real data.
- It does not reproduce any real locus, gene, genotype, score, frequency, assertion, trait or count.
