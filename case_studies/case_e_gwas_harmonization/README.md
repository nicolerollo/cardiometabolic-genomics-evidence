# Case E: Harmonizing association evidence with a genotype

**A genome-wide association record is about one specific allele.** Before a genotype can be read against it, the record's effect allele has to be identified in the source's own terms, matched to the exact alleles of the genotype, and counted among the alleles actually called. Matching a position or an identifier is not enough, and neither is counting the VCF ALT.

Invariant: dosage is the number of copies of the aligned effect allele among the called alleles. If the allele pair or the genotype is unresolved, dosage is unavailable, never zero. The sign of an effect changes only when the allele it refers to changes. Nothing is added up across records.

Everything here is synthetic: the build and contig names (`SYNB1`, `synE`), positions, alleles, genotypes, marker identifiers, sources, traits, population layers, signal labels and effect values are invented. Nothing is derived from a real locus, genotype, study or result.

## Run it

Python standard library only, tested with Python 3.10. No network access and no external tools.

```sh
python3 case_e_demo.py        # prints the report (identical to expected_output.txt)
python3 -m unittest -v        # 61 tests
```

| File | What it represents |
|---|---|
| `fixtures/sources.tsv` | The two association sources: declared order, column schema, strand and direction convention |
| `fixtures/source_one.tsv`, `fixtures/source_two.tsv` | Association records whose columns mean different things |
| `fixtures/individual.tsv` | Three genotype records, each declaring whether its site is biallelic |
| `case_e_demo.py` | The harmonizer and report |
| `test_case_e.py` | Behavioral tests that change one input at a time |

## A column name is not a definition

The first source lists two alleles in columns called `ref` and `alt` and names the effect allele in `ea`. Its `ref` is not the genome reference.

```text
  SRC_1  order 1  strand plus  ref, alt = the two listed alleles (ref is NOT the genome reference); ea = effect allele
  SRC_2  order 2  strand plus  effect_allele, other_allele
```

Each source declares its schema, and a header that does not match stops the run.

## Study side first, without any genotype

Records are grouped by exact allele identity: build, contig, position and the unordered allele pair. Each group is aligned to one effect allele, taken from the record with the lowest observation ID in the first-ordered source that has that identity. IDs are compared as plain text, character by character, so `OBS_10` sorts before `OBS_2`. When a record reported the other allele, its sign is reversed along with the allele.

```text
  OBS_12  SYNB1 synE:620 {G,T}  TRAIT_A POP_A SIGNAL_B
          reported G +4  ->  aligned G +4  POSITIVE (anchor OBS_12)
```

```text
  OBS_22  SYNB1 synE:620 {G,T}  TRAIT_A POP_B SIGNAL_B
          reported T +5  ->  aligned G -5  NEGATIVE (anchor OBS_12)
```

Only then are population layers compared, and only for direction:

```text
  OBS_11 vs OBS_21  CONCORDANT
  OBS_12 vs OBS_22  DISCORDANT
```

Two records are assessed only when they share the exact allele identity, aligned allele, trait and direction convention, come from different population layers, and both carry a nonzero signed effect. A measured zero, a support-only record and an unsupported measure are each reported with their own reason. The discordant pair is kept and shown.

## Then the genotype: count the effect allele

```text
  OBS_11  S1 REF=A ALT=C GT=0/1
          genotype CALLED  ploidy 2  mapping MAPPED
          EFFECT_IS_REF  dosage 1  -> HARMONIZED_ASSOCIATION
  OBS_12  S2 REF=G ALT=T GT=1/1
          genotype CALLED  ploidy 2  mapping MAPPED
          EFFECT_IS_REF  dosage 0  -> HARMONIZED_ASSOCIATION
  OBS_13  S3 REF=C ALT=A GT=0/1
          genotype CALLED  ploidy 2  mapping UNRESOLVED (ALLELE_PAIR_MISMATCH)
          UNRESOLVED  dosage -  -> UNRESOLVED_ALLELE_MAPPING
```

- **S1.** The effect allele is the genome reference allele and the genotype is heterozygous: one copy.
- **S2.** The effect allele is the reference allele and the genotype is homozygous ALT: zero copies. The second layer reported the ALT allele, so both its sign and its dosage are expressed for the aligned allele.
- **S3.** The marker identifier and position agree, but the allele pair does not. The study record keeps its facts, the genotype remains a valid call, and no dosage is produced.

```text
  S1  'carrier only if effect == ALT': CARRIES_OTHER_ALLELE; effect-allele dosage: 1
  S2  counting ALT copies: 2; effect-allele dosage: 0
  S3  marker ID and position: same; allele pair: ALLELE_PAIR_MISMATCH; dosage: -
```

Ploidy here is the number of alleles in the call. It is not an inference about chromosome copy number.

## What the demonstration refuses to do

- A site declared multiallelic is out of scope, including a single split record that looks biallelic. The origin must be declared; it is never inferred.
- Alleles are not complemented, normalized or lifted over. An unmatched pair stays unmatched.
- A missing allele gives no dosage. No genotype record is neither a reference call nor a coverage statement.
- Records are never merged or deleted. Two representations may carry the same equivalence key; the key is an annotation and grants no match and no comparison.
- Signal labels are copied through. Records sharing one are not counted as independent evidence and their effects are not summed.

```text
No effects are added or counted across rows; no score, causal or individual-risk statement.
```

## How this relates to the case study

In the original analysis, an early carrier test flagged an effect allele only when it equaled the VCF ALT. That script stopped on an unrelated error before writing any output, so the rule produced no result; the S1 line shows what it would have mislabeled. Genotypes were then intersected as the dosage of the harmonized effect allele.

Other problems met during harmonization: one source's `ref` column was not the genome reference; source schemas had been assumed uniform; and a verification query read the wrong field and returned a false zero while a deletion of normalization-equivalent source records was being considered. The deletion was not made, and source observations were retained.

The original workflow also had limits that this example does not repair:

- The systematic common-variant universe was ascertained on carried ALT alleles, so an effect allele carried as homozygous reference was not represented by construction. Read-based recovery covered simple single-nucleotide variants only.
- External evidence was frozen before genotype intersection in the systematic layer only. The literature-defined layer was not genotype-blind.
- Correlated markers were grouped into descriptive physical blocks, which are not linkage-disequilibrium clumps.
- The significance threshold was fixed and was not relaxed for any population layer.

The explicit unresolved row, the declared site origin, the anchor rule and the per-pair comparison reasons are design features of this demonstration, not a description of the original code. Nothing here is original project code.

## What this demonstration does not show

- It is not a GWAS harmonization tool, a variant normalizer or a VCF parser.
- It does not convert genome builds (Case A), reconstruct genotypes from reads or variants-only files (Case B), assess mapping at difficult loci (Case C), or weigh association against other evidence classes (Case D).
- It does not handle multiallelic dosage, sex-chromosome ploidy, strand inference, imputation, linkage or meta-analysis.
- An aligned direction and a dosage are population-association context. They do not establish causality, a causal gene or individual risk, and no score is built.
