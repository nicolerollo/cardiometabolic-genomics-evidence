# Case A: Allele identity during build conversion

**A coordinate that survives liftover has not necessarily kept its allele.**

This is a minimal, fully synthetic demonstration. Builds (`SYN-A`, `SYN-B`), contig (`syn1`), positions, alleles, read counts, and the sample ID are invented. Nothing here is derived from a real locus or a real genotype.

## Run it

Python 3.8 or later, standard library only.

```
python3 case_a_demo.py        # prints the report (identical to expected_output.txt)
python3 -m unittest -v        # 12 tests
```

## The setup

| File | What it represents |
|---|---|
| `fixtures/source_build_reads.tsv` | Allele-specific read counts at two sites in the **source build** (`SYN-A`), where the reads are aligned |
| `fixtures/conversion_record.vcf` | The same two sites converted to the **target build** (`SYN-B`), the build a downstream tool expects |

The conversion record is hand-written. It uses the INFO tags that GATK/Picard `LiftoverVcf` writes when run with `RECOVER_SWAPPED_REF_ALT=true`, `WRITE_ORIGINAL_POSITION=true` and `WRITE_ORIGINAL_ALLELES=true`: `OriginalContig`, `OriginalStart`, `OriginalAlleles` and `SwappedAlleles`. The tool is not run here. Its run options are described in the [Picard `LiftoverVcf` documentation](https://gatk.broadinstitute.org/hc/en-us/articles/360036363632-LiftoverVcf-Picard); this record only imitates the tool's output tags.

At both sites every read supports the source-build REF base:

| Site | Source (`SYN-A`) | REF / ALT in source | Reads | Target (`SYN-B`) | REF / ALT in target | `SwappedAlleles` |
|---|---|---|---|---|---|---|
| `SITE_CTRL` | `syn1:1200` | T / G | 30 T, 0 G | `syn1:1450` | T / G | no |
| `SITE_SWAP` | `syn1:2300` | C / A | 28 C, 0 A | `syn1:2550` | A / C | **yes** |

Both coordinates convert successfully. At `SITE_SWAP` the source-build REF base `C` is the target-build ALT, and the conversion says so.

In a variants-only VCF on the source build, neither site would appear, because the sample matches the source reference at both. That is why the reads are consulted at all.

## The failure

`adjudicate_naive` reasons: "every read supports the reference, so the genotype is homozygous reference." It uses the conversion record only for the coordinate. The `SwappedAlleles` flag is present in the record, but the code never reads it.

```
[3] Naive adjudication (swap status not read)
site        target      GT    encodes  state                              carried role   allele identity
SITE_CTRL   syn1:1450   0/0   T/T      read-supported reference           not recorded   PASS
SITE_SWAP   syn1:2550   0/0   A/A      read-supported reference           not recorded   FAIL carried C/C
```

At `SITE_SWAP` the target-build `0/0` means A/A. The sample carries C/C. The output looks clean: a valid coordinate, a valid genotype string, and a plausible state. It still asserts that the sample lacks an allele it carries. The control site passes, so the defect stays latent until a swapped site comes through.

## The correction

`adjudicate_swap_aware` treats the swap as part of the record's meaning:

1. It checks that the conversion record points back to the observed source position.
2. If `SwappedAlleles` is set, it requires the target REF/ALT to be exactly the source REF/ALT reversed, and `OriginalAlleles`, when present, to match the source.
3. If the alleles differ but no swap is reported, it refuses the record rather than guessing.
4. It records whether the carried base is the target-build REF or ALT (`carried role`). It then writes the genotype from that role:
   - carried base is the target-build REF → `0/0`, *read-supported reference*;
   - carried base is the target-build ALT → `1/1`, *swap-reconstructed non-reference*.

```
[4] Swap-aware adjudication (swap status carried forward)
site        target      GT    encodes  state                              carried role   allele identity
SITE_CTRL   syn1:1450   0/0   T/T      read-supported reference           REF            PASS
SITE_SWAP   syn1:2550   1/1   C/C      swap-reconstructed non-reference   ALT            PASS
```

REF and ALT are build-specific labels, not intrinsic properties of a biological allele.

```
Same biological allele, different build-specific role:

Source build SYN-A: C/C = REF/REF
Target build SYN-B: C/C = ALT/ALT

The carried allele has not changed. Its REF/ALT label has.
```

For a simple biallelic REF/ALT swap, the general genotype transformation exchanges allele indices (`0 ↔ 1`). This demonstration reconstructs the result from the carried base because that matches the historical Case A adjudication path.

## The invariant that catches it

`check_allele_identity`: decode the target-build genotype back into bases, using the target-build REF and ALT. The result must equal the bases observed in the source build. A coordinate check (`check_coordinate`) passes for both runs. The allele-identity check fails the naive run and passes the corrected one. The tests also confirm three refusals: reversed alleles with the swap flag dropped, a swap flag without reversed alleles, and `OriginalAlleles` that disagree with the source.

## How this relates to the case study

This is the allele-identity part of the project's evidence framework. In the original workflow, tool-required positions were converted between builds so that reads could be examined in the source build. The conversion reported its REF/ALT swaps correctly. The adjudication logic did not read that status, and swapped sites were written into the tool input as homozygous reference. The problem was found through discordance with an independent comparator assay after the primary output had been frozen. It was traced back to the conversion's own swap report. The correction was swap-aware adjudication, with carried-allele semantics recorded in later conversions. The earlier frozen output was kept.

`adjudicate_naive` is a clean-room reconstruction of that failure class. It is not the original code. The swap relation is symmetric, so a single site-level record represents the conversion in either direction.

## What this demonstration does not show

- It does not reimplement or test liftover. Chain files, strand flips, indels, reference-mismatch rejection and multiallelic records are out of scope.
- It does not model callability. Low depth, ALT signal and heterozygous evidence are refused, not adjudicated.
- It assumes an autosomal, diploid, biallelic SNV.
- It does not reproduce any real locus, gene, genotype or count, and it says nothing about how often swaps occur in real data.
- The swap-aware logic is the minimum needed to keep allele identity across a reported swap. It is not a general genotyping or adjudication method.
