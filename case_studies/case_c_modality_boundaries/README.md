# Case C: Specialized loci and data-modality boundaries

**A method that completes is not automatically interpretable.** When the data violate the method's assumptions, or the locus exceeds what the method can resolve, the honest result is a no-call, a rejected observation or a deferral, not a genotype.

Invariant: a completed method that fails its boundary does not have its own output promoted to a genotype, copy number or implied reference. Another admissible method can still resolve the locus, as the specialized source does at `TYPED_LOCUS` below.

Everything here is synthetic: the contig (`syn3`), its sequence and paralogous copy, positions, alleles, reads, the caller record, the typing labels and the sample ID are invented. Nothing is derived from a real locus, genotype or typing result.

## The question

Three kinds of output can look finished and still not answer the biological question:

1. **A specialized caller completes, but its model does not fit the data.** The run exits cleanly and reports numbers. Whether they mean anything depends on whether the input is the kind of data the model assumes.
2. **A short-variant call passes, but its ALT reads are better explained by mapping ambiguity.** The genotype is syntactically valid and the reads are real, but their pattern is consistent with sequence from a paralogous copy aligned at the locus.
3. **A generic tool reports "unknown" at a locus it cannot resolve.** That is the tool's own limit. When a specialized source for the locus exists, it supersedes the "unknown" at that locus; when none exists, the locus stays unresolved.

## Run it

Python 3.8 or later, standard library only.

```
python3 case_c_demo.py        # prints the report (identical to expected_output.txt)
python3 -m unittest -v        # 20 tests; one is skipped if samtools is not installed
```

Optional, with samtools on `PATH` (1.24 was used for the committed file):

```
bash make_read_evidence.sh    # rebuilds fixtures/read_evidence.pileup from the alignments
python3 make_fixtures.py      # rebuilds every other fixture
```

The committed pileup was generated with `samtools` 1.24, which is built on HTSlib. BCFtools is not used by this demonstration. Publications for these tools:

- Danecek P, et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience* 10(2):giab008. [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008)
- Bonfield JK, et al. (2021). HTSlib: C library for reading/writing high-throughput sequencing data. *GigaScience* 10(2):giab007. [doi:10.1093/gigascience/giab007](https://doi.org/10.1093/gigascience/giab007)

## The setup

| File | What it represents |
|---|---|
| `fixtures/structural_caller_record.tsv` | A hand-written record of one run of a structural-locus caller at `STRUCT_LOCUS`: its output, not a caller |
| `fixtures/syn_ref.fa` | An invented contig. A 121-base target segment around `PARALOG_SITE` has a copy elsewhere that differs from it at seven fixed positions |
| `fixtures/reads.sam` | Single-end alignments with `NM` (mismatches) and `XA` (alternate hits); the read group records the input modality. Sequences, `NM` and `XA` counts are consistent with the reference; MAPQ is assigned by a stated rule in `make_fixtures.py`, not computed by an aligner |
| `fixtures/observed_calls.vcf` | The sample's variants-only VCF: two heterozygous calls, both `PASS` |
| `fixtures/read_evidence.pileup` | `samtools mpileup` at both calls (minimum mapping and base quality 20), with each read's name, MAPQ, `NM` and `XA` |
| `fixtures/generic_tool_results.tsv` | A generic short-variant tool's result at `STRUCT_LOCUS` and `TYPED_LOCUS`: unknown at both |
| `fixtures/specialized_sources.tsv` | One external specialized typing record for `TYPED_LOCUS`, from a separate project, with invented labels |

Each input is read two ways. `face_value` uses every completed output as reported. `boundary` admits an output only if the method's preconditions hold at that locus.

## Boundary 1: the model does not fit the data

```
[2] STRUCT_LOCUS: the structural caller completed
  boundary checks
    yes  run completed
    NO   model assumes whole-genome sequencing; input is synthetic exome capture
    NO   genotype reported
  QC symptoms shown, not used as criteria: total copy number 11; warning 'uneven coverage; copy-number calls may be unreliable'
  state: structural no-call. A mean depth of 120 at the locus does not repair a model-data mismatch.
```

The admission check has three conditions: the run completed, the input is the kind of data the model assumes, and a genotype was reported. Completion is necessary but not sufficient, and a missing genotype is never promoted into one. This caller's model is built for whole-genome data and the alignment header shows exome capture, so its output is not admitted however cleanly the run finished. The conspicuous copy number and the warning are the symptoms that draw attention to the record; the demonstration does not judge whether a copy number is plausible. High local depth does not help, because the problem is the fit between this model and this input. None of this is a claim about copy-number methods designed for exome data.

`face_value` reports the copy number and reads the missing genotype as "no variant", which implies reference function. `boundary` records a structural no-call and uses neither. Tests confirm that a genotype from a violated model is not admitted, that a failed run is not admitted, and that a completed run with matching modality and a genotype is admitted, so the boundary is a condition, not a blanket refusal.

## Boundary 2: real reads, ambiguous placement

```
[3] Read evidence at the observed heterozygous calls (samtools mpileup, MAPQ >= 20, base quality >= 20)
site           depth  ALT  fraction  ALT strands  mean MAPQ  other mismatches  alternate hits
                                     fwd/rev      REF/ALT    per read, REF/ALT REF / ALT
UNIQUE_SITE       40   20     0.500  10/10        60/60      0.0/0.0           0/20 / 0/20
PARALOG_SITE      59   11     0.186  6/5          60/27      0.0/2.0           40/48 / 11/11
UNIQUE_SITE: reads over the site at any MAPQ 40, carrying ALT 20; after the MAPQ filter 40, carrying ALT 20
PARALOG_SITE: reads over the site at any MAPQ 62, carrying ALT 14; after the MAPQ filter 59, carrying ALT 11
```

At `PARALOG_SITE` the quality filter removes three ALT reads and leaves the signal: 11 high-quality ALT reads on both strands, at a fraction well below what a heterozygote predicts, with lower MAPQ and two extra mismatches each. Alternate hits alone do not decide it: 40 of the 48 reference-supporting reads also have one, because the segment is duplicated.

In this synthetic example, the decisive pattern is that the extra mismatches are linked and are consistent with the other copy:

```
[4] Linked mismatches and the paralogous copy
UNIQUE_SITE: no mismatch shared by ALT reads; ALT reads with an alternate hit: 0/20
PARALOG_SITE: mismatches shared by at least 80% of ALT reads at 1383, 1424; REF reads carrying them: 0/48
              ALT reads whose site and linked bases equal the reference at their alternate hit: 11/11
```

Every ALT read carries the same two additional differences, no reference-supporting read carries them, and at the site and both linked positions the ALT reads match the paralogous copy's reference. Elsewhere they match the target, so they are not copies of the paralog reference: the signature is paralog-consistent, not proof of where the reads physically came from. Mapping ambiguity explains the ALT signal better than a heterozygous genotype does, so `PARALOG_SITE` becomes a rejected observation, kept out of the tool input and not rewritten as reference. `UNIQUE_SITE`, with balanced, clean ALT reads and no alternate hits, is kept. A sub-heterozygous fraction without such a signature goes to review instead (tested), because an unexplained ALT signal is evidence for neither genotype.

Two demonstration parameters make the example deterministic. They are not recommendations or reconstructed historical criteria: an ALT fraction of 0.30 to 0.70 is treated as consistent with a heterozygote, and a mismatch is "linked" if at least 80% of ALT reads carry it.

## Boundary 3: a generic "unknown" is not the endpoint

```
rule boundary
  STRUCT_LOCUS  unresolved (structural no-call; copy number and genotype not used; no specialized result available)
  PARALOG_SITE  no genotype (rejected observation: mapping ambiguity); kept out of tool input, not written as reference
  UNIQUE_SITE   0/1 C>T (observed call, read evidence consistent)
  TYPED_LOCUS   SYN-A / SYN-B (deferred to specialized source; generic result 'unknown' retained as that tool's own result)
  tool input: UNIQUE_SITE
```

At `TYPED_LOCUS` the specialized source supersedes the generic result, with its provenance stated, and the generic result is kept as that tool's own output. The source resolves no other locus, and a record without a typed result supersedes nothing (tested). At `STRUCT_LOCUS` the specialized method was the structural caller, which failed its own boundary, so nothing supersedes the generic `unknown`: the locus stays unresolved, not "normal". `SYN-A / SYN-B` are invented placeholders and follow no real allele nomenclature.

## The checks that catch it

```
[7] Checks
rule face_value
  no_forced_result        FAIL: STRUCT_LOCUS: COPY_NUMBER endpoint from a failed method
  rejected_observation    FAIL: PARALOG_SITE: rejected observation: mapping ambiguity in tool input; PARALOG_SITE: reported as a genotype
  specialized_precedence  FAIL: TYPED_LOCUS: specialized source EXT-TYPING-01 not used
rule boundary
  no_forced_result        PASS
  rejected_observation    PASS
  specialized_precedence  PASS
```

- `check_no_forced_result`: a locus whose method failed its boundary ends unresolved, without that method's output or an implied reference.
- `check_rejected_observation`: a call rejected or under review is not in the tool input and is not reported as a genotype.
- `check_specialized_precedence`: an admissible specialized source is used at its locus, and only there.

Every face-value output looks finished: exit code 0, a number, a valid genotype string, a clean "unknown". None of the three failures raises an error.

## How this relates to the case study

In the original workflow, exome data were delivered as a variants-only VCF plus aligned reads, and pharmacogenomic loci were processed by a generic tool on a reconstructed input. Three boundaries were enforced at loci that exome short-variant processing cannot resolve:

- **A structurally complex pharmacogene.** A specialized structural caller completed on the exome reads but returned an implausible total copy number and no genotype. The caller's depth model is built for whole-genome data, and the alignment header confirmed exome capture. The locus was closed as no-call with a QC record, its positions were handled by that locus-level no-call instead of per-position read calls, and its endpoint stayed unresolved. The caller itself declined to report a genotype; the risk was in reading its copy number, or its missing genotype, as a result.
- **A paralog-adjacent call.** A heterozygous call passed by the variant caller was in the generic tool's input when the primary output was frozen. A later comparison with an independent assay led to a read-level review: a low ALT fraction, ALT reads with a recurrent mismatch pattern, and alternate alignments to a homologous region, which together pointed to cross-mapping rather than a germline heterozygote. The call was removed from the input, preserved in a mapping-ambiguity QC table, and the output was rerun. That review was done by inspecting the reads, not by the thresholds used here.
- **HLA.** The generic tool reported HLA as unknown; it was never given outside calls. HLA typing produced by a separate earlier project superseded that result at synthesis, with its provenance stated. This workflow did not generate, map or type HLA, and no HLA allele appears in this repository.

`face_value` is a clean-room reconstruction of taking each output as reported. `boundary`, the checks and every fixture were written for this demonstration. None of it is original project code.

## What this demonstration does not show

- It is not a structural-variant or copy-number caller, a paralog resolver or a typing method. The structural caller and the specialized typing are represented only by their outputs.
- It does not judge whether a copy number is plausible, and it says nothing about copy-number methods designed for exome data.
- It does not decide when an ALT signal is real in general. Its thresholds fit these synthetic reads and nothing else.
- The paralogous copy is in the same orientation as the target and fully present in the reference. Inverted copies, copies missing from the reference and gene conversion are not modeled.
- MAPQ values are assigned, not produced by an aligner, and the reads are idealized: single-end, uniform base quality, no duplicates.
- It does not cover build conversion (Case A), callability of absent sites (Case B) or non-diploid contigs.
- It does not reproduce any real locus, gene, genotype, copy number, typing result or count, and it says nothing about how often these patterns occur in real data.
