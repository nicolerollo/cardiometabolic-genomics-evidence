# Case B: Variants-only VCF and callability

**A site that is absent from a variants-only VCF is not automatically homozygous reference.**

This is a minimal, fully synthetic demonstration. The contig (`syn2`), its sequence, positions, alleles, reads and the sample ID are invented. Nothing here is derived from a real locus or a real genotype.

## The question

A variants-only VCF records observed non-reference calls. When a site a downstream tool requires is absent, three statements have to be kept apart:

1. **The site is covered.** There are enough usable reads at the position after mapping- and base-quality filtering.
2. **The evidence favors reference.** For one allele definition, the reads for its defined ALT favor the reference genotype.
3. **It is safe to write a reference genotype.** Statements 1 and 2 hold for **every** allele definition at the site, with nothing left unresolved.

Only the third allows a `0/0`. Absence from the VCF establishes none of them.

## Run it

Python 3.8 or later, standard library only.

```
python3 case_b_demo.py        # prints the report (identical to expected_output.txt)
python3 -m unittest -v        # 19 tests; one is skipped if samtools is not installed
```

Optional, with samtools on `PATH` (1.24 was used for the committed file):

```
bash make_read_evidence.sh    # rebuilds fixtures/read_evidence.pileup from the reads
python3 make_fixtures.py      # rebuilds the reference, reads, definitions and VCF
```

The committed pileup was generated with `samtools` 1.24, which is built on HTSlib. BCFtools is not used by this demonstration. Publications for these tools:

- Danecek P, et al. (2021). Twelve years of SAMtools and BCFtools. *GigaScience* 10(2):giab008. [doi:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008)
- Bonfield JK, et al. (2021). HTSlib: C library for reading/writing high-throughput sequencing data. *GigaScience* 10(2):giab007. [doi:10.1093/gigascience/giab007](https://doi.org/10.1093/gigascience/giab007)

## The setup

| File | What it represents |
|---|---|
| `fixtures/required_alleles.tsv` | The allele definitions a downstream tool requires: seven sites, eight definitions. One site has two defined ALTs. One definition is a one-base deletion. |
| `fixtures/variants_only.vcf` | The sample's variants-only VCF. It holds one observed call. The other six required sites are absent. |
| `fixtures/syn_ref.fa`, `fixtures/reads.sam` | An invented reference contig and single-end reads aligned to it |
| `fixtures/read_evidence.pileup` | `samtools mpileup` output at the six absent sites, with minimum mapping and base quality of 20 |
| `make_fixtures.py`, `make_read_evidence.sh` | The scripts that produce the fixtures and the pileup |

A required site that is absent may be homozygous reference. It may also be uncovered, filtered, or carry an allele the caller did not emit. In this synthetic setup, the read evidence is what distinguishes these states:

```
[2] Read evidence at absent sites (samtools mpileup, MAPQ >= 20, base quality >= 20)
site           depth   def    ALT   ALT reads  fraction   bases observed
SITE_REF       32      DEF02  T     1          0.031      C:31 T:1
SITE_LOWFRAC   40      DEF03  C     6          0.150      C:6 T:34
SITE_MULTI     36      DEF04  G     0          0.000      A:31 C:5
                       DEF05  C     5          0.139
SITE_REPEAT    34      DEF06  -T    7          0.206      A:34
SITE_LOWDP     6       DEF07  T     0          0.000      G:6
SITE_NOCOV     0       DEF08  A     0          0.000      none
```

`SITE_REPEAT` is a run of seven T after an A. At base level every read shows the reference A at the anchor position. Seven of the 34 reads carry a one-base deletion in the run, which samtools reports as `-1T` next to the anchor base.

Two thresholds are used. They are demonstration values, not recommendations:

- **Usable depth of at least 10 reads.** Below that, the definition is a low-depth no-call even if every read agrees.
- **ALT signal at an ALT fraction of at least 0.05.** At `SITE_REF`, one read in 32 carries T. This demo treats it as noise, so the evidence still favors reference.

## The failures

Three shortcuts each write reference genotypes that the reads do not support.

**Absent means reference.** Every absent site becomes `0/0`. Nothing is examined.

```
[3] Rule absent_as_reference: every absent site is written as reference
site           GT    states                                                    reference
SITE_REF       0/0   DEF02 not examined                                        supported
SITE_LOWFRAC   0/0   DEF03 not examined                                        UNSUPPORTED
SITE_MULTI     0/0   DEF04 not examined; DEF05 not examined                    UNSUPPORTED
SITE_REPEAT    0/0   DEF06 not examined                                        UNSUPPORTED
SITE_LOWDP     0/0   DEF07 not examined                                        UNSUPPORTED
SITE_NOCOV     0/0   DEF08 not examined                                        UNSUPPORTED
Reference records written: 6; unsupported by the read evidence: 5; defined ALTs tested: 0/7, duplicated: 0 (FAIL allele conservation)
```

**Depth alone.** Coverage is checked, alleles are not. This rule correctly withholds the two poorly covered sites. It still writes `0/0` over a site with ALT reads, a multiallelic site with reads for its second ALT, and a repeat with deletion reads.

```
[4] Rule depth_only: reference if usable depth >= 10
site           GT    states                                                    reference
SITE_REF       0/0   DEF02 depth 32 >= 10                                      supported
SITE_LOWFRAC   0/0   DEF03 depth 40 >= 10                                      UNSUPPORTED
SITE_MULTI     0/0   DEF04 depth 36 >= 10; DEF05 depth 36 >= 10                UNSUPPORTED
SITE_REPEAT    0/0   DEF06 depth 34 >= 10                                      UNSUPPORTED
SITE_LOWDP     .     DEF07 depth 6 < 10                                        -
SITE_NOCOV     .     DEF08 depth 0 < 10                                        -
Reference records written: 4; unsupported by the read evidence: 3; defined ALTs tested: 0/7, duplicated: 0 (FAIL allele conservation)
```

**One ALT per site.** The evidence is allele-specific, but only the first defined ALT at each site is tested. At `SITE_MULTI` the first ALT (G) has no reads and the second (C) has five, so the site is written as reference.

```
[5] Rule first_alt_only: allele-specific evidence, first defined ALT per site only
site           GT    states                                                    reference
SITE_REF       0/0   DEF02 read-supported reference                            supported
SITE_LOWFRAC   .     DEF03 ALT-signal review                                   -
SITE_MULTI     0/0   DEF04 read-supported reference; DEF05 not tested          UNSUPPORTED
SITE_REPEAT    .     DEF06 complex-allele review                               -
SITE_LOWDP     .     DEF07 low-depth no-call                                   -
SITE_NOCOV     .     DEF08 low-depth no-call                                   -
Reference records written: 2; unsupported by the read evidence: 1; defined ALTs tested: 6/7, duplicated: 0 (FAIL allele conservation)
```

Each output looks clean: a valid coordinate, a valid genotype string, and no error. The first-ALT failure appears only at a multiallelic site, so it stays latent until one comes through.

## The correction

`allele_specific` tests every defined ALT at every absent site. Each allele definition gets an explicit state: read-supported reference, ALT-signal review, complex-allele review or low-depth no-call. A site-level gate then decides what is written: `0/0` only if **every** allele definition at the site is read-supported reference. Everything else stays missing.

The gate also refuses a set of allele states that does not cover every definition at the site exactly once, so allele completeness is part of the gate rather than a separate check. The one-ALT shortcut cannot use this gate; it uses `gate_examined_states`, which accepts whatever states it is given.

```
[6] Rule allele_specific: every defined ALT tested, then the site-level gate
site           GT    states                                                    reference
SITE_REF       0/0   DEF02 read-supported reference                            supported
SITE_LOWFRAC   .     DEF03 ALT-signal review                                   -
SITE_MULTI     .     DEF04 read-supported reference; DEF05 ALT-signal review   -
SITE_REPEAT    .     DEF06 complex-allele review                               -
SITE_LOWDP     .     DEF07 low-depth no-call                                   -
SITE_NOCOV     .     DEF08 low-depth no-call                                   -
Reference records written: 1; unsupported by the read evidence: 0; defined ALTs tested: 7/7, duplicated: 0 (PASS allele conservation)
```

`SITE_MULTI` stays missing even though one of its definitions is read-supported reference, because the other is not. The tool input is the observed VCF call plus the one written reference record. The five unresolved sites stay missing (report section [7]).

```
[8] Summary
absent_as_reference  reference written 6/6; unsupported 5; ALTs tested 0/7
depth_only           reference written 4/6; unsupported 3; ALTs tested 0/7
first_alt_only       reference written 2/6; unsupported 1; ALTs tested 6/7
allele_specific      reference written 1/6; unsupported 0; ALTs tested 7/7
```

## The checks that catch it

- `check_reference_write`: a written `0/0` must have usable depth of at least 10 and no ALT signal for every defined ALT at the site. It fails five sites under the first rule, three under the second and one under the third. It passes the corrected rule.
- `check_allele_conservation`: every defined allele must be tested exactly once; a missing or duplicated test fails it. It is the only check that flags the one-ALT-per-site rule without looking at reads: 6 of 7 defined ALTs were tested.

Together they test the third statement in [The question](#the-question) against any rule's output.

## How this relates to the case study

This is the callability part of the project's evidence framework. In the original workflow, nearly all positions required by the pharmacogenomic tool were absent from the variants-only VCF. Writing absent sites as reference was rejected at design review. Depth alone was not enough: at positions that met the depth threshold, allele-specific evidence showed low-fraction ALT signal or indel evidence at a repeat, and a depth-only rule would have overwritten either with `0/0`. The first constrained genotyping pass tested one ALT per multiallelic site. An allele-conservation test caught it. The revised method used allele-specific evidence for every defined ALT, a site-level gate, and left unresolved sites missing.

`absent_as_reference`, `depth_only` and `first_alt_only` are clean-room reconstructions of those shortcuts. They are not the original code.

## What this demonstration does not show

- It is not a callability model. It does not estimate genotype likelihoods, model sequencing error, or decide when an ALT signal is real. Review states end the demonstration; they are not resolved here.
- It does not cover build conversion (Case A), structurally complex or paralogous loci (Case C), or non-diploid contigs.
- It treats only SNVs and simple anchored indels. Complex alleles are refused.
- The reads are idealized: uniform quality, unique mapping and no strand or position bias.
- It does not reproduce any real locus, gene, genotype or count, and it says nothing about how often these patterns occur in real data.
