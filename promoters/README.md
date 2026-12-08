# Endogenous promoters for *Schizochytrium* sp. HS6 and strain #4

Candidate promoters for driving gene expression in HS6 and in its parental
strain #4, derived from six RNA-seq libraries and anchored on transcription
start sites estimated from read coverage.

**These are computational predictions. None has been tested in cells.** They are
published so the selection can be checked and reused, not as a validated parts
list. The manuscript describing HS6 is in preparation and has not been peer
reviewed; the genome assembly has not yet been deposited, so coordinates here
refer to an assembly without an accession and will need remapping once one
exists.

## What the selection optimises

Performance first: strong expression, stable across the six libraries, and
similar in both strains, so that a construct behaves the same way in parent and
mutant. Promoter **length is a tie-breaker, not a criterion** — shorter versions
are meant to be tested as a truncation series rather than assumed to work.

`perf_score` weights strength 60%, stability 25% and strain similarity 15%. It
is ranked **within** class, so a late-inducible promoter can top the overall
list despite a high CV. Compare within class, not across.

**56 genes** are expressed suitably in both strains — 50 constitutive and 6
late-inducible — of which **34 carry no reliability flag**.

### Strongest constitutive candidates

| gene | product | mean TPM | CV | promoter bp |
|---|---|---|---|---|
| g1020 | peptidyl-prolyl cis-trans isomerase | 2759 | 0.086 | 1500 |
| g5973 | cytochrome *c* oxidase subunit 6b-3 | 2087 | 0.115 | 1500 |
| g35 | ubiquitin-conjugating enzyme E2, 17 kDa | 1846 | 0.103 | 1500 |
| g227 | elongation factor 2 | 1605 | 0.110 | 1500 |
| g7001 | large ribosomal subunit protein P1 | 1144 | 0.081 | 1500 |
| g3711 | large ribosomal subunit protein eL28 | 1055 | 0.067 | 1388 |

### Late-inducible candidates

For staging expression into the lipid-accumulation phase. These span a wide
dynamic range — g1827 (dual-specificity phosphatase) goes from 173 to 929 TPM
between 20 h and 68 h. Also g4898, g11838, g7377 and g10467.

A concrete starting set of 12 promoters — seven constitutive, five inducible, at
most two per protein family, each with at least 1,000 bp of free upstream space
— is in [`cloning_round1_proposed.tsv`](cloning_round1_proposed.tsv).

## How the transcript starts were estimated

The BRAKER3 annotation is CDS-only, so a window taken upstream of the annotated
start codon still contains the 5'UTR. All six libraries were therefore mapped to
the assembly (HISAT2, stranded FR, splice sites from `braker.gtf`) and the
transcript 5' boundary estimated from coverage:

1. Strand-specific depth (read 1 = sense) summed over the six libraries, scaled
   to CPM.
2. From the start codon, walk upstream while depth stays at or above
   max(20% of median CDS depth, 0.3 CPM), stopping after 60 bp below threshold.
3. Where a supported intron (≥ 20 junction reads) ends at that boundary, jump to
   its donor side and continue, up to three introns. This recovers 5'UTR
   introns, which are common here.

Promoter sequence is then taken immediately 5' of the estimate, truncated at the
neighbouring gene, up to 1,500 bp. Code in [`code/`](code/).

## How robust the estimates are

Two checks, because the answer determines how much weight the calls carry.

**Library count.** Estimating from three libraries instead of six leaves 27 of
56 starts unchanged, shifts the rest by at most **23 bp**, and changes no
reliability flag and no ranking position. The estimates are not sensitive to
library count at this depth.

**Adapter trimming.** Alignment rates are 47–54% per library, because about 41%
of reads carry TruSeq adapter read-through — 56% of unaligned reads contain the
adapter against 0% of aligned reads. Trimming with fastp raises the rate by
about 5 points (WT 44 h: 50.1% → 55.5%; HS6 44 h: 47.3% → 52.2%) but barely
moves the calls: across all 219 candidates the median shift is **0 bp**, 97% are
within 25 bp, and only two genes move more than 100 bp. Among the 56 key genes
the largest shift is 32 bp and only one exceeds 25 bp; across the proposed
cloning round, nothing moves more than 12 bp. Full numbers in
[`trim_vs_untrim_summary.txt`](trim_vs_untrim_summary.txt).

So the untrimmed mapping is adequate for this purpose, and raw reads should
still be deposited untrimmed.

## Limitations

- **Coverage gives a 5' boundary, not a mapped cap site.** 5'RACE, long-read
  cDNA or CAGE is still the way to fix a true TSS. 41 of the 219 candidates have
  a poorly supported annotated start exon and are flagged rather than trusted.
- **One library per strain and time point** (20, 44, 68 h), so expression
  stability rests on three time points and two genotypes, without replicates.
- **The genome is compact**, roughly 3.8 kb per gene, so many candidates have a
  divergent upstream neighbour and the promoter may be bidirectional.
- **Expression comes from one condition**: 5-L batch fermentation in GYP medium
  with glucose. Behaviour under other media, in fed-batch, or carrying a
  transgene may differ.
- Most windows contain 1–4 type IIS sites and need domestication for Golden
  Gate; counts are in `cloning_round1_proposed.tsv`.
- Gene products are SwissProt best hits (E ≤ 1e-5); `NaN` means no hit.

## Suggested validation

Clone 1–1.5 kb of the top constitutive and inducible candidates in front of a
reporter, compare against a known promoter control, and measure activity at 20,
44 and 68 h in both #4 and HS6. Then use the truncation series to find the
minimal functional length, which expression data alone cannot give.

## Files

| file | contents |
|---|---|
| `key_promoters_final.tsv` | the 56 key genes ranked, with flags, free upstream space and recommended length |
| `key_promoters_both_strains.tsv` | the expression basis for those 56, before TSS anchoring |
| `cloning_round1_proposed.tsv` | proposed 12-promoter first round |
| `key_promoters_TSS_anchored_1500bp.fasta` | promoter sequence, 1.5 kb tier (53 records) |
| `key_promoters_TSS_anchored_1000bp.fasta` | 1 kb tier |
| `key_promoters_TSS_anchored_500bp.fasta` | 500 bp tier |
| `key_promoters_5UTR.fasta` | estimated 5'UTRs, introns included (41 records) |
| `tss_estimates_6libs.tsv` | per-gene transcript start estimate, all 219 candidates |
| `trim_vs_untrim_summary.txt` | the adapter-trim check |
| `code/` | `estimate_5utr.py` → `final_integrate.py` → `propose_cloning_round.py`; `compare_3lib_vs_6lib.py` for the robustness check |

Larger inputs — the assembly, annotation, BAMs and raw reads — are not in this
repository; see the root README.

## Reuse

Code in `code/` is MIT. The data files (`*.tsv`, `*.fasta`, `*.txt`) are
CC BY 4.0. RNA-seq accessions will be added after deposition; until then please
cite this repository and contact the authors if you intend to build on the
numbers, since they are pre-publication and may change.
