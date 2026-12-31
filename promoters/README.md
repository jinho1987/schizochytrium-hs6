# Endogenous promoters for *Schizochytrium* sp. HS6 and strain #4

*[한국어 요약 / Korean](ko/) — 번역본이며, 수치가 다를 경우 이 영문 페이지가 기준입니다.*

Candidate promoters for driving gene expression in HS6 and in its parental
strain #4, derived from six RNA-seq libraries and anchored on transcription
start sites estimated from read coverage.

**These are computational predictions. None has been tested in cells.** They are
published so the selection can be checked and reused, not as a validated parts
list. The manuscript describing HS6 is in preparation and has not been peer
reviewed; the genome assembly has not yet been deposited, so coordinates here
refer to an assembly without an accession and will need remapping once one
exists.

## Start here

| | |
|---|---|
| **The sequences** | [`SEQUENCES.md`](SEQUENCES.md) — every file, what is in it, which to use |
| **What to order** | [`ORDER_MANIFEST.md`](ORDER_MANIFEST.md) — one consolidated list, 36 fragments, with the fresh-order and top-up paths kept apart |
| **How to test them** | [`VALIDATION_PROTOCOL.md`](VALIDATION_PROTOCOL.md) — read *At a glance* first |
| **한국어** | [`ko/`](ko/) |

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

## How the search was designed

1. **Candidates from RNA-seq.** Six libraries (WT and HS6 at 20, 44 and 68 h) give expression (TPM), the coefficient of variation across libraries and the HS6-vs-WT difference (DESeq2 and log2 ratios). Genes fall into two classes: *constitutive* (high TPM, low CV, no strain effect) and *late-inducible* (rising from 20 to 68 h). The first shortlist had 219 genes in tiers.
2. **Both-strain filter.** Only genes expressed at a similar level in #4 and HS6 are kept, so a construct should behave alike in parent and mutant. This leaves 56 genes (50 constitutive, 6 late-inducible). Example: EF-1α is lower in HS6 (log2 -0.86), so it is not a safe choice.
3. **Transcript starts.** The BRAKER annotation has coding sequence only, so the 5'UTR and the transcript start are unknown. Reads were mapped to the assembly (HISAT2, strand-specific, six libraries) and each start was estimated from read coverage, bridging 5'UTR introns and moving to the first well-supported exon when the annotated start has little read support. An adapter-trim test on two libraries moved the estimates by a median of 0 bp, and six libraries instead of three moved them by at most 23 bp.
4. **Ranking.** `perf_score` combines strength (60%), stability (25%) and strain similarity (15%) within class. Promoter length is not scored: the promoter is the native sequence upstream of the estimated start, up to 1,500 bp and never into the neighbouring gene. Shorter versions are tested later as a truncation series.
5. **Flags.** Each gene is flagged for a poorly supported start exon, less than 500 bp of free space, transcript signal reaching the upstream gene, or a bridged 5'UTR intron. 34 genes carry no flag. The table also records the upstream neighbour (divergent or tandem) and type IIS cloning sites.
6. **First round.** 12 promoters (7 constitutive, 5 late-inducible), at most two per protein family and at least 1,000 bp of free upstream space.

**What this cannot show.** Expression strength is inferred from RNA-seq, not measured in a promoter assay; transcript starts are coverage-based estimates, not 5'-end sequencing; the inducible class rests on three time points. Every promoter needs a reporter test in both strains.

### Strongest constitutive candidates

| gene | product | mean TPM | CV | promoter bp | upstream neighbour | type IIS |
|---|---|---|---|---|---|---|
| g1020 | peptidyl-prolyl cis-trans isomerase | 2759 | 0.086 | 1500 | divergent | 0 |
| g5973 | cytochrome *c* oxidase subunit 6b-3 | 2087 | 0.115 | 1500 | tandem | 1 |
| g35 | ubiquitin-conjugating enzyme E2, 17 kDa | 1846 | 0.103 | 1500 | tandem | 4 |
| g227 | elongation factor 2 | 1605 | 0.110 | 1500 | tandem | 2 |
| g7001 | large ribosomal subunit protein P1 | 1144 | 0.081 | 1500 | divergent | 2 |
| g3711 | large ribosomal subunit protein eL28 | 1055 | 0.067 | 1388 | divergent | 0 |

### Promoter geometry: read the `upstream_neighbour` column before cloning

`perf_score` ranks expression only. It says nothing about what else is in the
region you would amplify, and that is a separate question:

- **tandem** — the upstream neighbour points the same way, so the region in
  front of the gene is that neighbour's 3' end. The promoter is this gene's
  alone and drives transcription in one direction.
- **divergent** — the upstream neighbour is head-to-head on the opposite strand.
  The intergenic region then carries **both** promoters and may act
  bidirectionally, so a construct can produce an antisense transcript as well as
  the intended one.

Divergent is not a defect; a bidirectional region is useful for driving two
genes from one fragment. But for a clean single-direction construct, prefer
tandem. Of the 34 unflagged candidates, 18 are tandem (15 constitutive, 3
inducible), so there is no shortage of unidirectional options — the
highest-expressing ones simply happen to be divergent.

Best unidirectional constitutive promoters:

| gene | product | mean TPM | floor TPM | CV | promoter bp | type IIS |
|---|---|---|---|---|---|---|
| g5973 | cytochrome *c* oxidase subunit 6b-3 | 2087 | 1844 | 0.115 | 1500 | 1 |
| g227 | elongation factor 2 | 1605 | 1348 | 0.110 | 1500 | 2 |
| g35 | ubiquitin-conjugating enzyme E2 | 1846 | 1636 | 0.103 | 1500 | 4 |
| g7110 | large ribosomal subunit protein uL6 | 774 | 709 | **0.074** | 1500 | **0** |
| g14250 | large ribosomal subunit protein eL27 | 757 | 655 | 0.115 | 1500 | **0** |

`g7110` is worth noting: tandem, the tightest CV of the unidirectional set, a
full 1.5 kb available and no type IIS sites to domesticate, at the cost of
roughly a third of g5973's expression.

### What to actually order

The TSS-anchored FASTAs run right up to the neighbouring gene's CDS. That is the
maximum native sequence available, but it is usually not what you want in a
plasmid: for a divergent neighbour the far end of the fragment is the
neighbour's own promoter, and for a tandem one it is the neighbour's
terminator. Three trimmed variants are therefore provided, all anchored on the
same estimated TSS:

| file | what it is | records |
|---|---|---|
| `key_promoters_trimmed.fasta` | promoter only, boundary pulled back from the neighbour | 51 |
| `key_promoters_promUTR_genomic.fasta` | trimmed promoter + native 5'UTR, introns retained | 38 |
| `key_promoters_promUTR_spliced.fasta` | the same with the 5'UTR intron removed | 38 |

The trim rules, upstream of the gene's own estimated TSS:

- **divergent, neighbour TSS estimated** — stop 100 bp short of the neighbour's
  TSS. Only one candidate's neighbour is itself in the estimate table, so this
  rule fires once.
- **divergent, neighbour TSS unknown** — reserve 300 bp from the neighbour's CDS
  edge (26 candidates).
- **tandem** — reserve 250 bp for the neighbour's terminator (29 candidates).

**The 300 and 250 bp figures are conventions, not measurements.** Only the
100 bp clearance from a measured neighbour TSS rests on data here. Everything is
capped at 1,500 bp and omitted below 300 bp, which drops five candidates
(`g10839`, `g9184`, `g278`, `g6082`, `g13935`) — four of them already flagged as
unreliable. For the twelve proposed promoters the trim costs nothing: all but
`g3711` (1,088 bp), `g10972` (1,074 bp) and `g7377` (786 bp) still reach the
full 1.5 kb.

Pick the **genomic** fusion to keep the native 5'UTR as it is, and the
**spliced** one to remove an intron that would otherwise have to be spliced in
the host — worth checking, since the intron can be large: `g1020`'s 661 bp
genomic 5'UTR becomes 57 bp spliced. Genes with no 5'UTR intron appear
identically in both files; the one case where no intron could be resolved from
the recorded junction does not exist in this set.

`promoter_variants_summary.tsv` records, per gene, the neighbour, its
orientation, how much space the full and trimmed boundaries leave, which rule
applied, and the length of every variant written. The script recomputes the
orientation from the annotation independently of the `upstream_neighbour`
column: 55 of 56 agree. The exception is `g10764` (Rho-related rac1B), where the
neighbour nearest the *estimated TSS* differs from the one nearest the *start
codon*; it is flagged unreliable on other grounds anyway.

### Late-inducible candidates

For staging expression into the lipid-accumulation phase. These span a wide
dynamic range — g1827 (dual-specificity phosphatase) goes from 173 to 929 TPM
between 20 h and 68 h. Also g4898, g11838, g7377 and g10467.

A concrete starting set of 12 promoters — seven constitutive, five inducible, at
most two per protein family, each with at least 1,000 bp of free upstream space
— is in [`cloning_round1_proposed.tsv`](cloning_round1_proposed.tsv).

### The first round, ready to order

> **Order files checked.** The first version of the order sheet and the run-free file gave the wrong overhang for 7 of their 35 synthesis fragments: `g227` and `g5973` (BbsI cuts 2 nt from its site, the sheet used a 1-nt spacer) and `g4898` (SapI leaves a 3-nt overhang, not 4). The generators were fixed and both files regenerated, and all 35 fragments now give the intended overhangs in a simulated digestion ([`code/verify_overhangs.py`](code/verify_overhangs.py)); the tests repeat the check offline and fail if a committed order file is out of date. One consequence: `g4898` has no enzyme left that is both clean and able to make a 4-nt fusion site, so its fragments are now **domesticated** for BsaI (two single-base changes). What changed, and the native-sequence alternative, are in [`VALIDATION_PROTOCOL.md`](VALIDATION_PROTOCOL.md) §0.1. This is a computer simulation; nothing has been tested at the bench yet.

[`ORDER_SHEET_round1`](ORDER_SHEET_round1.md) turns the twelve proposed
promoters into something a vendor can quote: MoClo overhangs attached
(`GGAG ... TACT` for promoter alone, `GGAG ... AATG` for promoter + 5'UTR),
per-enzyme type IIS site counts recomputed on the sequences actually being
ordered, and PCR primers for amplifying the same parts from genomic DNA.

**One promoter is domesticated.** Every part has at least one type IIS enzyme
that cuts nowhere inside it and can make a 4-nt fusion site, except `g4898`
(internal sites: BsaI 2, BsmBI 2, BbsI 1; SapI cuts nowhere inside but leaves a
3-nt overhang). So eight of the twelve promoters assemble with BsaI as they are,
`g1827` with BsmBI, and `g227` and `g5973` with BbsI. `g4898` is ordered with
two single-base changes (C to T and A to G, 1,309 and 1,202 bp from the TSS) so
that it can use BsaI too; assembling its native sequence needs HiFi or Gibson
instead. Every other promoter keeps its native sequence. Note that the
`type_IIS_sites` column in `cloning_round1_proposed.tsv` was measured on the
earlier length-refined regions and does **not** apply to the trimmed sequences;
the order sheet's counts supersede it.

One trap worth repeating: a site can be created by the overhang. BsaI cuts
nowhere inside `g5973`'s promoter, but the part begins `ACC`, and `GGAG` in
front of it spells `GGAGACC` — containing `GAGACC`, a reverse BsaI site that
exists only once the part is flanked. BbsI is used instead.

Synthesis is 16.8 kb across 12 fragments for the promoter-only set, or 33.6 kb
across 23 for both part types. The one real synthesis risk is `g10467`, which
carries a **20 bp poly-T run** 298–318 bp upstream of its TSS;
[`RUNFREE_VARIANTS`](RUNFREE_VARIANTS.md) builds both ways round it.

Note which way a truncation has to go. The promoter is anchored at its **3'**
end, so stopping below a run keeps the TSS-proximal side and discards
everything upstream — for `g10467` that leaves **298 bp**, not most of the
promoter, and the existing 500 bp tier does not avoid the run either. The
alternative keeps the full 1,487 bp and shortens the run itself, at the cost of
a deliberate edit: poly-dA/dT tracts upstream of a TSS influence nucleosome
positioning in some organisms, so that is a real change. Both are provided, and
the pair is informative — if the 298 bp fragment works, the 1.2 kb above it was
never needed. `g11838` is the easy case (truncating costs 331 bp and stays
native); `g7377` and `g4898` can only be collapsed.

The primers are not screened for specificity and the Tm values are
nearest-neighbour estimates, not a supplier's numbers — both are stated in the
sheet rather than left to be discovered.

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
neighbouring gene, up to 1,500 bp. Code in [`code/`](https://github.com/jinho1987/schizochytrium-hs6/tree/main/promoters/code).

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

The staged procedure that does this is in
**[`VALIDATION_PROTOCOL.md`](VALIDATION_PROTOCOL.md)** — start at its *At a
glance* table: a two-reporter ratiometric design that cancels copy number and
position, controls for autofluorescence and for integration into the promoter's
own locus, physiological-state sampling instead of clock time alone, a
pre-registered prediction table, power calculations, and gates between stages. It
adds one promoter to the order (`g7110`, as the in-cis reference) and a standard
leader.

Two limits of the panel are worth knowing before you spend anything, both because
the candidates were selected *on* RNA-seq abundance (§6.5):

- The seven constitutive candidates span only **2.6-fold** in predicted strength,
  and most adjacent pairs differ by 3–15%. Separating those would take 128–3,129
  clones each, against the 8 that resolve 2-fold. **They are one band, not a
  ladder** — rank across the band, not within it, and use the paired constructs
  in §6.5 for the choices that matter.
- Because the predictor barely varies, the rank correlation that the whole
  selection rests on is attenuated before anything is measured. Four
  **low-expression anchors** (5.2–144 TPM,
  [`validation/low_anchors.tsv`](validation/low_anchors.tsv)) widen the range from
  2.6-fold to **531-fold** for four extra constructs, which is what makes the
  question answerable at all.

**If you are spending money: run Stage 0 before ordering the full panel.** About
three weeks, and it tells you whether the 26-construct screen is worth building.

## Files

| file | contents |
|---|---|
| `key_promoters_final.tsv` | the 56 key genes ranked, with flags, free upstream space and recommended length |
| `key_promoters_ranked_all56.xlsx` / `.tsv` | all 56 genes ranked within class (reliable first), with a cloning-round sheet and a legend; same data as `key_promoters_final.tsv` in a sorted, ready-to-read form |
| `key_promoters_both_strains.tsv` | the expression basis for those 56, before TSS anchoring |
| `cloning_round1_proposed.tsv` | proposed 12-promoter first round |
| `key_promoters_TSS_anchored_1500bp.fasta` | promoter sequence, 1.5 kb tier (53 records) |
| `key_promoters_TSS_anchored_1000bp.fasta` | 1 kb tier |
| `key_promoters_TSS_anchored_500bp.fasta` | 500 bp tier |
| `key_promoters_5UTR.fasta` | estimated 5'UTRs, introns included (41 records) |
| `key_promoters_trimmed.fasta` | promoter only, neighbour-aware boundary (51 records) |
| `key_promoters_promUTR_genomic.fasta` | trimmed promoter + genomic 5'UTR (38 records) |
| `key_promoters_promUTR_spliced.fasta` | trimmed promoter + spliced 5'UTR (38 records) |
| `promoter_variants_summary.tsv` | per-gene trim basis, space given up, variant lengths |
| `ORDER_SHEET_round1.md` | the first round written up for ordering |
| `order_sheet_round1.tsv` | per-part lengths, GC, per-enzyme site counts, risks |
| `order_sheet_round1_primers.tsv` | primers with tails, Tm and GC |
| `order_sheet_round1_synthesis.fasta` | synthesis-ready fragments, overhangs attached (23) |
| `RUNFREE_VARIANTS.md` | homopolymer workarounds |
| `runfree_variants.tsv` | those variants, with what each gives up |
| `runfree_variants_synthesis.fasta` | those variants, overhangs attached (12) |
| `ko/` | Korean translation of this page, the sequence index, the protocol summary, the order sheet and the workarounds |
| `tss_estimates_6libs.tsv` | per-gene transcript start estimate, all 219 candidates |
| `trim_vs_untrim_summary.txt` | the adapter-trim check |
| `VALIDATION_PROTOCOL.md` | staged test of the candidates in cells; start at *At a glance* |
| `SEQUENCES.md` | index of every sequence file: what is in it and which to use for what |
| `ORDER_MANIFEST.md` | the consolidated order list, generated from the order files |
| `validation/` | Stage 1 construct list, additional fragments to order (reference promoters, standard leader), independently rebuilt cross-check parts, truncation ladder, overhang check, power table |
| `code/` | `verify_overhangs.py` and `make_assay_manifest.py` and `power_analysis.py` for the protocol; `test_make_order_sheet.py` and `test_make_runfree_variants.py` run the two generators offline, check them by simulated digestion and fail if the committed order files are out of date; `estimate_5utr.py` → `final_integrate.py` → `propose_cloning_round.py`; `make_promoter_variants.py` for the trimmed and fused variants; `make_order_sheet.py` for the order sheet; `make_runfree_variants.py` for the homopolymer workarounds; `compare_3lib_vs_6lib.py` for the robustness check |

Larger inputs — the assembly, annotation, BAMs and raw reads — are not in this
repository; see the root README.

## Reuse

Code in `code/` is MIT. The data files (`*.tsv`, `*.fasta`, `*.txt`) are
CC BY 4.0. RNA-seq accessions will be added after deposition; until then please
cite this repository and contact the authors if you intend to build on the
numbers, since they are pre-publication and may change.
