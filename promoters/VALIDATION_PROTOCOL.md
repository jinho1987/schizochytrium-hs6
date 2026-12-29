# Promoter validation protocol, round 1

A staged procedure for testing the endogenous promoter candidates in cells, in HS6 and its parent #4 (and later #7). It extends the one-paragraph *Suggested validation* in [`README.md`](README.md) and builds on [`ORDER_SHEET_round1.md`](ORDER_SHEET_round1.md).

**This is a design. None of it has been run.** The thresholds are defaults chosen so that each stage has a clear pass or fail; they are meant to be revised with the numbers from Stage 0. The candidates themselves are computational predictions from six RNA-seq libraries with no replicates.

## At a glance

| | |
|---|---|
| **What is tested** | 12 candidate promoters + 4 low-expression anchors + 2 reference promoters, in strain #4 first, then HS6 |
| **How** | two reporter cassettes on one construct — the test promoter drives reporter A, a fixed reference promoter (`g7110`) drives reporter B — and the readout is the **A/B ratio in the same cell**, which cancels copy number and landing site |
| **Unit of replication** | independent clones, not wells. Wells measure pipetting; clones measure the promoter |
| **Primary readout** | flow cytometry, median per-cell ratio, 10,000 singlets |
| **Clones needed** | 8 per construct resolves a 2× difference at `s` = 0.3. `s` (the between-clone SD of ln ratio) is unknown in this host and is what Stage 0 measures |
| **Timeline** | Stage 0 ≈ 3–4 weeks, Stage 1 ≈ 6 weeks, full path ≈ 30 weeks |
| **Cost control** | **run Stage 0 before ordering the full panel.** It tells you whether the 26-construct screen is worth building |

**What this screen can and cannot conclude.** It can place the panel against a
4.5 TPM promoter, call constitutive versus late-inducible, identify promoters at
least 2× from the benchmark, and test whether RNA-seq abundance predicts activity
across three orders of magnitude. It **cannot** rank the seven constitutive
candidates against each other: they span 2.6-fold, most adjacent pairs differ by
3–15%, and separating those would take 128–3,129 clones apiece. Treat them as one
band, and use the paired constructs in §6.5 for the two or three choices that
actually matter.

| stage | what it settles | gate |
|---|---|---|
| **0** before ordering | kill curve, autofluorescence per strain, reporter choice, delivery, and `s` | G0: ≥10× background, `s` ≤ 0.5, native-locus integration rate known |
| **1** primary screen | 26 constructs × 8 clones in #4, at 20/44/68 h | G1: ≥6 clones pass QC; ratio ≥0.3 of benchmark, or ≥3× induction |
| **2** robustness | strain, carbon, temperature; stability over 30 generations; burden | G2: rank band holds, <2× drift, ≥90% still expressing, ≤5% growth cost |
| **3** architecture | truncation ladder, leader and intron, terminator, orientation | G3: a minimal promoter, a leader and a terminator per winner |
| **4** application | marker strength, knockout cassettes, Cas9 reporter disruption, episomes | — |
| **5** pooled (optional) | barcoded screen of the remaining candidates | decide after Stage 0 |

A **finished toolkit** is three constitutive promoters spanning ≥5-fold, one
promoter induced ≥4-fold, a minimal version ≤500 bp, agreement between #4 and HS6
within 1.5-fold, and stability over 30 generations.

## The problem the protocol is built around

Cloning the 1–1.5 kb in front of a reporter and reading it out at 20, 44 and 68 h is the right idea. Four things in this system decide whether the numbers can be trusted, and each gets a specific control below.

1. **Transformants are not equivalent.** Every transformation so far has been plasmid-based, and no replicating episome has been shown in this repository or in the genomics repo. Where a construct lands and how many copies land change the signal, often more than the promoter does.
2. **The candidates are native sequences.** Knockouts in this host are planned with 800 bp arms, so 1.5 kb of g1020 on a plasmid is more than enough homology to integrate at the g1020 locus. Integration is then not random, and it differs by promoter.
3. **Clock time is not physiological state.** In the 90 g/L glucose run (`230912_ferm_4`) HS6 had 57.4% lipid (of dry cell weight) at 36 h and #4 had 18.4% (`analysis_1129/NOTE_recovery_and_carbon_balance.md`; the README flags dry-weight-based values as provisional, but the gap is large). "Late-inducible" is a statement about phase, so a time-matched comparison of the two strains compares different states.
4. **RNA-seq abundance is not promoter strength.** TPM also reflects mRNA stability and processing, and the transcript start is estimated from read coverage, not mapped. The protocol tests whether predicted rank matches measured rank instead of assuming it.

## 0. Before you order

Three findings that change what to buy.

**0.1 The first version of the order files had seven fragments with the wrong overhangs. They are corrected.** [`code/verify_overhangs.py`](code/verify_overhangs.py) simulates the digestion of each synthesis fragment. Of the 35 fragments in the first version of `order_sheet_round1_synthesis.fasta` and `runfree_variants_synthesis.fasta`, 28 were right and 7 were not:

| fragments | enzyme | left overhang produced | cause |
|---|---|---|---|
| g227 promoter, g227 promoter_5UTR, g5973 promoter | BbsI | `GAGN` (wanted `GGAG`) | BbsI cuts 2 nt from its site; the sheet used a 1-nt spacer |
| g4898 promoter, g4898 promoter_5UTR, and the same two run-collapsed variants | SapI | `GGA`, 3 nt (wanted `GGAG`) | SapI leaves a 3-nt overhang and cannot make a 4-nt fusion site |

The BsaI and BsmBI fragments were correct. The PCR primers share the tails of these fragments, so the PCR route had the same fault.

**What was done.** Both generators, [`code/make_order_sheet.py`](code/make_order_sheet.py) and [`code/make_runfree_variants.py`](code/make_runfree_variants.py), now use the enzyme-specific spacer and never pick SapI, and both order files were regenerated with them. In the order sheet the three BbsI fragments got the 2-nt spacer (g227 promoter 1,528 bp, g227 promoter_5UTR 1,578 bp, g5973 promoter 1,528 bp), and the two g4898 fragments became BsaI fragments with the two-base change described below (1,526 and 1,605 bp); the PCR primer table changed with them. In the run-free file the two g4898 variants changed in the same way (1,525 and 1,604 bp). The sequences of the other 28 fragments are unchanged. All 35 fragments now give the intended overhangs in the digestion simulation, and [`code/test_make_order_sheet.py`](code/test_make_order_sheet.py) and [`code/test_make_runfree_variants.py`](code/test_make_runfree_variants.py) repeat that check offline and fail if a committed order file no longer matches its generator. **If an order was placed from the first version, these seven fragments, and the primers that go with them, are the ones to replace.** They are isolated, ready to send, in [`validation/REPLACEMENT_ORDER.fasta`](validation/REPLACEMENT_ORDER.fasta), with [`validation/REPLACEMENT_ORDER.md`](validation/REPLACEMENT_ORDER.md) explaining what changed in each and [`validation/REPLACEMENT_PRIMERS.tsv`](validation/REPLACEMENT_PRIMERS.tsv) carrying the five primer pairs; the other 28 fragments are byte-identical to the first version and must not be reordered. The result is a computer simulation of the digest; no fragment has been cloned yet.

The same parts were rebuilt independently by `make_assay_manifest.py` and are in [`validation/crosscheck_parts.fasta`](validation/crosscheck_parts.fasta) (`.tsv` alongside). They are identical to the order sheet, so **do not order them a second time**: they are the reference that the tests compare against, and they would show a regression in either code path.

**g4898 has no clean 4-nt enzyme** for its native sequence (BsaI 2 sites, BsmBI 2, BbsI 1). The order sheet and the run-free file therefore carry the two-base domesticated version `g4898-dom` for BsaI (C>T at 192 and A>G at 299 from the promoter's 5′ end, i.e. 1,309 and 1,202 bp from the TSS, in the distal part), marked `domesticated` in the FASTA header and listed in the `domestication_changes` column of the tables. To test the native sequence, assemble it by HiFi/Gibson from PCR; Stage 3f compares the two. The PCR primers amplify the native template, so for the domesticated parts the PCR product needs the same two base changes (for example by overlap PCR) before Golden Gate. The g4898 ladder fragments of 1,000 bp or shorter stop short of the two BsaI sites, which lie 1,202 and 1,309 bp from the TSS, so they are clean for BsaI as they stand.

**0.2 Add an in-cis reference promoter: g7110.** Stage 1 needs a second, invariant promoter in every construct (see §2). Among the tandem constitutive promoters that the repository marks reliable and unflagged, `g7110` (ribosomal protein uL6) combines the lowest CV (0.074), one of the flattest profiles (log2 68 h/20 h = −0.01), a 50 bp intron-free 5′UTR, no site for any of BsaI, BsmBI, BbsI or SapI, and moderate strength (774 TPM, about half of g227) so the reference reporter does not dominate. `g14250` (eL27; 757 TPM, CV 0.115) is the backup. Neither is in round 1; fragments for both are in [`validation/ordering_additions.fasta`](validation/ordering_additions.fasta), the parts to order in addition to the round-1 sheet, together with the **standard leader** `LDR-g227` (g227's own 50 bp spliced 5′UTR) used by every promoter-only construct.

**0.3 The order contains promoters only.** A working cassette also needs the pieces in §3.2. Reporters are in neither repository; terminators can be taken from the genomics repo.

## 1. Questions and stages

| Stage | Question | Constructs | Strains and conditions | Gate to advance |
|---|---|---|---|---|
| **0** Pre-flight | Can promoter activity be measured here at all, and with what noise? | benchmark and controls | #4 | G0 below |
| **1** Screen | How strong is each candidate, is it constitutive or late-inducible as predicted, and does the native leader help? | 26 ([`stage1_constructs.tsv`](validation/stage1_constructs.tsv)) | #4; RNA-seq run conditions; 20, 44, 68 h | G1 |
| **2** Robustness | Does it hold in HS6, on glycerol, at 28 °C, over 30 generations, at larger scale? | best 6–8 | #4, HS6, optionally #7 | G2 |
| **3** Architecture | What is the shortest fragment that works, and which leader, intron and terminator? | 2–4 winners × ladder ([`stage3_truncation_ladder.tsv`](validation/stage3_truncation_ladder.tsv)) | #4, confirmed in HS6 | G3 |
| **4** Application | Does it improve the work you actually do: markers, knockouts, Cas9, episomes? | winners | #4, HS6 | per sub-test |
| **5** Pooled (optional) | Can the other ~44 key genes and the truncations be screened in bulk? | barcoded pool | #4 | efficiency of transformation |

A parallel track, **T**, checks the transcript starts the whole selection rests on (§5.7).

## 2. Design decisions

1. **Two reporter cassettes in every construct.** Reference promoter (g7110) → reporter B, and test promoter → reporter A, on one plasmid, a few kilobases apart. The signal that matters is the ratio A/B in the same cell. Copy number and much of the local chromatin context should act on both cassettes alike and largely cancel, so that a promoter that merely landed somewhere open does not look strong. That is an assumption, and Step 0.5 and the `SWAP` construct test it. Reporters must be spectrally separable. A `SWAP` construct (g227 on the reference reporter, g7110 on the test reporter) exposes any bias that belongs to the reporter or the cassette position rather than the promoter.
2. **Both leader formats, in the same experiment.** The twelve promoters are ordered as promoter alone (`P`, with the standard leader) and as promoter plus native spliced 5′UTR (`PU`). `P` isolates the promoter. `PU` is the unit you would actually use. `PU − P` for the same promoter gives the leader effect for free. g5973 has no `PU` (estimated 5′UTR is 0 bp).
3. **Clones, not wells, are the replicates.** One clone is one colony re-streaked twice on selection. Several wells of one clone are technical.
4. **Sample by physiological state as well as time.** Untransformed sentinel cultures of each strain run beside the reporter strains and are sampled for OD, residual glucose, dry weight and lipid. Results are reported against both hours and state. For inducible promoters, state is what the prediction is about.
5. **Predictions are written down first.** §6.4 lists the predicted class and rank per promoter. The comparison with the data is made against that table.
6. **No part appears twice in one plasmid.** Marker promoter, reference promoter, test promoter, terminators: each different. Direct repeats invite recombination in a host that recombines readily.

## 3. Constructs

### 3.1 Architecture

```
Track T (targeted):   [5' arm] [marker] [REF: P_g7110 -> reporter B -> T2] [spacer] [TEST: P_x + leader -> reporter A -> T1] [3' arm]
Track R (random):     same cassette block in a plasmid backbone with the marker, no arms
```

Cassettes are in tandem, with a spacer of at least 200 bp and different terminators so that read-through from one cassette does not reach the other. Orientation is swapped in a few constructs in Stage 3.

### 3.2 Parts

| part | status | specification |
|---|---|---|
| 12 test promoters | in the repository | `stage1_constructs.tsv`; enzyme per promoter as listed there |
| reference promoter g7110 | add (§0.2) | `ordering_additions.fasta` |
| standard leader LDR-g227 | add (§0.2) | 50 bp, fusion sites `TACT … AATG` |
| reporter A, reporter B | **to design** | codon-adapted to HS6 (`downloads/elovl-episomal/episomal/codon_usage_HS6.tsv` in the genomics repo; GC3 47.2%); **free of all four type IIS sites** so any assembly enzyme works; one green and one red, plus optionally a luciferase for Stage 2 |
| terminators T1, T2, T_marker | **choose from 15 on record** | three different 500 bp regions after the stop codon, from `downloads/elovl-episomal/episomal/promoters_terminators.fa` in the genomics repo (15 genes from its older count-based ranking; none is a panel gene except g227). Clean for all four enzymes: g827, g2121, g2766, g9463, g11097 (all 500 bp; g2121 has the lowest CV, 0.08). Suggested: T1 = g2121, T2 = g9463. Polyadenylation sites are not mapped, so treat all as untested |
| marker cassette | yours | the one already working; check for the four sites and for homology to any promoter in the panel. **The designed pSCHZ plasmids drive the zeocin gene with g227's promoter and terminator (`elovl-episomal.html`).** In a Stage 1 construct that would repeat g227's 1.5 kb next to the benchmark, so re-drive the marker with a promoter outside the panel (for example one of the 15 on record in `promoters_terminators.fa`, such as g12164, which the genomics repo calls conventional) and a terminator used nowhere else in the construct |
| arms (Track T) | **to design** | 0.8–1 kb each at a neutral locus (§5.6) |

### 3.3 Enzymes

Eight of the twelve promoters assemble with BsaI as they are. g227 and g5973 need BbsI, g1827 BsmBI, and g4898 has no clean enzyme, so the order sheet carries it domesticated for BsaI (§0.1). Because the enzyme differs, every new part should be free of all four sites; then each promoter can use its own enzyme without changing any other part.

### 3.4 Controls

| id | what it is | what it tells you |
|---|---|---|
| `S1-NEG` | test cassette with no promoter | read-through from neighbours, background of the ratio |
| `S1-g227-PU` | benchmark: g227, the promoter that the designed pSCHZ plasmids use for the zeocin marker (`elovl-episomal.html`) | links the screen to the existing design |
| `S1-SWAP` | reporters exchanged between the two cassettes | reporter and position bias |
| `S1-LAB` | the promoter driving your working marker | proof that the reporters can be expressed at all; skip if none |
| untransformed #4, HS6 | no plasmid | autofluorescence floor |
| marker-only | selection cassette without reporters | growth cost of the marker |

`S1-g227-P` encodes the same DNA as `S1-g227-PU`. Keep it as an assembly-route replicate or drop it to save a clone set.

## 4. Culture conditions

Reproduce the RNA-seq run, because the predictions come from it: GYP with 20 g/L sea salt, glucose and temperature as in that 5-L batch, same pH regime. Take them from the fermentation workbook. Run in 24-deep-well plates (4 mL, breathable seal, humidified incubator, since evaporation over 68 h or more distorts OD and fluorescence) or 50 mL in 250 mL baffled flasks; check that the plate format reproduces the flask growth curve first. Stage 2 adds the factors the RNA-seq did not vary: glycerol, 28 °C, HS6, #7.

Sampling: 20, 44 and 68 h as in the RNA-seq; add 12 h and 96 h where the plate budget allows, and 120 h for the end of a production run. Choose the flask sampling times so that residual glucose and lipid at each point match the state at 20, 44 and 68 h in the RNA-seq run, and record clock time as well.

## 5. Stages in detail

### 5.1 Stage 0, pre-flight (about 3 weeks)

| step | what | output |
|---|---|---|
| 0.1 | **Kill curve** for the marker in the assay medium for #4 and HS6 (and #7). Zeocin is less active at high salt and the medium carries 20 g/L sea salt | working concentration |
| 0.2 | **Background map.** Untransformed #4 and HS6 across 20, 44, 68, 96, 120 h in the assay medium: green, red and far-red channels by flow cytometry and plate reader, with OD, glucose, dry weight and lipid. HS6 was enriched with fluridone, so pigment may differ from #4; measure it, do not assume | background per strain × time × medium |
| 0.3 | **Reporter choice.** g227 → three candidate reporters (two fluorescent proteins and one luciferase), four clones each | reporter with the best signal over background and the smallest clone-to-clone spread |
| 0.4 | **Delivery.** Transformants per µg with the working marker; for 5 clones, copy number (qPCR on gDNA) and integration structure (junction PCR; nanopore for 3) | efficiency; fraction single-copy; fraction of concatemers |
| 0.5 | **Noise pilot.** `S1-g227-PU` in 12 clones, ratio at 20, 44, 68 h; 4 clones in three independent cultures each | `s` = SD of ln(ratio) between clones, and within clones |
| 0.6 | **Native-locus integration.** For the 12 clones, junction PCR from outside the g227 promoter into the vector, and the same for g7110 | fraction recombined into the promoter's own locus |
| 0.7 | **Neutral locus** for Track T (§5.6) | arms designed |

**G0.** Proceed if a reporter gives at least 10× the background in the benchmark clone, `s` is 0.5 or lower, and the native-locus fraction is known. If `s` exceeds 0.5, or more than about 20% of clones recombined into their own promoter's locus, do not run Stage 1 as random integration: build the Track T plasmids first.

### 5.2 Stage 1, primary screen (about 6 weeks)

26 constructs × 8 clones in #4 = 208 strains, about 13 24-well plates once the seven anchor wells per plate are counted. **Eight clones** detect a 2-fold difference from the benchmark with 80% power after correcting for 11 comparisons if `s` is 0.3 (table in §6.3). Replace 8 by the value for the `s` measured in 0.5.

Plate layout: randomised blocks; every plate carries two benchmark anchors, one NEG, two untransformed and two sentinel wells.

Readouts per clone and time point:

1. **Flow cytometry** (primary): singlets gated on scatter, 10,000 events, background-subtracted green and red median per cell, ratio per cell, median of ratios; also the fraction expressing, since silencing shows as a second population.
2. **Plate reader**: bulk fluorescence per OD, as a cross-check. Lipid-laden cells scatter and absorb light, so this is secondary.
3. **RNA and DNA** for four clones per construct at 44 and 68 h: RT-qPCR of both reporters, and gDNA qPCR for copy number. Reporter protein may lag or outlast the mRNA, so this is the check on dynamics, especially for the inducible set.
4. **Genotype**: copy number and junction PCR for every clone; native-locus junction PCR for every clone of a native-promoter construct.
5. **Growth**: OD curve of every clone against marker-only and untransformed.

Clones with more than two copies, a wrong junction, or integration at the promoter's own locus are reported separately and not silently dropped.

**G1.** A promoter advances when at least six clones pass QC and: *constitutive* – ratio at least 0.3 of the benchmark, clone CV at most 40%, ratio at 68 h within 0.5–2× of 20 h; *inducible* – ratio at 68 h at least 3× that at 20 h, with signal above NEG at 68 h. Keep at most eight: the benchmark, four or five constitutive promoters chosen to spread the strengths (so the later ladder has even steps), and two inducible ones.

### 5.3 Stage 2, robustness (about 8 weeks)

| factor | levels | design |
|---|---|---|
| baseline | #4, glucose, RNA-seq temperature | 4 clones × 8 promoters |
| strain | + HS6 (+ #7, with its own arms if Track T) | one factor at a time |
| carbon | + glycerol | one factor at a time |
| temperature | + 28 °C (the target process temperature) | one factor at a time |
| interaction | strain × carbon × temperature, full 2×2×2 | for the top three promoters only |

Also in Stage 2: **stability**, 30 generations without selection (about five 1:100 passages), with and without selection, 4 clones per promoter, scored for the fraction expressing, the ratio and copy number; **burden**, growth and lipid against marker-only; the **luciferase** or RT-qPCR readout for the lowest-expressing promoters, where autofluorescence may swamp a fluorescent protein; and, if a bioreactor is available, a **confirmation in 1–5 L** for the best three constitutive and one inducible promoter at 20, 44, 68, 96, 120 h.

Expect a promoter × strain interaction for the inducible set: their predicted strain difference is 0.45–1.2 log2 units, against at most 0.38 for the constitutive set.

**G2.** A promoter advances if its rank band holds (§6.5 — rank within the constitutive band is below the resolution of this design), its ratio varies by less than 2× across the conditions (constitutive), at least 90% of cells still express after 30 generations, and it costs no more than 5% in growth.

### 5.4 Stage 3, architecture

For two to four winners:

- **3a Truncation ladder** of 150, 300, 500, 750, 1,000 bp and full length, all anchored at the TSS end (`stage3_truncation_ladder.tsv`). The shortest fragment with at least 80% of full-length activity is the minimal promoter. Short versions matter beyond tidiness: less exogenous DNA, fewer homologous bases to pull a cassette into the native locus, and smaller plasmids for Cre-LoxP work.
- **3b Leader and intron.** For g1020, g7001 and g35 the native 5′UTR carries an intron that the order sheet removes (661→57, 660→70, 1,302→49 bp). Compare spliced, genomic with the intron (`key_promoters_promUTR_genomic.fasta`) and the standard leader. A first intron can carry regulatory sequence, so this tests the intron-mediated-enhancement idea from the genomics repo's report 4 directly.
- **3c Terminator** swap: three terminators on the best promoter.
- **3d Orientation.** For divergent promoters (g1020, g7001, g3711, g10972, g1827, g4898) put the second reporter on the opposite strand to measure divergent activity. This decides whether the region can drive two genes, or must be trimmed for a one-direction construct.
- **3e Poly-T run in g10467** (20 bp, beginning 298 bp upstream of the TSS): the 298 bp native sequence downstream of the run, the 1,487 bp variant with the run shortened by 13 bp, and the 1,500 bp original if a vendor will make it (`RUNFREE_VARIANTS.md`).
- **3f g4898:** native (HiFi) against `g4898-dom`; a difference means the two changed bases matter.
- **3g TSS-spanning controls**: because the TSS is estimated, include a fragment extended 100 bp into the transcribed leader for any promoter whose truncation fails; a collapse at the shortest lengths can reflect a cut core promoter, not a missing enhancer.

**G3.** Per winner: a minimal promoter, a leader and a terminator, each with its measured cost against full length.

### 5.5 Stage 4, application tests

1. **Marker strength.** Drive the marker with the top three promoters and with g227; score transformants per µg, the fraction surviving 2× and 5× the minimum inhibitory concentration, and time to colony, in #4 and HS6.
2. **Knockout cassettes.** Choose the marker promoter from a gene unrelated to the target, and use the minimal version from Stage 3. The ELOVL g12225 knockout design has not yet fixed its marker cassette (`elovl-episomal.html`); this test is the evidence to choose with.
3. **Cas9 and guides: a reporter-disruption assay.** In a strain with one integrated reporter (ideally at the landing pad), supply Cas9 and a guide against the reporter and score loss of fluorescence by flow, confirmed by amplicon sequencing of the target. This tests Cas9 promoters, plasmid against RNP delivery, and, with the reporter placed at different loci, the effect of chromatin on editing. **Gap:** the promoter search covers RNA polymerase II only. A guide RNA needs a polymerase III promoter (U6 snRNA genes, or a tRNA promoter in a tRNA–guide fusion); none has been searched for.
4. **Episomes.** Once a candidate replication element (ARS, centromere or telomere) is shown to replicate, repeat a three-promoter mini-panel on it, normalised to plasmid copy number by ddPCR.

### 5.6 Choosing the neutral locus (Track T)

Needs the assembly and annotation, which are not in the repository (they sit under `<drive>:\1. Manuscript\2. HS6\omics_260720\`). Criteria: intergenic between two convergent genes, both with low expression and no difference between strains; at least 3 kb from either gene's end; single-copy, repeat-free and not AT-rich like the ARS-like regions; identical in #4 and HS6 and as conserved as possible in #7; on a long scaffold, not near an end; outside the 421 kb inversion and any structural-variant region; no 5′ or 3′ homology to a promoter in the panel. Pick two, so that one failure does not stop the work.

### 5.7 Track T, transcript starts

The estimates are read-coverage boundaries, not mapped starts, and 41 of the 219 candidates have a poorly supported start exon and are flagged in this repository. In parallel with Stage 1:

- **5′ RACE or capped long-read cDNA** at 20 h and 68 h for the 12 round-1 genes plus g7110. Accept an estimate that lies within 50 bp of the dominant mapped start.
- **RT-PCR across the bridged intron** for g1020, g7001 and g35 (and any other `5UTR_intron_bridged` gene), to confirm the leader structure before trusting the spliced `PU` parts.
- **g5973** deserves the first look. Its first CDS exon has 0.23 of the median CDS read depth, the lowest of the twelve and just above the 0.2 cut-off below which the repository flags a start as doubtful, and the estimator found no leader (5′UTR 0 bp).

If a start moves, re-cut the fragment before Stage 3. Promoter-only parts end at the estimated start, so a wrong start shifts the boundary between promoter and standard leader; `PU` parts carry the whole native region up to the start codon and are robust to it.

### 5.8 Stage 5, pooled screen (optional)

Barcode each promoter in the 3′ region, build the pool, transform in bulk, and compare barcode abundance in cDNA and gDNA after sequencing. This averages position effects over many integrants and screens the remaining key genes and truncations at once. It needs enough independent transformants per promoter, and that number is not known; **decide after Step 0.4**, not before.

## 6. Analysis

### 6.1 Response

Per clone and time: `R = (green − green_bg) / (red − red_bg)` using the median-per-cell, with the background of the same strain, time and medium. The response is `ln(R / R_benchmark)` with the benchmark measured on the same plate. A signal below 3 SD of the background is recorded as *not detected*, not zero.

### 6.2 Model

`ln(R/R_bench) ~ promoter × time + (1 | clone) + (1 | plate)`, with contrasts of each promoter against the benchmark (Dunnett, or Holm), of 68 h against 20 h within promoter, and of class × time. Stage 2 adds strain, carbon and temperature.

### 6.3 Power

The table below is exact (non-central t) and comes from [`code/power_analysis.py`](code/power_analysis.py). The one input that matters is `s`, the SD of ln(ratio) between clones of one construct, which Step 0.5 measures.

| fold difference to detect | s = 0.2 | s = 0.3 | s = 0.5 | s = 0.7 |
|---|---|---|---|---|
| 2×, each of 11 promoters vs the benchmark (α = 0.05/11) | 5 | **8** | 17 | 30 |
| 3×, same | 5 | 5 | 8 | 14 |
| 1.5×, same | 9 | 17 | 44 | 83 |

Clones per construct for 80% power. A construct with `s` above 0.5 is better rescued by Track T than by more clones.

### 6.4 Predictions to compare against

From `key_promoters_final.tsv`. Written here so the comparison is made against a table fixed in advance.

| promoter | predicted class | mean TPM | CV | log2 (68 h / 20 h) |
|---|---|---|---|---|
| g1020 | constitutive | 2759 | 0.086 | −0.07 |
| g5973 | constitutive | 2087 | 0.115 | +0.30 |
| g35 | constitutive | 1846 | 0.103 | +0.02 |
| g227 | constitutive | 1605 | 0.110 | +0.34 |
| g7001 | constitutive | 1144 | 0.081 | −0.18 |
| g10972 | constitutive | 1113 | 0.090 | −0.06 |
| g3711 | constitutive | 1055 | 0.067 | +0.03 |
| g1827 | late-inducible | 929 | 0.591 | +2.90 |
| g4898 | late-inducible | 734 | 0.622 | +2.88 |
| g11838 | late-inducible | 292 | 0.600 | +2.70 |
| g7377 | late-inducible | 139 | 0.625 | +2.52 |
| g10467 | late-inducible | 102 | 0.562 | +2.49 |
| *g7110 (reference)* | constitutive | 774 | 0.074 | −0.01 |

Two outputs: the Spearman correlation between ln(TPM) and ln(R) at 44 h, and the class call from the 68 h / 20 h ratio (predicted 5.6–7.5× for the inducible set). With 12 promoters a correlation must reach **|ρ| = 0.58** to be distinguishable from chance, so a modest match will be inconclusive; the table of measured ratios is the useful result either way. A weak match means the TPM-based selection does not predict activity, and the likely causes are mRNA stability, a mis-placed start, or a leader or intron the construct lacks.

### 6.5 Two limits of the panel as selected, and what removes them

Both follow from the panel having been chosen *on the predictor*. Neither is a
reason to change the candidates; both change what the screen can conclude and
what else to put on the plate.

**Limit 1 — resolution. The seven constitutive promoters are one band, not a
ladder.** Their predicted strengths are 1055–2759 TPM, a 2.6-fold spread, and
most adjacent pairs are far closer than that. Against the clone counts needed at
`s` = 0.3 and α = 0.05/11 ([`code/power_analysis.py`](code/power_analysis.py)):

| adjacent pair | predicted ratio | clones per construct for 80% power |
|---|---|---|
| `g7001` vs `g10972` (1144 vs 1113 TPM) | 1.03× | 3,129 |
| `g10972` vs `g3711` (1113 vs 1055) | 1.06× | 850 |
| `g5973` vs `g35` (2087 vs 1846) | 1.13× | 164 |
| `g35` vs `g227` (1846 vs 1605) | 1.15× | 128 |
| `g1020` vs `g5973` (2759 vs 2087) | 1.32× | 34 |
| `g227` vs `g7001` (1605 vs 1144) | 1.40× | 24 |
| whole constitutive arm, top vs bottom | 2.6× | 5 |

Eight clones resolve about 2×. So six of the seven adjacent comparisons are out
of reach at any clone count a lab would run (24 to 3,129 clones), and **G2's "its rank holds" is not a
test the design can pass** for the constitutive set. Two consequences:

- Report the constitutive arm as a band — "these seven are within 2-fold of one
  another and all at least X-fold over background" — and rank only across the
  band, not within it. A null result between two of them is not evidence they are
  equal; it is the design's resolution.
- For the two or three choices that actually matter, use a **paired construct**:
  promoter X on reporter A and promoter Y on reporter B in place of g7110, plus
  the reciprocal construct with the reporters exchanged. The X − Y contrast is
  then within the same cell and the same plasmid, so between-clone variance drops
  out of it entirely and the reciprocal cancels reporter bias. Two constructs
  × 8 clones per pair. This is the only way to separate promoters differing by
  less than 2× at a realistic scale. A paired construct has no invariant
  reference, which is fine: the two test promoters normalise each other.

**Limit 2 — range. The predictor barely varies, so the rank correlation is
attenuated before any measurement.** Spearman's ρ between ln(TPM) and ln(R) is
the protocol's headline comparison, but:

| set | TPM range | fold |
|---|---|---|
| round-1 panel, constitutive | 1055–2759 | 2.6× |
| all 219 candidates, 10th–90th percentile | 586–1093 | 1.9× |
| round-1 panel, all 12 | 102–2759 | 27× |

and the 27× figure is confounded with class — it comes from the inducible set
being weak at 20 h, not from a strength gradient. Restriction of range plus
measurement error both attenuate ρ, so a weak correlation here would not be
evidence that TPM fails to predict activity. The fix is to extend the predictor
downwards with genes that were never candidates, chosen by the *same* stability
criteria so that only strength differs
([`code/pick_low_anchors.py`](code/pick_low_anchors.py),
[`validation/low_anchors.tsv`](validation/low_anchors.tsv)):

| anchor | protein | mean TPM | CV | support | 5'UTR | promoter | enzyme |
|---|---|---|---|---|---|---|---|
| `g14074` | dehydrogenase/reductase SDR 13 | 5.2 | 0.109 | 1.01 | 14 bp | 1,500 bp | BsaI |
| `g13653` | U-box domain-containing protein 52 | 17.5 | 0.064 | 0.98 | 260 bp | 472 bp | BsaI / BsmBI |
| `g14439` | MAP kinase kinase kinase SSK2 | 45.6 | 0.036 | 1.40 | 127 bp | 1,500 bp | BsaI |
| `g582` | protein disulfide-isomerase 1 | 144.3 | 0.041 | 1.53 | 213 bp | 1,182 bp | BsmBI |

Four anchors take the constitutive comparison from a 2.6× to a **531×** spread in
the predictor, for four constructs. They are anchors for the regression, not
toolkit candidates — a promoter at 5 TPM is not something to build with. Their
CVs (0.036–0.109) are at or below the panel's, so they are not noisy points
dragging a line, and all four are strain-neutral and flat over time.

**These were screened with the estimator, not just picked on expression**, and
that step mattered. Of the first four chosen on expression alone, three failed:
at 0.5–1.6 CPM median CDS depth — against the estimator's own 0.3 CPM floor —
`g7485` and `g11809` had an unsupported first CDS exon and a revised gene model,
and `g11075` returned a 0 bp leader because the walk stopped immediately. Low
expression is exactly the regime where a coverage-based transcript start is least
reliable. So the shortlist was widened to 48 genes, `estimate_5utr.py` was run
over all of them, and only genes whose start survived were kept
([`code/pick_low_anchors.py`](code/pick_low_anchors.py),
[`code/finalize_low_anchors.py`](code/finalize_low_anchors.py)). 25 of 48
survived both the quality filter and the cut; the lowest CV in each decade won.
Their fragments are cut on exactly the panel's geometry — anchored on the
estimated TSS, pulled back from the neighbour by the same reserves, flanked with
the same fusion sites — so an anchor and a panel promoter differ only in the
sequence being tested. All eight parts pass the digest check.

Compare the anchors with the panel's **`PU`** constructs. A `P` part replaces the
native leader with `LDR-g227`, and for a promoter whose leader has never been
characterised that swap is one more thing to go wrong. `g13653`'s promoter is
472 bp, trimmed hard by a divergent neighbour; it is above the 300 bp floor but
is the one anchor where a truncation artefact could be mistaken for weakness.

**With both additions** the screen can state: how far the panel sits above a
4.5 TPM promoter, whether ln(TPM) predicts ln(R) across three orders of
magnitude, which promoters differ from the benchmark by at least 2×, and — for
the pairs built as paired constructs — a fine ranking within the band.

### 6.6 Two measurement checks the gates do not yet include

1. **Linearity, from data already collected.** Stage 1 measures copy number by
   qPCR for every clone. Plot ln(ratio) against copy number for the benchmark
   construct: if the in-cis normalisation works and neither reporter saturates,
   the slope is flat. A positive slope means the reference cassette saturates
   first; a negative one means the test reporter does. Either way the ratio stops
   being proportional to promoter strength, and the strongest promoters are the
   ones affected. Add to **G0**: the benchmark's ln(ratio) must not change by
   more than 0.3 across the copy-number range seen.
2. **Cross-day comparability.** The study runs 30 weeks on one flow cytometer.
   Calibrate each session against fluorescence standard beads (MESF or ERF) and
   report the ratio in calibrated units as well as raw, so Stage 1 and Stage 3
   remain comparable after a lamp or detector change.

### 6.7 Matching physiological state, concretely

§4 asks for sampling times matched on state rather than clock time but does not
say on what. Use **residual glucose** as the matching variable: it is measured in
every run in this project, it is the variable that gates the lipid switch, and
the two strains differ in it by about two-fold in time. Sample at a fixed set of
glucose milestones — half of the initial charge consumed, exhaustion, and 24 h
after exhaustion — and record clock time alongside. Report the strain comparison
on milestones, and the time course on clock time, and say which is which. The
class call (constitutive versus late-inducible) belongs on milestones, because
"late" is a claim about phase.

## 7. Risks and what to do

| risk | sign | response |
|---|---|---|
| reporters not expressed at all | `S1-LAB` and the benchmark both silent | different reporter, luciferase, check codon and start context |
| autofluorescence swamps weak promoters | signal under 3 SD of background | far-red reporter, luciferase, or RT-qPCR |
| position effects dominate | `s` above 0.5 | Track T, more clones, or the pooled design |
| integration at the promoter's own locus | native-locus junction PCR positive | Track T; report these clones separately |
| silencing | second population in flow, falling fraction over passages | record; Stage 2 passage test; this is the entry to the epigenome work (`epigenetics.html`, genomics repo) |
| zeocin fails at 20 g/L sea salt | kill curve flat, escapes | other marker or lower salt, decided in 0.1 |
| estimated start is wrong | RACE disagrees by more than 50 bp | re-cut the promoter-only fragment; `PU` parts are robust to a mis-placed start |
| a bridged 5′UTR intron is not real | RT-PCR product has the wrong size | use the standard leader instead |
| read-through between cassettes | `S1-NEG` has signal | longer spacer, stronger terminator, orientation swap |
| stable reporter hides induction | protein ratio flatter than mRNA ratio | trust RT-qPCR; destabilised reporter variant |
| clumping | wide FSC, poor singlet gate | brief sonication or syringe passage before flow |
| g4898 will not clone | repeated assembly failure | HiFi/Gibson from PCR, native or domesticated |

## 8. Effort, roughly

Rough estimates; they depend on how fast colonies appear and on the transformation efficiency, neither of which is known yet. Stage 0, three to four weeks including cloning the reference constructs. Stage 1, six weeks: two for cloning, three for transformation and clone isolation, one for the assay. Stage 2, six to eight weeks. Stage 3, six to eight weeks, overlapping with Stage 2. Roughly 30 weeks for a full path to a validated toolkit including Stage 4, less if Track T works early.

**A finished toolkit** would be at least three constitutive promoters spanning at least a 5-fold range, one inducible promoter induced at least 4-fold, a minimal version of the best constitutive one of 500 bp or less, results that agree between #4 and HS6 within 1.5-fold, and stability over 30 generations.

## 9. Open items

The design still needs the following from the lab:

1. Which promoter drives the marker in the plasmids that already work, and whether it is heterologous. If it is, it is a good `S1-LAB` control, and a heterologous promoter has no homology to the panel. If it is g227, as in the pSCHZ designs, see §3.2.
2. The transformation method and its efficiency, and whether targeted integration has ever been seen.
3. The exact conditions of the RNA-seq fermentation (temperature, starting glucose, pH regime) from the fermentation workbook.
4. Which reporter genes you already have, and what flow cytometer and plate reader are available.
5. Whether to standardise on Golden Gate or on HiFi/Gibson. Four of the twelve promoters make Golden Gate awkward (§0.1, §3.3).
6. The assembly and annotation (`<drive>:\1. Manuscript\2. HS6\omics_260720\HS6_Genome\`) for terminators, the neutral locus and RACE primers; they were not available when this protocol was drafted.

## Files

| file | contents |
|---|---|
| [`validation/stage1_constructs.tsv`](validation/stage1_constructs.tsv) | the 26 Stage 1 constructs with enzyme, prediction and notes |
| [`validation/ordering_additions.fasta`](validation/ordering_additions.fasta), [`.tsv`](validation/ordering_additions.tsv) | the reference promoters g7110 and g14250 and the standard leader: parts to order in addition to the round-1 sheet |
| [`validation/crosscheck_parts.fasta`](validation/crosscheck_parts.fasta), [`.tsv`](validation/crosscheck_parts.tsv) | the BbsI parts and the domesticated g4898, rebuilt independently of the generators and identical to the order sheet (not to be ordered again); the `.tsv` also records the native g4898, for which no clean enzyme exists |
| [`validation/stage3_truncation_ladder.tsv`](validation/stage3_truncation_ladder.tsv) | 83 truncations of the 14 promoters with enzyme and risks |
| [`validation/overhang_check.tsv`](validation/overhang_check.tsv) | digest check of every fragment in the repository, the additions and the cross-check parts |
| [`validation/power_table.tsv`](validation/power_table.tsv) | clones per construct for 80% power |
| [`validation/low_anchors.tsv`](validation/low_anchors.tsv), [`.fasta`](validation/low_anchors.fasta) | four low-expression anchor promoters (8 parts) that widen the predictor range from 2.6× to 531× (§6.5) |
| [`code/verify_overhangs.py`](code/verify_overhangs.py) | digestion check; use it on any future order |
| [`code/test_make_order_sheet.py`](code/test_make_order_sheet.py), [`code/test_make_runfree_variants.py`](code/test_make_runfree_variants.py) | run `make_order_sheet.py` and `make_runfree_variants.py` on this repository's inputs, with no manuscript drive, and check their output with the digestion simulation; the second also feeds its generator a synthetic set that forces BbsI and domestication; both fail if the committed order files are out of date |
| [`code/make_assay_manifest.py`](code/make_assay_manifest.py) | builds everything under `validation/`; first re-derives the round-1 parts and checks them against the order sheet |
| [`code/power_analysis.py`](code/power_analysis.py) | the power table (needs numpy and scipy) |
