# Candidate promoter sequences

Every sequence in this section, what is in it, and which file to use for what.
Generated from the files themselves, so the counts cannot drift from the data.

All promoter sequences are **anchored at their 3' end on the transcript start
site estimated from RNA-seq coverage**, not on the start codon. Cutting a
promoter shorter therefore removes sequence from the *upstream* end and keeps the
core promoter. The one thing this geometry makes easy to get wrong: a shorter
tier is not "the same promoter minus the far end of the gene" — it is the same
core with less upstream context.

## The sequence files

| file | tier or type | records | genes | shortest | longest | what it is |
|---|---|---|---|---|---|---|
| [`key_promoters_TSS_anchored_500bp.fasta`](key_promoters_TSS_anchored_500bp.fasta) | 500 bp tier | 53 | 53 | 346 bp | 500 bp | every key promoter cut to 500 bp from the estimated TSS |
| [`key_promoters_TSS_anchored_1000bp.fasta`](key_promoters_TSS_anchored_1000bp.fasta) | 1,000 bp tier | 53 | 53 | 346 bp | 1,000 bp | the same promoters at 1,000 bp |
| [`key_promoters_TSS_anchored_1500bp.fasta`](key_promoters_TSS_anchored_1500bp.fasta) | 1,500 bp tier | 53 | 53 | 346 bp | 1,500 bp | the same promoters at 1,500 bp |
| [`key_promoters_trimmed.fasta`](key_promoters_trimmed.fasta) | trimmed | 51 | 51 | 310 bp | 1,500 bp | neighbour-aware: pulled back to leave the upstream gene its terminator or its own promoter |
| [`key_promoters_5UTR.fasta`](key_promoters_5UTR.fasta) | 5'UTR only | 41 | 41 | 8 bp | 1,603 bp | the spliced leader alone, TACT…AATG |
| [`key_promoters_promUTR_spliced.fasta`](key_promoters_promUTR_spliced.fasta) | promoter + leader, spliced | 38 | 38 | 350 bp | 1,945 bp | promoter fused to the spliced 5'UTR, GGAG…AATG |
| [`key_promoters_promUTR_genomic.fasta`](key_promoters_promUTR_genomic.fasta) | promoter + leader, genomic | 38 | 38 | 350 bp | 3,103 bp | the same, leader intron kept |
| [`order_sheet_round1_synthesis.fasta`](order_sheet_round1_synthesis.fasta) | round 1, ready to order | 23 | 12 | 812 bp | 1,956 bp | the 12-promoter first round, flanked and domesticated |
| [`runfree_variants_synthesis.fasta`](runfree_variants_synthesis.fasta) | homopolymer workarounds | 12 | 4 | 324 bp | 1,877 bp | variants for the four promoters with a run a vendor may refuse |
| [`validation/REPLACEMENT_ORDER.fasta`](validation/REPLACEMENT_ORDER.fasta) | corrections | 7 | 3 | 1,525 bp | 1,605 bp | the 7 fragments whose overhangs were wrong in the first version |
| [`validation/ordering_additions.fasta`](validation/ordering_additions.fasta) | reference parts | 5 | 3 | 76 bp | 1,576 bp | g7110 and g14250 reference promoters, and the standard leader |
| [`validation/low_anchors.fasta`](validation/low_anchors.fasta) | low-expression anchors | 8 | 4 | 498 bp | 1,653 bp | 4 anchor promoters that widen the predictor range (§6.5) |
| [`validation/crosscheck_parts.fasta`](validation/crosscheck_parts.fasta) | cross-check | 5 | 3 | 1,526 bp | 1,605 bp | rebuilt independently to confirm the generators; do not order |

Totals: **387 records across 13 files**, 431,488 bp of sequence.

## Which file do I want?

| if you want to… | use |
|---|---|
| order the first round now | [`order_sheet_round1_synthesis.fasta`](order_sheet_round1_synthesis.fasta) plus [`validation/REPLACEMENT_ORDER.fasta`](validation/REPLACEMENT_ORDER.fasta) for the 7 corrected fragments, and [`validation/ordering_additions.fasta`](validation/ordering_additions.fasta) for the reference parts |
| see all 56 key promoters | the three `key_promoters_TSS_anchored_*` tiers |
| keep the native leader | [`key_promoters_promUTR_spliced.fasta`](key_promoters_promUTR_spliced.fasta) |
| avoid disturbing the upstream gene | [`key_promoters_trimmed.fasta`](key_promoters_trimmed.fasta) |
| test whether RNA-seq predicts strength | add [`validation/low_anchors.fasta`](validation/low_anchors.fasta) |
| know why a promoter was chosen | [`key_promoters_final.tsv`](key_promoters_final.tsv) |
| see the estimated transcript starts | [`tss_estimates_6libs.tsv`](tss_estimates_6libs.tsv) |

## Naming

FASTA headers are `gene|annotation|…`, where the trailing fields record the part
type, the length and, for an orderable fragment, the enzyme. A fragment whose
header says `synthesis` carries its type IIS flanks and is the molecule to order;
one without them is the biological sequence only.

## Verification

Every orderable fragment is checked by simulated digestion
([`code/verify_overhangs.py`](https://github.com/jinho1987/schizochytrium-hs6/blob/main/promoters/code/verify_overhangs.py)),
which cuts at the real offset for each enzyme rather than assuming one:
**0 of 55 fragments give the wrong overhang**. An earlier version of the order
sheet did have 7 wrong, because the check assumed BsaI's 1-nt spacer for every
enzyme; BbsI cuts 2 nt out, and SapI leaves a 3-nt overhang and cannot form a
4-nt fusion site at all. Those 7 are in
[`validation/REPLACEMENT_ORDER.md`](validation/REPLACEMENT_ORDER.md) — the other
28 are byte-identical to the first version and must not be reordered.

## These are predictions

None of these promoters has been tested in cells. They were selected from
transcript abundance across six RNA-seq libraries, and transcript abundance is
not promoter strength: mRNA stability, a mis-placed transcript start, or a
missing leader or intron can each break the link. The staged plan for testing
them, and an honest account of what that test can and cannot resolve, is in
[`VALIDATION_PROTOCOL.md`](VALIDATION_PROTOCOL.md).
