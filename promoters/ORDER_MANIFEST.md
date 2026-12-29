# What to order

One consolidated list, generated from the order files themselves
([`code/make_order_manifest.py`](https://github.com/jinho1987/schizochytrium-hs6/blob/main/promoters/code/make_order_manifest.py)),
so it cannot drift from the sequences. Nothing here has been tested in cells.

There are two situations, and they need different orders. **Read the right one.**

## A. Ordering fresh (nothing ordered yet)

Order [`validation/order_manifest_fresh.fasta`](validation/order_manifest_fresh.fasta)
— **36 fragments, 49,282 bp**. That file already contains the corrected overhangs, so
**do not also order `validation/REPLACEMENT_ORDER.fasta`**; it exists only for case B.

| set | parts | bp | what it is |
|---|---|---|---|
| the 12-promoter panel | 15 | 22,073 | the 12-promoter first round |
| homopolymer workarounds (chosen variants) | 8 | 10,802 | homopolymer workaround; replaces the panel part for this gene |
| reference promoters + leader | 5 | 6,277 | in-cis reference promoters and the standard leader |
| low-expression anchors | 8 | 10,130 | low-expression anchors that widen the predictor range |
| **total** | **36** | **49,282** | |

## B. Topping up an order already placed against the first sheet

The first version of the order sheet gave the wrong overhang for 7 of its 35
fragments. If you ordered it, you need only:

| | |
|---|---|
| the 7 corrected fragments | [`validation/REPLACEMENT_ORDER.fasta`](validation/REPLACEMENT_ORDER.fasta) and [`REPLACEMENT_ORDER.md`](validation/REPLACEMENT_ORDER.md) |
| the 5 reference parts | [`validation/ordering_additions.fasta`](validation/ordering_additions.fasta) |
| the 8 anchors | [`validation/low_anchors.fasta`](validation/low_anchors.fasta) |

**The other 28 fragments of the first sheet are byte-identical to what you
already have. Do not reorder them.**

## Why some panel parts are not in the fresh list

Four promoters carry a homopolymer run a vendor may refuse, so a workaround
variant is ordered **instead of** the panel part, not in addition to it. Ordering
the panel plus all twelve variants would buy these four promoters two or three
times.

| gene | ordered instead | why |
|---|---|---|
| `g11838` | truncated variant | 1,169 bp native truncation clears the 9 bp T run |
| `g10467` | runcollapsed variant | the 20 bp T run sits 298 bp from the TSS; truncating keeps only 298 bp, so the collapsed variant is preferred |
| `g7377` | runcollapsed variant | collapse only; no truncation clears the run |
| `g4898` | runcollapsed variant | collapse only; also domesticated for BsaI |

## Primers, if you amplify instead of synthesising

| set | file |
|---|---|
| panel | [`order_sheet_round1_primers.tsv`](order_sheet_round1_primers.tsv) |
| corrected 7 | [`validation/REPLACEMENT_PRIMERS.tsv`](validation/REPLACEMENT_PRIMERS.tsv) |
| anchors | [`validation/low_anchors_primers.tsv`](validation/low_anchors_primers.tsv) |

Tails are sliced off the finished fragment in every case, so the PCR product and
the synthetic version carry the same overhangs by construction.

## Verification

Every fragment in the fresh list was re-digested in simulation by this script,
independently of the generator that built it: **0 of 36 fragments give the wrong overhang**. The wider check over all
order files is [`code/verify_overhangs.py`](https://github.com/jinho1987/schizochytrium-hs6/blob/main/promoters/code/verify_overhangs.py).

Before you spend anything, read the *At a glance* table in
[`VALIDATION_PROTOCOL.md`](VALIDATION_PROTOCOL.md): **Stage 0 comes before the
full panel**, and it is about three weeks.
