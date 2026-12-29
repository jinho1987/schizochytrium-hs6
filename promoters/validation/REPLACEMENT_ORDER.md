# Replacement order: the seven fragments with corrected overhangs

Only relevant if synthesis was ordered from the **first** version of
`order_sheet_round1_synthesis.fasta` or `runfree_variants_synthesis.fasta`
(repository state at commit `44e9165` or earlier). If nothing was ordered yet,
ignore this file and order from the current files, which are already correct.

## What was wrong

The first generators used one spacer length and one overhang length for every
type IIS enzyme. That is right for BsaI and BsmBI and wrong for two others:

| enzyme | cut geometry | consequence of assuming BsaI geometry |
|---|---|---|
| BbsI | `GAAGAC(2/6)` | cuts **2** nt from its site, so a 1-nt spacer yields `GAGN`, not `GGAG` |
| SapI | `GCTCTTC(1/4)` | leaves a **3**-nt overhang and cannot form a 4-nt MoClo fusion site at all |

Seven of the 35 fragments were affected. The other 28 are byte-identical to the
first version and **must not be reordered**.

## What to order

[`REPLACEMENT_ORDER.fasta`](REPLACEMENT_ORDER.fasta) — seven fragments, ready to
send as-is. Per-fragment detail is in
[`REPLACEMENT_ORDER.tsv`](REPLACEMENT_ORDER.tsv).

| gene | part | variant | was | now | part sequence changed? |
|---|---|---|---|---|---|
| `g227` | promoter | – | BbsI, 1526 bp | BbsI, **1528 bp** | no — spacer only |
| `g227` | promoter_5UTR | – | BbsI, 1576 bp | BbsI, **1578 bp** | no — spacer only |
| `g5973` | promoter | – | BbsI, 1526 bp | BbsI, **1528 bp** | no — spacer only |
| `g4898` | promoter | – | SapI, 1528 bp | **BsaI**, 1526 bp | **yes** — two bases |
| `g4898` | promoter_5UTR | – | SapI, 1607 bp | **BsaI**, 1605 bp | **yes** — two bases |
| `g4898` | promoter | runcollapsed | SapI, 1527 bp | **BsaI**, 1525 bp | **yes** — two bases |
| `g4898` | promoter_5UTR | runcollapsed | SapI, 1606 bp | **BsaI**, 1604 bp | **yes** — two bases |

The three BbsI fragments carry the **same promoter sequence** as before; only the
two-base spacer between the recognition site and the fusion site changed. The
four `g4898` fragments are different molecules: SapI cannot make a 4-nt overhang,
so the part was moved to BsaI, which required removing its two internal BsaI
sites (C>T at 192 and A>G at 299 from the promoter's 5' end, i.e. 1,309 and
1,202 bp from the TSS, both in the distal part). To test `g4898`'s native
sequence instead, assemble it by HiFi/Gibson from PCR — Stage 3f of the protocol
compares the two.

## Primers

[`REPLACEMENT_PRIMERS.tsv`](REPLACEMENT_PRIMERS.tsv) — five pairs, every one
changed on both the forward and the reverse oligo, because the tails reproduce
the fragment ends. Order these only if amplifying rather than synthesising.
The `g4898` primers amplify the **native** template, so the two base changes
still have to be introduced (overlap PCR) before Golden Gate.

## How this list was derived

[`code/make_replacement_order.py`](../code/make_replacement_order.py) diffs the
committed pre-fix order files against the current ones and emits exactly the
records whose sequence changed, so the list cannot drift from the repository.
It is not transcribed from the prose above. Independently,
[`code/verify_overhangs.py`](../code/verify_overhangs.py) simulates the digest of
all seven and reports 0 wrong.

Both checks are simulations. No fragment has been cloned.
