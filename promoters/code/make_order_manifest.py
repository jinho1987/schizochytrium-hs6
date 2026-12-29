"""One consolidated list of what to order, assembled from the order files themselves.

The section now has four sets of orderable fragments, built at different times:

  order_sheet_round1_synthesis.fasta   the 12-promoter panel        23 parts
  validation/ordering_additions.fasta  reference promoters + leader  5 parts
  validation/low_anchors.fasta         low-expression anchors        8 parts
  runfree_variants_synthesis.fasta     homopolymer ALTERNATIVES     12 parts

Reading those four files as a shopping list gets two things wrong, both
expensive, and this script exists to stop both.

1. The run-free variants are **alternatives**, not additions. Each replaces a
   part of the panel for one of four promoters whose sequence carries a
   homopolymer a vendor may refuse. Ordering the panel and all twelve variants
   buys the same four promoters two or three times over.

2. `validation/REPLACEMENT_ORDER.fasta` is **only** for someone who already
   ordered the first version of the sheet, which gave the wrong overhang for
   seven fragments. The generators were fixed and the main files regenerated, so
   a fresh order from `order_sheet_round1_synthesis.fasta` is already correct and
   must NOT also buy the replacements.

So the manifest is emitted as two explicit paths -- ordering fresh, or topping up
an existing order -- and every row carries where it came from and why.

Writes ORDER_MANIFEST.md, validation/order_manifest.tsv and, for a fresh order,
validation/order_manifest_fresh.fasta. Run: python3 code/make_order_manifest.py
"""
import io
import os
import re
import subprocess
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
os.chdir(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.stdout.reconfigure(encoding="utf-8")

from oligo import ENZ  # noqa: E402

# gene -> the run-free variant that should be ordered instead, and why
RUNFREE_ADVICE = {
    "g11838": ("truncated", "1,169 bp native truncation clears the 9 bp T run"),
    "g10467": ("runcollapsed", "the 20 bp T run sits 298 bp from the TSS; truncating "
                               "keeps only 298 bp, so the collapsed variant is preferred"),
    "g7377":  ("runcollapsed", "collapse only; no truncation clears the run"),
    "g4898":  ("runcollapsed", "collapse only; also domesticated for BsaI"),
}
SETS = [
    ("order_sheet_round1_synthesis.fasta", "panel", "the 12-promoter first round"),
    ("validation/ordering_additions.fasta", "reference",
     "in-cis reference promoters and the standard leader"),
    ("validation/low_anchors.fasta", "anchor",
     "low-expression anchors that widen the predictor range"),
    ("runfree_variants_synthesis.fasta", "alternative",
     "homopolymer workaround; replaces the panel part for this gene"),
]


def read_fasta(path):
    out, name, buf = [], None, []
    for line in io.open(path, encoding="utf-8"):
        if line.startswith(">"):
            if name:
                out.append((name, "".join(buf)))
            name, buf = line[1:].strip(), []
        else:
            buf.append(line.strip())
    if name:
        out.append((name, "".join(buf)))
    return out


def enzyme_of(header):
    for e in ENZ:
        if re.search(r"\b%s_synthesis" % e, header):
            return e
    return ""


rows = []
for path, role, why in SETS:
    for header, seq in read_fasta(path):
        f = header.split("|")
        gene, part = f[0], f[1]
        variant = f[2] if len(f) > 3 and f[2] in ("runcollapsed", "truncated", "anchor") else ""
        e = enzyme_of(header)
        rows.append({"gene_id": gene, "part": part, "role": role, "variant": variant,
                     "enzyme": e, "fragment_bp": len(seq),
                     "domesticated": "domesticated" in header,
                     "source_file": path, "header": header, "seq": seq, "why": why})

d = pd.DataFrame(rows)

# --- which parts a fresh order should actually buy -------------------------
keep, drop = [], []
for i, r in d.iterrows():
    if r.role == "alternative":
        want, _ = RUNFREE_ADVICE.get(r.gene_id, (None, None))
        (keep if r.variant == want else drop).append(i)
    elif r.role == "panel" and r.gene_id in RUNFREE_ADVICE:
        drop.append(i)                       # superseded by its chosen variant
    else:
        keep.append(i)
d["in_fresh_order"] = d.index.isin(keep)
d["reason"] = ""
for i in drop:
    r = d.loc[i]
    if r.role == "alternative":
        d.loc[i, "reason"] = "not the recommended variant for %s" % r.gene_id
    else:
        w, note = RUNFREE_ADVICE[r.gene_id]
        d.loc[i, "reason"] = "superseded by the %s variant (%s)" % (w, note)

fresh = d[d.in_fresh_order]
assert fresh.groupby(["gene_id", "part"]).size().max() == 1, "a gene/part is ordered twice"

# --- digest check, delegated to the verified simulator -----------------------
# An earlier draft of this script re-implemented the digestion here and got the
# right-hand overhang reverse-complemented, reporting every correct fragment as
# wrong. There is no reason for a second implementation: verify_overhangs.py is
# the independent, test-covered one, so the manifest is checked by running it on
# exactly the file the manifest tells you to order.
io.open("validation/order_manifest_fresh.fasta", "w", encoding="utf-8", newline="\n").write(
    "".join(">%s\n%s\n" % (r.header, r.seq) for _, r in fresh.iterrows()))
d.drop(columns=["seq"]).to_csv("validation/order_manifest.tsv", sep="\t", index=False)

chk = subprocess.run([sys.executable, "-I", "-X", "utf8",
                      os.path.join("code", "verify_overhangs.py"),
                      "validation/order_manifest_fresh.fasta"],
                     capture_output=True, text=True)
verdict = (chk.stdout.strip().splitlines() or ["no output"])[-1]
if chk.returncode != 0:
    raise SystemExit("verify_overhangs.py rejected the fresh order list:\n" + chk.stdout + chk.stderr)

bp = int(fresh.fragment_bp.sum())
by_role = fresh.groupby("role").agg(parts=("part", "size"), bp=("fragment_bp", "sum"))

out = io.open("ORDER_MANIFEST.md", "w", encoding="utf-8", newline="\n")
w = out.write
w("""# What to order

One consolidated list, generated from the order files themselves
([`code/make_order_manifest.py`](https://github.com/jinho1987/schizochytrium-hs6/blob/main/promoters/code/make_order_manifest.py)),
so it cannot drift from the sequences. Nothing here has been tested in cells.

There are two situations, and they need different orders. **Read the right one.**

## A. Ordering fresh (nothing ordered yet)

Order [`validation/order_manifest_fresh.fasta`](validation/order_manifest_fresh.fasta)
— **%d fragments, %s bp**. That file already contains the corrected overhangs, so
**do not also order `validation/REPLACEMENT_ORDER.fasta`**; it exists only for case B.

| set | parts | bp | what it is |
|---|---|---|---|
""" % (len(fresh), format(bp, ",")))
LABEL = {"panel": "the 12-promoter panel", "reference": "reference promoters + leader",
         "anchor": "low-expression anchors", "alternative": "homopolymer workarounds (chosen variants)"}
for role in ["panel", "alternative", "reference", "anchor"]:
    if role in by_role.index:
        r = by_role.loc[role]
        w("| %s | %d | %s | %s |\n" % (LABEL[role], r.parts, format(int(r.bp), ","),
                                       d[d.role == role].why.iloc[0]))
w("""| **total** | **%d** | **%s** | |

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
""" % (len(fresh), format(bp, ",")))
for g, (v, note) in RUNFREE_ADVICE.items():
    w("| `%s` | %s variant | %s |\n" % (g, v, note))
w("""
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
independently of the generator that built it: **%s**. The wider check over all
order files is [`code/verify_overhangs.py`](https://github.com/jinho1987/schizochytrium-hs6/blob/main/promoters/code/verify_overhangs.py).

Before you spend anything, read the *At a glance* table in
[`VALIDATION_PROTOCOL.md`](VALIDATION_PROTOCOL.md): **Stage 0 comes before the
full panel**, and it is about three weeks.
""" % verdict)
out.close()

print("fresh order: %d fragments, %s bp" % (len(fresh), format(bp, ",")))
print(by_role.to_string())
print("excluded from the fresh order: %d" % (~d.in_fresh_order).sum())
print("digest check on the fresh list:", verdict)
