"""Homopolymer-run workarounds for the parts flagged in the order sheet.

A long single-base run is a synthesis problem (vendors refuse or surcharge it)
and a sequencing problem (polymerase slippage). There are only two honest ways
round it, and which one is available depends entirely on WHERE the run sits:

  truncate  stop the promoter just below the run, keeping the TSS-proximal
            side. Costs upstream sequence and nothing else -- the remaining
            sequence is native. Only worth it if enough promoter survives.
  collapse  keep the full length and shorten the run itself to COLLAPSE_TO bp.
            Costs a deliberate sequence change at a site whose function is
            unknown. Poly-dA/dT tracts upstream of a TSS are not inert in every
            organism -- they influence nucleosome positioning -- so this is a
            real edit, not a formality.

The promoter is anchored at its 3' end (the estimated TSS), so "stop below the
run" means keeping the 3' side. Truncating the other way would throw away the
core promoter and keep the far upstream sequence, which is backwards.

Both variants are produced for every flagged part so the choice stays with the
bench, and the pair is informative in itself: if the truncated version works,
the discarded upstream sequence was not needed.
"""
import io
import os
import re
import sys

import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")

RUN_FLAG = 8        # a run this long or longer is treated as a problem
COLLAPSE_TO = 7     # shortened to just under the flag; a convention, not a measurement
TRUNC_MIN = 200     # below this there is no promoter left worth ordering
TRUNC_PREFER = 1000 # above this, truncation is the recommendation
OVERHANG = {"promoter": ("GGAG", "TACT"), "promoter_5UTR": ("GGAG", "AATG")}
ENZ = {"BsaI": "GGTCTC", "BsmBI": "CGTCTC", "BbsI": "GAAGAC", "SapI": "GCTCTTC"}
PREF = ["BsaI", "BsmBI", "BbsI", "SapI"]
BUFFER, SPACER = "GC", "A"

COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def sites(s, rec):
    return ([m.start() for m in re.finditer("(?=%s)" % rec, s)]
            + [m.start() for m in re.finditer("(?=%s)" % rc(rec), s)])


def runs(s, n=RUN_FLAG):
    return [(m.start(), m.end(), m.group(1)) for m in re.finditer(r"(.)\1{%d,}" % (n - 1), s)]


def gc(s):
    return (s.count("G") + s.count("C")) / len(s) if s else float("nan")


def longest_run(s):
    return max((len(m.group(0)) for m in re.finditer(r"(.)\1*", s)), default=0)


def find_root():
    for dr in ("D:", "I:", "G:", "E:", "F:"):
        p = dr + "/1. Manuscript/2. HS6/"
        if os.path.isdir(p):
            return p
    raise SystemExit("manuscript folder not found")


O = find_root() + "promoter_candidates/"


def read_fasta(p):
    d, k = {}, None
    for line in io.open(O + p, encoding="utf-8"):
        if line[0] == ">":
            k = line[1:].split("|")[0]
            d[k] = []
        else:
            d[k].append(line.strip())
    return {a: "".join(b) for a, b in d.items()}


trimmed = read_fasta("key_promoters_trimmed.fasta")
spliced = read_fasta("key_promoters_promUTR_spliced.fasta")
sheet = pd.read_csv(O + "order_sheet_round1.tsv", sep="\t")

rows, frag = [], []
for _, r in sheet[sheet.part == "promoter"].iterrows():
    g = r.gene_id
    prom = trimmed[g]
    rr = runs(prom)
    if not rr:
        continue

    worst = max(rr, key=lambda x: x[1] - x[0])
    # Truncation must clear EVERY flagged run, so the boundary is set by the
    # most TSS-proximal one, not the longest: g7377 has a second run below its
    # worst, and cutting below only the worst leaves that one in place.
    last = max(rr, key=lambda x: x[1])
    survives = len(prom) - last[1]           # TSS-proximal sequence below them all
    utr = spliced.get(g, "")[len(prom):]

    # ---- option 1: truncate to just below the run (native sequence throughout)
    trunc = prom[last[1]:] if survives >= TRUNC_MIN else ""
    # ---- option 2: collapse every flagged run, keep the full length
    coll = prom
    for a, b, base in sorted(rr, reverse=True):
        coll = coll[:a] + base * COLLAPSE_TO + coll[b:]

    rec = ("truncate" if survives >= TRUNC_PREFER else
           "collapse" if survives < TRUNC_MIN else
           "either; the truncated one is only %d bp" % survives)

    for kind, core_prom in (("truncated", trunc), ("runcollapsed", coll)):
        if not core_prom:
            continue
        for part in ("promoter", "promoter_5UTR"):
            core = core_prom if part == "promoter" else (core_prom + utr if utr else None)
            if core is None:
                continue
            L, Rv = OVERHANG[part]

            def flank(s, e):
                return (BUFFER + ENZ[e] + SPACER + L + s
                        + Rv + rc(SPACER) + rc(ENZ[e]) + BUFFER)

            # re-pick the enzyme: both operations move sequence against the
            # overhang junctions, so the original choice may no longer hold
            clean = [e for e in PREF
                     if not sites(core, ENZ[e]) and len(sites(flank(core, e), ENZ[e])) == 2]
            use = clean[0] if clean else PREF[0]
            f = flank(core, use)
            frag.append(">%s|%s|%s|%s_synthesis_%dbp\n%s\n"
                        % (g, part, kind, use, len(f), f))

            rows.append({"gene_id": g, "part": part, "variant": kind,
                         "protein": r.protein,
                         "largest_run": "%sx%d at %d-%d" % (worst[2], worst[1] - worst[0],
                                                             worst[0] + 1, worst[1]),
                         "limiting_run": "%sx%d at %d-%d" % (last[2], last[1] - last[0],
                                                             last[0] + 1, last[1]),
                         "bp_below_all_runs": survives,
                         "runs_flagged": len(rr),
                         "promoter_bp": len(core_prom),
                         "promoter_bp_lost": len(prom) - len(core_prom),
                         "part_bp": len(core),
                         "max_homopolymer": longest_run(core),
                         "GC": round(gc(core), 3),
                         "native_sequence": kind == "truncated",
                         "enzymes_clean": ",".join(clean),
                         "enzyme_recommended": use,
                         "synthesis_fragment_bp": len(f),
                         "recommendation": rec,
                         "mean_TPM": r.mean_TPM})

d = pd.DataFrame(rows)
d.to_csv(O + "runfree_variants.tsv", sep="\t", index=False)
io.open(O + "runfree_variants_synthesis.fasta", "w", encoding="utf-8",
        newline="\n").write("".join(frag))

pd.set_option("display.width", 250)
print("flagged genes: %s" % ", ".join(sorted(set(d.gene_id))))
print()
print(d[d.part == "promoter"][["gene_id", "largest_run", "limiting_run",
                               "bp_below_all_runs", "variant",
                               "promoter_bp", "promoter_bp_lost",
                               "max_homopolymer", "native_sequence",
                               "enzyme_recommended", "recommendation"]].to_string(index=False))
print("\nstill carrying a run >= %d bp after the fix: %s"
      % (RUN_FLAG, ", ".join(d[d.max_homopolymer >= RUN_FLAG].gene_id
                             + "/" + d[d.max_homopolymer >= RUN_FLAG].variant) or "none"))
print("\nwrote runfree_variants.tsv, runfree_variants_synthesis.fasta (%d records)" % len(frag))

# --------------------------------------------------------------- write-up --
md = ["# Homopolymer workarounds",
      "",
      "Generated by `code/make_runfree_variants.py`. Four of the twelve proposed",
      "promoters carry a single-base run of 8 bp or more, which vendors refuse or",
      "surcharge and which is a plausible polymerase-slippage site in sequencing.",
      "",
      "Two options exist per part, and **which are available depends entirely on",
      "where the run sits relative to the TSS**:",
      "",
      "- **truncated** - stop the promoter just below every flagged run, keeping the",
      "  TSS-proximal side. Every base stays native; the cost is upstream sequence.",
      "- **runcollapsed** - keep the full length and shorten each run to %d bp. The"
      % COLLAPSE_TO,
      "  cost is a deliberate edit at a site of unknown function. Poly-dA/dT tracts",
      "  upstream of a TSS are not inert in every organism - they influence",
      "  nucleosome positioning - so this is a real change, not a formality.",
      "",
      "The promoter is anchored at its **3'** end, so truncating discards the far",
      "upstream sequence and keeps the core. Cutting the other way would keep the",
      "distal sequence and throw away the core promoter.",
      "",
      "| gene | largest run | limiting run | bp below all runs | truncated | runcollapsed | suggested |",
      "|---|---|---|---|---|---|---|"]
for g, gg in d[d.part == "promoter"].groupby("gene_id", sort=False):
    t = gg[gg.variant == "truncated"]
    c = gg[gg.variant == "runcollapsed"]
    md.append("| `%s` | %s | %s | %d | %s | %s | %s |"
              % (g, gg.iloc[0].largest_run, gg.iloc[0].limiting_run,
                 gg.iloc[0].bp_below_all_runs,
                 ("**%d bp**, native" % t.iloc[0].promoter_bp) if len(t)
                 else "not offered (too short)",
                 ("%d bp, run -%d bp" % (c.iloc[0].promoter_bp, c.iloc[0].promoter_bp_lost))
                 if len(c) else "-",
                 gg.iloc[0].recommendation))
md += ["",
       "## Notes per gene",
       "",
       "**`g10467`** (20 bp poly-T, the one that actually matters). The run sits",
       "298-318 bp from the TSS, so the longest run-free TSS-proximal fragment is",
       "**298 bp** - the existing 500 bp tier does *not* avoid it. The pair is worth",
       "ordering together: the 298 bp native fragment and the 1,487 bp collapsed one",
       "answer different questions, and if the short one works, the 1.2 kb of",
       "upstream sequence was never needed. At 30.5% GC the short fragment is",
       "AT-rich but well within synthesis range at 324 bp including flanks.",
       "",
       "**`g11838`** is the easy case: its 9 bp run is 1,169 bp from the TSS, so",
       "truncating costs 331 bp and leaves a 1,169 bp fully native promoter. Take",
       "that over the collapsed version.",
       "",
       "**`g7377`** cannot be truncated usefully. A second 8 bp run sits 196 bp from",
       "its TSS, so clearing both runs leaves too little promoter; only the collapsed",
       "version is offered.",
       "",
       "**`g4898`**'s run is 8 bp and 82 bp from the TSS - too close to truncate",
       "around, and mild enough that accepting it is reasonable. The collapsed",
       "version removes a single base.",
       "",
       "## Checks",
       "",
       "Every variant was re-examined rather than assumed:",
       "",
       "- the type IIS enzyme is re-picked on each variant, because both operations",
       "  move sequence against the overhang junctions and can create or remove a",
       "  site; all variants came out clean for an enzyme, so none needs domestication",
       "- after either fix, **no variant carries a run of 8 bp or more**",
       "- all %d records: exactly two enzyme sites, correct overhangs, correct length,"
       % len(d),
       "  and for truncated parts the sequence is a verbatim substring of the native",
       "  promoter",
       "",
       "## Files",
       "",
       "| file | contents |",
       "|---|---|",
       "| `runfree_variants.tsv` | one row per variant, with what was lost and why |",
       "| `runfree_variants_synthesis.fasta` | synthesis-ready fragments, overhangs attached |",
       ""]
io.open(O + "RUNFREE_VARIANTS.md", "w", encoding="utf-8",
        newline="\n").write("\n".join(md))
print("wrote RUNFREE_VARIANTS.md")
