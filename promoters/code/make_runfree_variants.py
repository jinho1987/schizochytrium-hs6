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

Enzyme geometry matters as much as the overhang. Each enzyme cuts a fixed distance
from its recognition site, and that distance sets how many bases must sit between
the site and the overhang: 1 for BsaI and BsmBI, 2 for BbsI (see CUT). SapI leaves a
3-nt overhang, so it cannot carry a 4-nt fusion site: it is counted, never chosen.
An earlier version used a 1-nt spacer for every enzyme, which gave SapI fragments
(g4898) the wrong overhangs; with SapI excluded, g4898 has no clean enzyme left and
is domesticated for BsaI exactly as make_order_sheet.py does it. verify_overhangs.py
checks fragments by simulated digestion, and test_make_runfree_variants.py runs this
script and checks its output.

Usage:  python make_runfree_variants.py [--data-dir DIR] [--out-dir DIR]
With no arguments it reads and writes promoter_candidates/ on the manuscript drive,
as before. --data-dir lets it run without the drive: this repository's promoters/
folder holds a copy of every input. --out-dir keeps the outputs out of that folder.
"""
import argparse
import io
import os
import re
import sys
import textwrap

import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")

RUN_FLAG = 8        # a run this long or longer is treated as a problem
COLLAPSE_TO = 7     # shortened to just under the flag; a convention, not a measurement
TRUNC_MIN = 200     # below this there is no promoter left worth ordering
TRUNC_PREFER = 1000 # above this, truncation is the recommendation
OVERHANG = {"promoter": ("GGAG", "TACT"), "promoter_5UTR": ("GGAG", "AATG")}
ENZ = {"BsaI": "GGTCTC", "BsmBI": "CGTCTC", "BbsI": "GAAGAC", "SapI": "GCTCTTC"}
# Where each enzyme cuts, as (top strand, bottom strand) offsets from the 3' end of
# its recognition site. The top offset is the number of spacer bases between site
# and overhang; the difference is the overhang length. verify_overhangs.py holds an
# independent copy of this table and simulates the digestion.
CUT = {"BsaI": (1, 5), "BsmBI": (1, 5), "BbsI": (2, 6), "SapI": (1, 4)}
PREF = ["BsaI", "BsmBI", "BbsI", "SapI"]                   # order of preference
USABLE = [e for e in PREF if CUT[e][1] - CUT[e][0] == 4]   # can carry a 4-nt fusion site
BUFFER = "GC"          # 5' buffer so the enzyme has room to sit
SPACER_BASE = "A"      # filler base between recognition site and overhang
TSS_GUARD = 100        # a site this close to the TSS is flagged, not mutated

COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def spacer_for(enzyme):
    """The filler bases between recognition site and overhang that make `enzyme`
    cut so that the overhang is exactly a 4-nt MoClo fusion site."""
    top, bottom = CUT[enzyme]
    if bottom - top != 4:
        raise ValueError("%s leaves a %d-nt overhang, so it cannot carry a 4-nt "
                         "MoClo fusion site" % (enzyme, bottom - top))
    return SPACER_BASE * top


def sites(s, rec):
    """Every occurrence of the recognition site on either strand."""
    out = []
    for pat, strand in ((rec, "+"), (rc(rec), "-")):
        out += [(m.start(), strand) for m in re.finditer("(?=%s)" % pat, s)]
    return sorted(out)


def domesticate(s, rec, enzyme, tss_dist_of):
    """Disrupt every internal site with one base each. Returns (seq, notes).
    The same routine as in make_order_sheet.py, so a part gets the same changes in
    both (test_make_runfree_variants.py checks this against the separately built
    validation/ordering_additions.fasta)."""
    seq, notes = list(s), []
    for pos, strand in sites(s, rec):
        mid = pos + len(rec) // 2               # central base: least likely to
        old = s[mid]                            # sit in a recognised motif edge
        new = {"A": "G", "G": "A", "C": "T", "T": "C"}[old]   # transition
        d = tss_dist_of(mid)
        notes.append("%s@%d(%s)%s%d%s%s" % (enzyme, pos + 1, strand, old, mid + 1,
                                            new, "!TSS%d" % d if d < TSS_GUARD else ""))
        seq[mid] = new
    out = "".join(seq)
    # a transition can create a new site; iterate until clean or give up
    for _ in range(5):
        if not sites(out, rec):
            break
        pos, strand = sites(out, rec)[0]
        mid = pos + len(rec) // 2
        old = out[mid]
        new = {"A": "C", "G": "T", "C": "A", "T": "G"}[old]
        notes.append("%s@%d(%s)%s%d%s[2nd pass]" % (enzyme, pos + 1, strand, old, mid + 1, new))
        out = out[:mid] + new + out[mid + 1:]
    return out, notes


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
    raise SystemExit("manuscript folder not found; pass --data-dir (this repository's "
                     "promoters/ folder holds a copy of every input)")


ap = argparse.ArgumentParser(description="Build the homopolymer-free promoter variants.")
ap.add_argument("--data-dir", help="folder with the inputs (default: promoter_candidates/ "
                                    "on the manuscript drive)")
ap.add_argument("--out-dir", help="folder for the outputs (default: the data folder)")
args = ap.parse_args()
O = (args.data_dir or find_root() + "promoter_candidates/").rstrip("/\\") + "/"   # inputs
W = args.out_dir.rstrip("/\\") + "/" if args.out_dir else O                       # outputs
os.makedirs(W, exist_ok=True)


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

rows, frag, dom_counts, problems = [], [], {}, []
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
                """The orderable molecule: buffer, site, spacer, overhang, part, ...
                The spacer length depends on the enzyme (see CUT)."""
                sp = spacer_for(e)
                return (BUFFER + ENZ[e] + sp + L + s
                        + Rv + rc(sp) + rc(ENZ[e]) + BUFFER)

            # re-pick the enzyme: both operations move sequence against the
            # overhang junctions, so the original choice may no longer hold. Only
            # enzymes that can carry a 4-nt fusion site are candidates (USABLE):
            # SapI is counted but never chosen.
            counts = {e: len(sites(core, ENZ[e])) for e in PREF}
            clean = [e for e in USABLE
                     if not counts[e] and len(sites(flank(core, e), ENZ[e])) == 2]
            use = clean[0] if clean else USABLE[0]
            if clean:
                seq_out, notes = core, []
            else:
                print("!! %s %s %s: no enzyme that can carry a 4-nt fusion site is clean (%s)%s. "
                      "Domesticating for %s; or assemble the native sequence enzyme-free "
                      "(HiFi/Gibson)."
                      % (g, part, kind, ", ".join("%s %d" % (e, counts[e]) for e in USABLE),
                         "; SapI cuts nowhere inside but leaves a 3-nt overhang"
                         if counts["SapI"] == 0 else "", use))
                dom_counts.setdefault(g, dict(counts))
                # the TSS is where the promoter ends, i.e. before any 5'UTR
                tss = len(core_prom)
                seq_out, notes = domesticate(core, ENZ[use], use,
                                             lambda i, tss=tss: abs(tss - i))
            f = flank(seq_out, use)
            # Checked here, not assumed: the write-up below states that these hold.
            if len(sites(f, ENZ[use])) != 2:             # the two ends, nothing inside
                problems.append("%s %s %s: %d %s sites in the final fragment, expected 2"
                                % (g, part, kind, len(sites(f, ENZ[use])), use))
            native = prom if part == "promoter" else prom + utr
            if kind == "truncated" and not native.endswith(core):
                problems.append("%s %s truncated: not a verbatim 3' stretch of the native "
                                "sequence" % (g, part))
            if longest_run(seq_out) >= RUN_FLAG:
                problems.append("%s %s %s: still has a run of %d bp"
                                % (g, part, kind, longest_run(seq_out)))
            frag.append(">%s|%s|%s|%s_synthesis_%dbp%s\n%s\n"
                        % (g, part, kind, use, len(f), "|domesticated" if notes else "", f))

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
                         "max_homopolymer": longest_run(seq_out),
                         "GC": round(gc(seq_out), 3),
                         "native_sequence": kind == "truncated" and not notes,
                         "enzymes_clean": ",".join(clean),
                         "enzyme_recommended": use,
                         "domestication_needed": bool(notes),
                         "domestication_changes": ";".join(notes),
                         "synthesis_fragment_bp": len(f),
                         "recommendation": rec,
                         "mean_TPM": r.mean_TPM})

if problems:                       # write nothing rather than a bad "synthesis-ready" file
    raise SystemExit("not written, %d check(s) failed:\n  %s" % (len(problems), "\n  ".join(problems)))

d = pd.DataFrame(rows)
d.to_csv(W + "runfree_variants.tsv", sep="\t", index=False)
io.open(W + "runfree_variants_synthesis.fasta", "w", encoding="utf-8",
        newline="\n").write("".join(frag))

pd.set_option("display.width", 250)
print("flagged genes: %s" % ", ".join(sorted(set(d.gene_id))))
print()
print(d[d.part == "promoter"][["gene_id", "largest_run", "limiting_run",
                               "bp_below_all_runs", "variant",
                               "promoter_bp", "promoter_bp_lost",
                               "max_homopolymer", "native_sequence",
                               "enzyme_recommended", "recommendation"]].to_string(index=False))
if d.domestication_needed.any():
    print("\nvariants needing domestication (no usable enzyme is clean):")
    print(d[d.domestication_needed][["gene_id", "part", "variant", "enzyme_recommended",
                                     "domestication_changes"]].to_string(index=False))
print("\nstill carrying a run >= %d bp after the fix: %s"
      % (RUN_FLAG, ", ".join(d[d.max_homopolymer >= RUN_FLAG].gene_id
                             + "/" + d[d.max_homopolymer >= RUN_FLAG].variant) or "none"))
print("\nwrote runfree_variants.tsv, runfree_variants_synthesis.fasta (%d records)" % len(frag))

# --------------------------------------------------------------- write-up --
# The domestication wording is built from the results above, so it cannot drift out
# of step with them.
dd = d[d.domestication_needed].drop_duplicates("gene_id").set_index("gene_id")
dom_notes = []
for g in dd.index:
    c = dom_counts[g]
    n_changes = len(dd.loc[g, "domestication_changes"].split(";"))
    dom_notes += textwrap.wrap(
        "**`%s`** also needs domestication: no enzyme that can carry a 4-nt fusion site is "
        "clean (internal sites: %s)%s. Its run-free fragments are therefore %s fragments "
        "with %d single-base change%s (`domestication_changes`; the FASTA header says "
        "`domesticated`); `make_order_sheet.py` makes the same change. The alternative is "
        "to assemble the native sequence without a type IIS enzyme (HiFi or Gibson)."
        % (g, ", ".join("%s %d" % (e, c[e]) for e in USABLE),
           ", and SapI, which cuts nowhere inside, leaves a 3-nt overhang"
           if c["SapI"] == 0 else ", and SapI leaves a 3-nt overhang",
           dd.loc[g, "enzyme_recommended"], n_changes, "" if n_changes == 1 else "s"), 80) + [""]
n_dom = int(d.domestication_needed.sum())
dom_check = (textwrap.wrap(
    "- %d of the %d variants came out clean for an enzyme; the other %d (%s) needed "
    "domestication, as noted above" % (len(d) - n_dom, len(d), n_dom,
                                       ", ".join(sorted(set(d[d.domestication_needed].gene_id)))),
    80, subsequent_indent="  ")
    if n_dom else
    ["- every variant came out clean for an enzyme, so none needs domestication"])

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
       *dom_notes,
       "## Checks",
       "",
       "Every variant was re-examined rather than assumed:",
       "",
       "- the type IIS enzyme is re-picked on each variant, because both operations",
       "  move sequence against the overhang junctions and can create or remove a",
       "  site. Only enzymes that can carry a 4-nt fusion site are considered",
       "  (%s); SapI leaves a 3-nt overhang and is never chosen."
       % ", ".join(USABLE),
       *dom_check,
       "- after either fix, **no variant carries a run of 8 bp or more**",
       "- all %d records: exactly two enzyme sites and, for truncated parts, a sequence"
       % len(d),
       "  that is a verbatim 3' stretch of the native promoter (both checked when this",
       "  file is generated; nothing is written if one fails)",
       "- the overhangs each fragment gives after digestion are checked by simulation:",
       "  `python code/verify_overhangs.py runfree_variants_synthesis.fasta`",
       "",
       "## Files",
       "",
       "| file | contents |",
       "|---|---|",
       "| `runfree_variants.tsv` | one row per variant, with what was lost and why |",
       "| `runfree_variants_synthesis.fasta` | synthesis-ready fragments, overhangs attached |",
       ""]
io.open(W + "RUNFREE_VARIANTS.md", "w", encoding="utf-8",
        newline="\n").write("\n".join(md))
print("wrote RUNFREE_VARIANTS.md")
