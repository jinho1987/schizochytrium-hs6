"""Order sheet for the proposed first cloning round.

Takes the 12 promoters in cloning_round1_proposed.tsv and, for each, works out
what would actually be ordered:

  - which type IIS enzyme can assemble it without touching the sequence
  - where the internal sites are, and a concrete single-base change for each if
    domestication is unavoidable
  - a synthesis-ready fragment with MoClo overhangs already on it
  - PCR primers to amplify the same part from genomic DNA instead

Two part types per gene, because both are defensible:
  promoter        trimmed promoter only          GGAG ... TACT
  promoter_5UTR   trimmed promoter + 5'UTR       GGAG ... AATG
The second is skipped where the estimated 5'UTR is 0 bp. The spliced 5'UTR is
used when one exists, since an intron the host must splice is a liability in a
construct; the genomic version is in the FASTA already if that is preferred.

Overhangs follow the MoClo / plant syntax convention (Weber 2011, Engler 2014),
so the parts drop into a level-0 promoter position. If your lab uses different
fusion sites, change OVERHANG below -- nothing else depends on it.

Enzyme geometry matters as much as the overhang. Each enzyme cuts a fixed distance
from its recognition site, and that distance sets how many bases must sit between
the site and the overhang: 1 for BsaI and BsmBI, 2 for BbsI (see CUT). SapI leaves a
3-nt overhang, so it cannot carry a 4-nt fusion site: it is counted, never chosen.
An earlier version used a 1-nt spacer for every enzyme, which gave BbsI and SapI
fragments the wrong overhangs. verify_overhangs.py checks fragments by simulated
digestion, and test_make_order_sheet.py runs this script and checks its output.

Usage:  python make_order_sheet.py [--data-dir DIR] [--out-dir DIR]
With no arguments it reads and writes promoter_candidates/ on the manuscript drive,
as before. --data-dir lets it run without the drive: this repository's promoters/
folder holds a copy of every input. --out-dir keeps the outputs out of that folder.

Caveats stated in the output, not buried here:
  - Tm is a nearest-neighbour estimate (SantaLucia unified, 50 mM monovalent,
    250 nM primer). Check against your supplier's calculator before ordering.
  - Primer specificity is NOT checked. Nothing here blasts the primers against
    the assembly; do that before committing.
  - Domestication changes are chosen to disrupt the recognition site with the
    fewest bases, not because any base is known to be unimportant. A site close
    to the TSS is flagged rather than silently mutated.
"""
import argparse
import io
import os
import re
import sys
import textwrap
from math import log

import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")

# MoClo level-0 fusion sites: promoter alone ends TACT, promoter+5'UTR ends AATG
OVERHANG = {"promoter": ("GGAG", "TACT"), "promoter_5UTR": ("GGAG", "AATG")}
ENZ = {  # name: recognition site
    "BsaI":  "GGTCTC",
    "BsmBI": "CGTCTC",
    "BbsI":  "GAAGAC",
    "SapI":  "GCTCTTC",
}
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
TM_TARGET, TM_LO, TM_HI = 62.0, 58.0, 66.0
PRIMER_MIN, PRIMER_MAX = 18, 45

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


# ---- nearest-neighbour Tm (SantaLucia & Hicks 2004 unified parameters) ----
NN = {
    "AA": (-7.6, -21.3), "TT": (-7.6, -21.3),
    "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}
INIT = {"G": (0.1, -2.8), "C": (0.1, -2.8), "A": (2.3, 4.1), "T": (2.3, 4.1)}
R = 1.9872


def tm(s, na=0.05, ct=0.25e-6):
    s = s.upper()
    if len(s) < 8 or any(c not in "ACGT" for c in s):
        return float("nan")
    dh, ds = 0.0, 0.0
    for a, b in INIT[s[0]], INIT[s[-1]]:
        dh += a
        ds += b
    for i in range(len(s) - 1):
        a, b = NN[s[i:i + 2]]
        dh += a
        ds += b
    ds += 0.368 * (len(s) - 1) * log(na)          # salt correction
    return dh * 1000 / (ds + R * log(ct / 4)) - 273.15


def gc(s):
    return (s.count("G") + s.count("C")) / len(s) if s else float("nan")


def longest_run(s):
    return max((len(m.group(0)) for m in re.finditer(r"(.)\1*", s)), default=0)


def sites(s, rec):
    """Every occurrence of the recognition site on either strand."""
    out = []
    for pat, strand in ((rec, "+"), (rc(rec), "-")):
        out += [(m.start(), strand) for m in re.finditer("(?=%s)" % pat, s)]
    return sorted(out)


def domesticate(s, rec, enzyme, tss_dist_of):
    """Disrupt every internal site with one base each. Returns (seq, notes)."""
    seq, notes = list(s), []
    for pos, strand in sites(s, rec):
        site = s[pos:pos + len(rec)]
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


def pick_primer(template, want_rev=False):
    """Pick the annealing stretch whose Tm sits closest to TM_TARGET.

    The 5' end is fixed by the part boundary, so only the length can vary -- a
    real designer would slide the start, which we cannot do here. Runs and GC
    are therefore penalised, not rejected: on a G-rich boundary every length is
    awkward, and the least-bad primer is more useful than a fallback.
    """
    best = None
    for n in range(PRIMER_MIN, PRIMER_MAX + 1):
        if n > len(template):
            break
        a = rc(template[-n:]) if want_rev else template[:n]
        t, g, run = tm(a), gc(a), longest_run(a)
        score = (abs(t - TM_TARGET)
                 + 2.0 * max(0, run - 5)
                 + 20.0 * max(0.0, 0.30 - g, g - 0.70)
                 + (0 if a[-1] in "GC" else 0.5))
        if best is None or score < best[0]:
            best = (score, a, t, g, run)
    return best[1:]


def find_root():
    for dr in ("D:", "I:", "G:", "E:", "F:"):
        p = dr + "/1. Manuscript/2. HS6/"
        if os.path.isdir(p):
            return p
    raise SystemExit("manuscript folder not found; pass --data-dir (this repository's "
                     "promoters/ folder holds a copy of every input)")


ap = argparse.ArgumentParser(description="Build the round-1 order sheet.")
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
genomic = read_fasta("key_promoters_promUTR_genomic.fasta")
cl = pd.read_csv(O + "cloning_round1_proposed.tsv", sep="\t").set_index("gene_id")
var = pd.read_csv(O + "promoter_variants_summary.tsv", sep="\t").set_index("gene_id")

rows, frag, prim = [], [], []
for g, r in cl.iterrows():
    if g not in trimmed:
        print("!! %s has no trimmed promoter (below the 300 bp floor); skipped" % g)
        continue
    prom = trimmed[g]
    utr_src = "spliced" if g in spliced else ("genomic" if g in genomic else None)
    fused = (spliced if utr_src == "spliced" else genomic).get(g) if utr_src else None

    for part in ("promoter", "promoter_5UTR"):
        if part == "promoter":
            core = prom
        else:
            if not fused:
                continue
            core = fused
        L, Rv = OVERHANG[part]

        def flank(s, e):
            """The orderable molecule: buffer, site, spacer, overhang, part, ...
            The spacer length depends on the enzyme (see CUT)."""
            sp = spacer_for(e)
            return (BUFFER + ENZ[e] + sp + L + s
                    + Rv + rc(sp) + rc(ENZ[e]) + BUFFER)

        # An enzyme is only usable if the ASSEMBLED fragment carries exactly the
        # two intended sites. Joining an overhang to the part can create a third
        # -- GGAG followed by a part starting ACC spells GAGACC, a reverse BsaI
        # site -- which counting sites in the part alone does not catch. Only
        # enzymes that can carry a 4-nt fusion site are candidates (USABLE): SapI
        # is counted for the table but never chosen.
        counts = {e: len(sites(core, ENZ[e])) for e in PREF}
        clean = [e for e in USABLE
                 if counts[e] == 0 and len(sites(flank(core, e), ENZ[e])) == 2]
        junction_only = [e for e in USABLE if counts[e] == 0 and e not in clean]
        use = clean[0] if clean else USABLE[0]
        if not clean:
            print("!! %s %s: no enzyme that can carry a 4-nt fusion site is clean (%s)%s. "
                  "Domesticating for %s; or assemble the native sequence enzyme-free "
                  "(HiFi/Gibson)."
                  % (g, part, ", ".join("%s %d" % (e, counts[e]) for e in USABLE),
                     "; SapI cuts nowhere inside but leaves a 3-nt overhang"
                     if counts["SapI"] == 0 else "", use))

        # distance of a position from the TSS (the promoter's 3' end)
        plen = len(prom)
        tss_dist_of = (lambda i, plen=plen: abs(plen - i))

        if clean:
            seq_out, notes = core, []
        else:
            seq_out, notes = domesticate(core, ENZ[use], use, tss_dist_of)

        frag_seq = flank(seq_out, use)
        if len(sites(frag_seq, ENZ[use])) != 2:      # the two ends, nothing inside
            print("!! %s %s: %d %s sites in the final fragment, expected 2"
                  % (g, part, len(sites(frag_seq, ENZ[use])), use))
        frag.append(">%s|%s|%s_synthesis_%dbp%s\n%s\n"
                    % (g, part, use, len(frag_seq), "|domesticated" if notes else "", frag_seq))

        # PCR route: amplify the native sequence, tails carry the same overhangs
        f_an, f_tm, f_gc, f_run = pick_primer(core, False)
        r_an, r_tm, r_gc, r_run = pick_primer(core, True)
        # Take both tails straight off the fragment rather than rebuilding them,
        # so the PCR product and the synthetic fragment cannot drift apart.
        head = len(BUFFER + ENZ[use] + spacer_for(use) + L)
        f_tail = frag_seq[:head]
        r_tail = rc(frag_seq[-head:])
        prim.append({"gene_id": g, "part": part, "enzyme": use,
                     "fwd_primer": f_tail + f_an, "fwd_anneal_nt": len(f_an),
                     "fwd_Tm_C": round(f_tm, 1), "fwd_GC": round(f_gc, 3),
                     "rev_primer": r_tail + r_an, "rev_anneal_nt": len(r_an),
                     "rev_Tm_C": round(r_tm, 1), "rev_GC": round(r_gc, 3),
                     "dTm_C": round(abs(f_tm - r_tm), 1),
                     "product_bp": len(frag_seq),
                     "note": ("the native template keeps its internal %s site(s): add the "
                              "domestication changes (e.g. overlap PCR) before Golden Gate"
                              % use if notes else "")})

        rows.append({"gene_id": g, "kind": r["kind"], "protein": r["protein"],
                     "part": part, "part_bp": len(core),
                     "promoter_bp": plen,
                     "UTR_bp": (len(core) - plen) if part == "promoter_5UTR" else 0,
                     "UTR_source": utr_src if part == "promoter_5UTR" else "",
                     "orientation": var.loc[g, "orientation"],
                     "GC": round(gc(core), 3), "max_homopolymer": longest_run(core),
                     "BsaI": counts["BsaI"], "BsmBI": counts["BsmBI"],
                     "BbsI": counts["BbsI"], "SapI": counts["SapI"],
                     "enzyme_recommended": use,
                     "enzymes_clean": ",".join(clean),
                     "enzymes_rejected_junction_site": ",".join(junction_only),
                     "domestication_needed": not bool(clean),
                     "domestication_changes": ";".join(notes),
                     "synthesis_fragment_bp": len(frag_seq),
                     "synthesis_risk": ";".join(
                         ([">=8bp homopolymer (%d)" % longest_run(core)]
                          if longest_run(core) >= 8 else [])
                         + (["GC %.0f%% outside 35-65%%" % (gc(core) * 100)]
                            if not 0.35 <= gc(core) <= 0.65 else [])),
                     "mean_TPM": r["mean_TPM"], "type_IIS_sites_old_region": r["type_IIS_sites"]})

d = pd.DataFrame(rows)
p = pd.DataFrame(prim)
_band = p.set_index(["gene_id", "part"])
d["PCR_Tm_in_band"] = [bool(TM_LO <= _band.loc[(g, k), "fwd_Tm_C"] <= TM_HI
                            and TM_LO <= _band.loc[(g, k), "rev_Tm_C"] <= TM_HI)
                       for g, k in zip(d.gene_id, d.part)]
d.to_csv(W + "order_sheet_round1.tsv", sep="\t", index=False)
p.to_csv(W + "order_sheet_round1_primers.tsv", sep="\t", index=False)
io.open(W + "order_sheet_round1_synthesis.fasta", "w", encoding="utf-8",
        newline="\n").write("".join(frag))

pd.set_option("display.width", 250)
print("parts: %d (%d promoter-only, %d promoter+5'UTR)"
      % (len(d), (d.part == "promoter").sum(), (d.part == "promoter_5UTR").sum()))
print("\nenzyme that needs no domestication:")
print(d[~d.domestication_needed].groupby("part").enzyme_recommended.value_counts().to_string())
print("\nparts needing domestication: %d" % d.domestication_needed.sum())
if d.domestication_needed.any():
    print(d[d.domestication_needed][["gene_id", "part", "enzyme_recommended",
                                     "domestication_changes"]].to_string(index=False))
print("\nsynthesis risks:")
_rk = d[d.synthesis_risk != ""][["gene_id", "part", "synthesis_risk"]]
print(_rk.to_string(index=False) if len(_rk) else "  none")
print("\nsynthesis difficulty (GC and longest homopolymer):")
print(d[d.part == "promoter"][["gene_id", "part_bp", "GC", "max_homopolymer",
                               "BsaI", "BsmBI", "BbsI", "SapI",
                               "enzyme_recommended"]].to_string(index=False))
print("\nprimer Tm spread: fwd %.1f-%.1f, rev %.1f-%.1f, max |dTm| %.1f"
      % (p.fwd_Tm_C.min(), p.fwd_Tm_C.max(), p.rev_Tm_C.min(), p.rev_Tm_C.max(),
         p.dTm_C.max()))
out_of_band = p[(p.fwd_Tm_C < TM_LO) | (p.fwd_Tm_C > TM_HI)
                | (p.rev_Tm_C < TM_LO) | (p.rev_Tm_C > TM_HI)]
print("primers outside %g-%g C: %s"
      % (TM_LO, TM_HI, ", ".join(out_of_band.gene_id + "/" + out_of_band.part) or "none"))
print("\nwrote order_sheet_round1.tsv, order_sheet_round1_primers.tsv, "
      "order_sheet_round1_synthesis.fasta")

# ------------------------------------------------------------- order sheet --
# The enzyme-choice paragraph is built from the results above, so it cannot drift
# out of step with them.
prom_rows = d[d.part == "promoter"]
dd = d[d.domestication_needed].drop_duplicates("gene_id").set_index("gene_id")


def _names(gs):
    return ", ".join("`%s`" % g for g in gs)


by_enz = {e: [g for g, en, dm in zip(prom_rows.gene_id, prom_rows.enzyme_recommended,
                                     prom_rows.domestication_needed) if en == e and not dm]
          for e in USABLE}
_rest = "; ".join("%s with %s" % (_names(by_enz[e]), e) for e in USABLE[1:] if by_enz[e])
_assign = "%d of the %d promoters assemble with %s as they are%s." % (
    len(by_enz[USABLE[0]]), len(prom_rows), USABLE[0], "; " + _rest if _rest else "")
_lead = ("Every part has at least one enzyme that cuts nowhere inside it and can carry "
         "a 4-nt fusion site")
if len(dd):
    _who = "; ".join("%s (internal sites: %s)"
                     % (_names([g]), ", ".join("%s %d" % (e, dd.loc[g, e]) for e in USABLE))
                     for g in dd.index)
    enz_md = textwrap.wrap(
        "%s, except %s. SapI is not an option, since it leaves a 3-nt overhang. Those "
        "promoters are therefore **domesticated** for %s, one base changed per site "
        "(`domestication_changes`; the FASTA header says `domesticated`), and every other "
        "promoter keeps its native sequence. The alternative is to assemble the native "
        "sequence without a type IIS enzyme (HiFi or Gibson assembly). %s"
        % (_lead, _who, USABLE[0], _assign), 80)
    pcr_dom_md = textwrap.wrap(
        "For the domesticated promoter(s) %s the primers amplify the native template, which "
        "still carries the internal site(s), so the PCR product needs the same base changes "
        "(for example by overlap PCR) before Golden Gate; the `note` column of the primer "
        "table says so." % _names(dd.index), 80) + [""]
else:
    enz_md = textwrap.wrap("%s, so **no domestication is needed** - no base of any promoter "
                           "is altered. %s" % (_lead, _assign), 80)
    pcr_dom_md = []

md = ["# Cloning round 1 order sheet",
      "",
      "Generated by `code/make_order_sheet.py` from `cloning_round1_proposed.tsv`,",
      "`key_promoters_trimmed.fasta` and `key_promoters_promUTR_spliced.fasta`.",
      "Sequences are **computational predictions from an unpublished assembly with no",
      "accession**; nothing here has been tested in cells.",
      "",
      "## What to order",
      "",
      "Two part types per promoter, both anchored on the same estimated TSS:",
      "",
      "- **`promoter`** - trimmed promoter only, MoClo overhangs `GGAG ... TACT`",
      "- **`promoter_5UTR`** - trimmed promoter + spliced native 5'UTR, `GGAG ... AATG`",
      "",
      "Ordering the promoter-only set is %d bp of synthesis across %d fragments;"
      % (int(d[d.part == "promoter"].synthesis_fragment_bp.sum()),
         int((d.part == "promoter").sum())),
      "both sets together are %d bp across %d fragments. The PCR route costs"
      % (int(d.synthesis_fragment_bp.sum()), len(d)),
      "%d oligos instead." % (2 * len(d)),
      "",
      "| gene | product | TPM | part bp | fragment bp | enzyme | notes |",
      "|---|---|---|---|---|---|---|"]
for _, r in d[d.part == "promoter"].iterrows():
    md.append("| `%s` | %s | %d | %d | %d | %s | %s |"
              % (r.gene_id, r.protein if isinstance(r.protein, str) else "*no SwissProt hit*",
                 round(r.mean_TPM), r.part_bp,
                 r.synthesis_fragment_bp, r.enzyme_recommended,
                 "; ".join(x for x in (r.synthesis_risk,
                                       "domesticated" if r.domestication_needed else "")
                           if x) or "-"))
md += ["",
       "## Type IIS enzyme choice",
       "",
       "Counts were recomputed **on the sequences actually being ordered**. The",
       "`type_IIS_sites` column in `cloning_round1_proposed.tsv` was measured on the",
       "earlier length-refined regions and does not apply to these.",
       "",
       *enz_md,
       "",
       "`g5973` is the one case worth explaining: BsaI cuts nowhere in the promoter,",
       "but the part begins `ACC`, and the MoClo `GGAG` overhang in front of it spells",
       "`GGAGACC` - which contains `GAGACC`, a reverse BsaI site. The site exists only",
       "once the overhang is attached, so counting sites in the part alone misses it.",
       "BbsI is used instead. `enzymes_rejected_junction_site` records this.",
       "",
       "## Synthesis risks",
       "",
       "`g10467` carries a **20 bp poly-T run** 298-318 bp upstream of its TSS. Most",
       "vendors will either refuse it or charge a premium, and it is a plausible",
       "polymerase-slippage site in sequencing too. `g11838` and `g7377` (9 bp) and",
       "`g4898` (8 bp) are mild by comparison. GC is 35-51% across the twelve, so GC",
       "is not a problem anywhere.",
       "",
       "Because the promoter is anchored at its **3'** end, truncating below a run",
       "keeps the TSS-proximal side and discards everything upstream. For `g10467`",
       "that leaves 298 bp, not most of the promoter. Both workarounds are built:",
       "see [`RUNFREE_VARIANTS`](RUNFREE_VARIANTS.html).",
       "",
       "## Primers, if amplifying instead of synthesising",
       "",
       "`order_sheet_round1_primers.tsv`. Tails carry the same recognition site,",
       "spacer and overhang as the synthetic fragment, so a PCR product and a",
       "synthesised fragment are the same molecule. Annealing Tm %.1f-%.1f C,"
       % (min(p.fwd_Tm_C.min(), p.rev_Tm_C.min()), max(p.fwd_Tm_C.max(), p.rev_Tm_C.max())),
       "largest within-pair difference %.1f C. Full oligo lengths are %d-%d nt,"
       % (p.dTm_C.max(), min(p.fwd_primer.str.len().min(), p.rev_primer.str.len().min()),
          max(p.fwd_primer.str.len().max(), p.rev_primer.str.len().max())),
       "since the 5' end is pinned to the part boundary and only the length can vary -",
       "an AT-rich boundary therefore needs a long annealing stretch to reach 62 C.",
       "",
       *pcr_dom_md,
       "Two things this does **not** do, both of which matter before you order:",
       "",
       "- **No specificity check.** The primers are not screened against the assembly.",
       "- **Tm is a nearest-neighbour estimate** (SantaLucia unified parameters,",
       "  50 mM monovalent, 250 nM primer), not your supplier's number.",
       "",
       "## Files",
       "",
       "| file | contents |",
       "|---|---|",
       "| `order_sheet_round1.tsv` | one row per part: lengths, GC, per-enzyme site counts, risks |",
       "| `order_sheet_round1_primers.tsv` | forward and reverse primers with Tm and GC |",
       "| `order_sheet_round1_synthesis.fasta` | synthesis-ready fragments, overhangs attached |",
       "| `RUNFREE_VARIANTS.md` | homopolymer workarounds for the four flagged parts |",
       "| `runfree_variants.tsv` | those variants tabulated |",
       "| `runfree_variants_synthesis.fasta` | those variants, overhangs attached |",
       ""]
io.open(W + "ORDER_SHEET_round1.md", "w", encoding="utf-8",
        newline="\n").write("\n".join(md))
print("wrote ORDER_SHEET_round1.md")
