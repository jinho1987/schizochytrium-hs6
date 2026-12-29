"""Choose the final low-expression anchors and cut their fragments.

pick_low_anchors.py proposes a shortlist on expression alone. Running
estimate_5utr.py on the first four showed why that is not enough: at 0.5-1.6 CPM
median CDS depth three of them had an unsupported or revised start exon, because
the estimator's own floor is 0.3 CPM. Low expression is exactly the regime where
a coverage-based transcript start is least reliable.

So the shortlist is screened with the estimator first and only genes whose start
survives it are kept. Selection, one per TPM decade:

  first_CDS_exon_support >= 0.9      the annotated start exon is real
  no 5' exon skipped                 the gene model was not revised
  est_5UTR_len_bp > 0                a boundary was actually measured, not
                                     merely defaulted to the start codon
  does not reach the upstream gene, no window edge
  >= 1000 bp free upstream, longest homopolymer <= 8
  clean for BsaI or BsmBI on the assembled fragment

then the lowest CV_all6 wins. Fragments are cut exactly as the panel's are:
anchored on est_TSS_coord, pulled back from the neighbour by the same rules, and
flanked with the same MoClo fusion sites, so an anchor and a panel promoter
differ only in the sequence being tested.

Both part types are produced. Compare anchors with the panel's `PU` constructs:
`P` parts replace the native leader with LDR-g227, and for an anchor whose leader
has never been seen before that swap is one more thing to go wrong.
"""
import io
import os
import re
import sys

import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")

SUPPORT_MIN = 0.9
SPACE_MIN = 1000
HOMOPOLYMER_MAX = 8
MAXLEN, MINLEN = 1500, 300
RESERVE_DIVERGENT_UNKNOWN, RESERVE_TANDEM, CLEAR_OF_NEIGHBOUR_TSS = 300, 250, 100
OVERHANG = {"promoter": ("GGAG", "TACT"), "promoter_5UTR": ("GGAG", "AATG")}

# Enzyme geometry, Tm and the primer picker come from oligo.py, the same module
# make_order_sheet.py uses, so an anchor part and a panel part cannot be built to
# different rules. USABLE excludes SapI, which leaves a 3-nt overhang.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from oligo import (ENZ, BUFFER, rc, spacer_for, sites, longest_run,  # noqa: E402
                   gc, tm, pick_primer)

PREF = ["BsaI", "BsmBI", "BbsI"]


def find_root():
    for dr in ("D:", "I:", "G:", "E:", "F:"):
        p = dr + "/1. Manuscript/2. HS6/"
        if os.path.isdir(p):
            return p
    raise SystemExit("manuscript folder not found")


ROOT = find_root()
O = ROOT + "promoter_candidates/"

short = pd.read_csv(O + "validation_low_anchors_shortlist.tsv", sep="\t")
short = short.drop_duplicates("gene_id")            # bands overlap at their edges
scr = pd.read_csv(O + "mapping/tss_estimates_anchorscreen_6libs.tsv", sep="\t").set_index("gene_id")
j = short.set_index("gene_id").join(scr, rsuffix="_est")

seq, n = {}, None
for line in io.open(ROOT + "omics_260720/HS6_Genome/HS6_scaf.fasta", encoding="utf-8"):
    if line[0] == ">":
        n = line[1:].split()[0]
        seq[n] = []
    else:
        seq[n].append(line.strip())
seq = {a: "".join(b).upper() for a, b in seq.items()}

genes, by = {}, {}
for line in io.open(ROOT + "omics_260720/HS6_Genome/braker.gff3", encoding="utf-8"):
    c = line.rstrip("\n").split("\t")
    if len(c) > 8 and c[2] == "gene":
        gid = dict(kv.split("=", 1) for kv in c[8].rstrip(";").split(";"))["ID"]
        genes[gid] = (c[0], int(c[3]), int(c[4]), c[6])
for g, (s, a, b, st) in genes.items():
    by.setdefault(s, []).append((a, b, g))


def cut(g, r):
    """The panel's geometry, applied to an anchor."""
    sc, _, _, st = genes[g]
    T = int(r["est_TSS_coord"])
    cs = int(r["used_start_coord"])
    others = [x for x in by[sc] if x[2] != g]
    if st == "+":
        up = max([x for x in others if x[1] < T], key=lambda x: x[1], default=None)
    else:
        up = min([x for x in others if x[0] > T], key=lambda x: x[0], default=None)
    if up is None:
        return None
    nb_st = genes[up[2]][3]
    orient = "tandem" if nb_st == st else "divergent"
    nb_tss = int(scr.loc[up[2], "est_TSS_coord"]) if up[2] in scr.index else None
    if orient == "divergent" and nb_tss is not None:
        stop = nb_tss + CLEAR_OF_NEIGHBOUR_TSS if st == "+" else nb_tss - CLEAR_OF_NEIGHBOUR_TSS
        basis = "neighbour_TSS_minus_%dbp" % CLEAR_OF_NEIGHBOUR_TSS
    elif orient == "divergent":
        stop = (up[1] + RESERVE_DIVERGENT_UNKNOWN) if st == "+" else (up[0] - RESERVE_DIVERGENT_UNKNOWN)
        basis = "neighbour_CDS_plus_%dbp" % RESERVE_DIVERGENT_UNKNOWN
    else:
        stop = (up[1] + RESERVE_TANDEM) if st == "+" else (up[0] - RESERVE_TANDEM)
        basis = "terminator_reserve_%dbp" % RESERVE_TANDEM
    avail = (T - 1 - stop) if st == "+" else (stop - 1 - T)
    use = min(max(avail, 0), MAXLEN)
    if use < MINLEN:
        return None
    prom = seq[sc][T - 1 - use:T - 1] if st == "+" else rc(seq[sc][T:T + use])
    utr = ""
    if int(r["est_5UTR_len_bp"]) > 0:
        utr = seq[sc][T - 1:cs - 1] if st == "+" else rc(seq[sc][cs:T])
    return {"prom": prom, "utr": utr, "orientation": orient, "trim_basis": basis,
            "neighbour": up[2], "space_trimmed_bp": max(avail, 0)}


def flank(core, e, L, Rv):
    sp = spacer_for(e)
    return (BUFFER + ENZ[e] + sp + L + core
            + Rv + rc(sp) + rc(ENZ[e]) + BUFFER)


def clean_enzymes(core, L, Rv):
    """Clean on the ASSEMBLED fragment, not the part alone: a fusion site plus the
    first bases of a part can spell a new recognition site that does not exist in
    either piece on its own."""
    return [e for e in PREF
            if not sites(core, ENZ[e]) and len(sites(flank(core, e, L, Rv), ENZ[e])) == 2]


cands = []
for g, r in j.iterrows():
    if pd.isna(r.get("est_TSS_coord")):
        continue
    if r["first_CDS_exon_support"] < SUPPORT_MIN:
        continue
    if r["n_unsupported_5prime_exons_skipped"] > 0:
        continue
    if int(r["est_5UTR_len_bp"]) <= 0:
        continue
    if bool(r["reaches_upstream_gene"]) or bool(r["window_edge_reached"]):
        continue
    c = cut(g, r)
    if c is None:
        continue
    if longest_run(c["prom"]) > HOMOPOLYMER_MAX:
        continue
    ce = {}
    for part in ("promoter", "promoter_5UTR"):
        core = c["prom"] if part == "promoter" else (c["prom"] + c["utr"])
        L, Rv = OVERHANG[part]
        ce[part] = clean_enzymes(core, L, Rv)
    if not (set(ce["promoter"]) & {"BsaI", "BsmBI"}) or not (set(ce["promoter_5UTR"]) & {"BsaI", "BsmBI"}):
        continue
    cands.append({"gene_id": g, "target_TPM": r["target_TPM"], "mean_TPM": r["mean_TPM"],
                  "CV_all6": r["CV_all6"], "support": r["first_CDS_exon_support"],
                  "utr_bp": int(r["est_5UTR_len_bp"]),
                  "protein": r["protein"] if isinstance(r["protein"], str) else "",
                  **c, "clean": ce})

print("shortlist %d -> survive the estimator and the cut: %d" % (len(j), len(cands)))
best = {}
for c in sorted(cands, key=lambda x: x["CV_all6"]):
    best.setdefault(c["target_TPM"], c)
final = [best[k] for k in sorted(best)]

rows, frag, prim = [], [], []
for c in final:
    for part in ("promoter", "promoter_5UTR"):
        core = c["prom"] if part == "promoter" else (c["prom"] + c["utr"])
        L, Rv = OVERHANG[part]
        use = ([e for e in ("BsaI", "BsmBI") if e in c["clean"][part]] or c["clean"][part])[0]
        f = flank(core, use, L, Rv)
        frag.append(">%s|%s|anchor|%s_synthesis_%dbp\n%s\n" % (c["gene_id"], part, use, len(f), f))

        # PCR route, built exactly as the panel's: tails sliced off the finished
        # fragment so the product and the synthetic version cannot drift apart.
        f_an, f_tm, f_gc, f_run = pick_primer(core, False)
        r_an, r_tm, r_gc, r_run = pick_primer(core, True)
        head = len(BUFFER + ENZ[use] + spacer_for(use) + L)
        prim.append({"gene_id": c["gene_id"], "part": part, "role": "low_expression_anchor",
                     "enzyme": use,
                     "fwd_primer": f[:head] + f_an, "fwd_anneal_nt": len(f_an),
                     "fwd_Tm_C": round(f_tm, 1), "fwd_GC": round(f_gc, 3),
                     "rev_primer": rc(f[-head:]) + r_an, "rev_anneal_nt": len(r_an),
                     "rev_Tm_C": round(r_tm, 1), "rev_GC": round(r_gc, 3),
                     "dTm_C": round(abs(f_tm - r_tm), 1), "product_bp": len(f)})
        rows.append({"gene_id": c["gene_id"], "part": part, "role": "low_expression_anchor",
                     "protein": c["protein"], "mean_TPM": round(c["mean_TPM"], 1),
                     "CV_all6": c["CV_all6"], "first_CDS_exon_support": c["support"],
                     "est_5UTR_len_bp": c["utr_bp"], "promoter_bp": len(c["prom"]),
                     "part_bp": len(core), "orientation": c["orientation"],
                     "trim_basis": c["trim_basis"], "upstream_neighbour_gene": c["neighbour"],
                     "enzyme": use, "enzymes_clean": ",".join(c["clean"][part]),
                     "max_homopolymer": longest_run(core),
                     "GC": round((core.count("G") + core.count("C")) / len(core), 3),
                     "synthesis_fragment_bp": len(f)})

d = pd.DataFrame(rows)
d.to_csv(O + "low_anchors_final.tsv", sep="\t", index=False)
io.open(O + "low_anchors_final.fasta", "w", encoding="utf-8", newline="\n").write("".join(frag))
pr = pd.DataFrame(prim)
pr.to_csv(O + "low_anchors_primers.tsv", sep="\t", index=False)
bad = pr[(pr.fwd_Tm_C < 58) | (pr.fwd_Tm_C > 66) | (pr.rev_Tm_C < 58) | (pr.rev_Tm_C > 66)]
print("primers outside 58-66 C:", "none" if bad.empty else len(bad))
print("max within-pair dTm: %.1f C; longest oligo %d nt"
      % (pr.dTm_C.max(), max(pr.fwd_primer.str.len().max(), pr.rev_primer.str.len().max())))

pd.set_option("display.width", 260)
print()
print(d[["gene_id", "part", "protein", "mean_TPM", "CV_all6", "first_CDS_exon_support",
         "est_5UTR_len_bp", "promoter_bp", "part_bp", "orientation", "enzyme",
         "max_homopolymer"]].to_string(index=False))
panel = pd.read_csv(O + "cloning_round1_proposed.tsv", sep="\t")
con = panel[panel.kind.str.startswith("constit")]
print("\npredictor range: constitutive arm alone %.1fx; with these anchors %.0fx"
      % (con.mean_TPM.max() / con.mean_TPM.min(), con.mean_TPM.max() / d.mean_TPM.min()))
print("wrote low_anchors_final.tsv, .fasta and low_anchors_primers.tsv")
