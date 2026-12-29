"""Low-expression anchor promoters, to make the rank comparison answerable.

The round-1 panel cannot test the hypothesis it was built on. The protocol's
primary comparison is the rank correlation between ln(TPM) and measured
activity, but the predictor has almost no range:

    round-1 panel, all 12          102 - 2759 TPM   27x
    round-1 panel, constitutive   1055 - 2759 TPM  2.6x
    all 219 candidates, 10-90pct   586 - 1093 TPM  1.9x

The candidate set was filtered on expression, so it is range-restricted by
construction. A 2.6-fold spread in the predictor against an assay that resolves
about 2-fold (8 clones at s = 0.3) means the constitutive arm sits inside its own
noise floor, and the 27-fold total range is confounded with class: it comes from
the inducible set being weak at 20 h, not from a strength gradient. Spearman's
rho is attenuated by both range restriction and measurement error, so a null
result would say nothing about whether TPM predicts promoter activity.

The fix is to extend the predictor downwards with genes that were never
candidates, chosen by the same stability criteria so that only strength differs.
This picks anchors near target decades, preferring genes that are flat over time,
similar between strains, and have room upstream.

These are anchors for the regression, not toolkit candidates: a promoter at 5 TPM
is not something to build with. Their job is to span the axis.

NOTE: no transcript start is estimated for any gene outside the 219 candidates,
so the upstream space here is measured from the annotated start codon and the
window therefore still contains the 5'UTR. Run estimate_5utr.py on the chosen
anchors before cutting fragments:

    CANDS=<file whose first column lists the anchors> TAG=anchors_ \
        python3 estimate_5utr.py
"""
import io
import os
import re
import sys

import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")

TARGETS = [3, 10, 30, 100]      # TPM decades to anchor at
N_PER_BIN = int(os.environ.get("N_PER_BIN", "1"))   # raise it to build a shortlist to screen
CV_MAX = 0.45                   # stable across the six libraries
STRAIN_MAX = 0.5                # similar in both strains, log2
FLAT_MAX = 0.6                  # not inducible: we want strength, not timing
MIN_TPM_FLOOR = 1.0             # detectable in every library
SPACE_MIN = 1000
WINDOW = 1500
ENZ = {"BsaI": "GGTCTC", "BsmBI": "CGTCTC", "BbsI": "GAAGAC", "SapI": "GCTCTTC"}
COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def sites(s, rec):
    return (len(re.findall("(?=%s)" % rec, s))
            + len(re.findall("(?=%s)" % rc(rec), s)))


def find_root():
    for dr in ("D:", "I:", "G:", "E:", "F:"):
        p = dr + "/1. Manuscript/2. HS6/"
        if os.path.isdir(p):
            return p
    raise SystemExit("manuscript folder not found")


ROOT = find_root()
O = ROOT + "promoter_candidates/"

d = pd.read_csv(O + "gene_expression_summary_all.tsv", sep="\t")
cand = set(pd.read_csv(O + "key_promoters_both_strains.tsv", sep="\t").gene_id)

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

elig = d[(d.min_TPM >= MIN_TPM_FLOOR)
         & (d.CV_all6 <= CV_MAX)
         & (d.log2_HS6_vs_WT_meanTPM.abs() <= STRAIN_MAX)
         & (d.log2_68h_vs_20h.abs() <= FLAT_MAX)
         & (~d.gene_id.isin(cand))
         & (d.gene_id.isin(genes))].copy()
print("genes meeting the stability criteria and outside the candidate set: %d" % len(elig))


def upstream(g):
    """Free space to the neighbour, and the window, measured from the start codon."""
    sc, a, b, st = genes[g]
    cs = a if st == "+" else b
    others = [x for x in by[sc] if x[2] != g]
    if st == "+":
        pe = max((x[1] for x in others if x[1] < cs), default=0)
        avail = cs - 1 - pe
        w = seq[sc][max(pe, cs - 1 - WINDOW):cs - 1]
        nb = max([x for x in others if x[1] < cs], key=lambda x: x[1], default=None)
    else:
        ns = min((x[0] for x in others if x[0] > cs), default=len(seq[sc]) + 1)
        avail = ns - 1 - cs
        w = rc(seq[sc][cs:min(ns - 1, cs + WINDOW)])
        nb = min([x for x in others if x[0] > cs], key=lambda x: x[0], default=None)
    orient = "none"
    if nb is not None:
        orient = "tandem" if genes[nb[2]][3] == st else "divergent"
    return avail, w, orient


rows = []
for t in TARGETS:
    lo, hi = t / 1.8, t * 1.8
    band = elig[(elig.mean_TPM >= lo) & (elig.mean_TPM <= hi)].copy()
    if band.empty:
        print("  no eligible gene near %g TPM" % t)
        continue
    recs = []
    for _, r in band.sort_values("CV_all6").iterrows():
        avail, w, orient = upstream(r.gene_id)
        if avail < SPACE_MIN or len(w) < SPACE_MIN:
            continue
        cnt = {e: sites(w, ENZ[e]) for e in ENZ}
        clean = [e for e in ENZ if cnt[e] == 0]
        if not clean:
            continue
        recs.append({"target_TPM": t, "gene_id": r.gene_id,
                     "mean_TPM": round(r.mean_TPM, 1), "min_TPM": round(r.min_TPM, 1),
                     "CV_all6": r.CV_all6,
                     "log2_strain": r.log2_HS6_vs_WT_meanTPM,
                     "log2_68h_vs_20h": r.log2_68h_vs_20h,
                     "protein": r.swissprot_hit if isinstance(r.swissprot_hit, str) else "",
                     "space_upstream_of_CDS_bp": avail, "window_bp": len(w),
                     "upstream_neighbour": orient,
                     "enzymes_clean": ",".join(clean),
                     "GC": round((w.count("G") + w.count("C")) / len(w), 3),
                     "max_homopolymer": max((len(m.group(0))
                                             for m in re.finditer(r"(.)\1*", w)), default=0),
                     "seq": w})
        if len(recs) >= N_PER_BIN:
            break
    rows += recs

a = pd.DataFrame(rows)
if a.empty:
    raise SystemExit("no anchors met the criteria; relax CV_MAX or SPACE_MIN")
SUF = os.environ.get("SUF", "")
a.drop(columns=["seq"]).to_csv(O + "validation_low_anchors%s.tsv" % SUF, sep="\t", index=False)
io.open(O + "anchors_gene_list%s.tsv" % SUF, "w", encoding="utf-8", newline="\n").write(
    "gene_id\n" + "".join(g + "\n" for g in a.gene_id))
io.open(O + "validation_low_anchors%s.fasta" % SUF, "w", encoding="utf-8", newline="\n").write(
    "".join(">%s|%s|%dbp_upstream_of_CDS_start(TSS NOT estimated)\n%s\n"
            % (r.gene_id, r.protein or "no SwissProt hit", len(r.seq), r.seq)
            for _, r in a.iterrows()))

pd.set_option("display.width", 250)
print()
print(a.drop(columns=["seq"]).to_string(index=False))
panel = pd.read_csv(O + "cloning_round1_proposed.tsv", sep="\t")
lo = a.mean_TPM.min()
hi = panel.mean_TPM.max()
con = panel[panel.kind.str.startswith("constit")]
print("\npredictor range, constitutive arm only: %.0fx -> %.0fx with these anchors"
      % (con.mean_TPM.max() / con.mean_TPM.min(), hi / lo))
print("wrote validation_low_anchors.tsv and .fasta")
