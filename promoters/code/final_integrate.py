"""Combine expression-based key promoters with the RNA-seq-based transcript start estimates (run after the six-library estimate).
Output: key_promoters_final.tsv, key_promoters_TSS_anchored_{500,1000,1500}bp.fasta, key_promoters_5UTR.fasta."""
import glob, re, numpy as np, pandas as pd
import os


def _find_root():
    """The manuscript share is not always on the same drive letter."""
    env = os.environ.get("HS6_ROOT")
    if env and os.path.isdir(env):
        return env.rstrip("/" + chr(92)) + "/"
    for dr in ("D:", "I:", "G:", "E:", "F:"):
        p = dr + "/1. Manuscript/2. HS6/"
        if os.path.isdir(p):
            return p
    raise SystemExit("manuscript folder not found; set HS6_ROOT")


ROOT = _find_root(); O = ROOT + "promoter_candidates/"
f = os.environ.get("TSS")
if not f:
    cand = {}
    for p in glob.glob(O + "mapping/tss_estimates_*libs.tsv"):
        m = re.search(r"tss_estimates_(.*?)(\d+)libs\.tsv$", os.path.basename(p))
        if m and not m.group(1):          # a plain run, not the trimmed-read comparison
            cand[int(m.group(2))] = p
    if not cand:
        raise SystemExit("no tss_estimates_*libs.tsv in " + O + "mapping/")
    NLIB = max(cand); f = cand[NLIB]
else:
    m = re.search(r"(\d+)libs", os.path.basename(f)); NLIB = int(m.group(1)) if m else 0
SUF = "" if NLIB >= 6 else "_%dlibs" % NLIB   # provisional runs are labelled
print("using", f, "(%d libraries)" % NLIB)
t = pd.read_csv(f, sep="\t").set_index("gene_id")
if "est_TSS_coord" not in t.columns:
    # written before est_TSS_coord was reported; invert the estimator's definition
    fwd = t.used_start_coord - t.est_5UTR_len_bp
    rev = t.used_start_coord + t.est_5UTR_len_bp
    t["est_TSS_coord"] = fwd.where(t.strand == "+", rev)
    print("est_TSS_coord derived from used_start_coord and est_5UTR_len_bp")
k = pd.read_csv(O + "key_promoters_both_strains.tsv", sep="\t", index_col=0).join(t, how="left")
seq = {}; n = None
for l in open(ROOT + "omics_260720/HS6_Genome/HS6_scaf.fasta"):
    if l[0] == ">": n = l[1:].split()[0]; seq[n] = []
    else: seq[n].append(l.strip())
seq = {a: "".join(b).upper() for a, b in seq.items()}
comp = str.maketrans("ACGTN", "TGCAN"); rc = lambda s: s.translate(comp)[::-1]
genes = {}
for l in open(ROOT + "omics_260720/HS6_Genome/braker.gff3"):
    c = l.rstrip("\n").split("\t")
    if len(c) > 8 and c[2] == "gene": genes[dict(kv.split("=", 1) for kv in c[8].rstrip(";").split(";"))["ID"]] = (c[0], int(c[3]), int(c[4]), c[6])
by = {}
for g, (s, a, b, st) in genes.items(): by.setdefault(s, []).append((a, b, g))
res, out = [], {500: [], 1000: [], 1500: []}; utr = []
for g, r in k.iterrows():
    if pd.isna(r.get("est_TSS_coord")): continue
    s, a, e, st = genes[g]; tss = int(r["est_TSS_coord"]); cs = int(r["used_start_coord"])
    others = [x for x in by[s] if x[2] != g]
    if st == "+":
        pe = max((x[1] for x in others if x[1] < tss), default=0); avail = tss - 1 - pe
        reg = lambda n: seq[s][max(pe, tss - 1 - n):tss - 1]
        u = seq[s][tss - 1:cs - 1]
    else:
        ns = min((x[0] for x in others if x[0] > tss), default=len(seq[s]) + 1); avail = ns - 1 - tss
        reg = lambda n: rc(seq[s][tss:min(ns - 1, tss + n)])
        u = rc(seq[s][cs:tss])
    flags = []
    if r["first_CDS_exon_support"] < 0.2 and r["n_unsupported_5prime_exons_skipped"] == 0: flags.append("annotated_start_unsupported_no_alternative")
    if r["n_unsupported_5prime_exons_skipped"] > 0: flags.append("start_revised_to_first_supported_exon")
    if r["reaches_upstream_gene"]: flags.append("transcript_signal_reaches_upstream_gene")
    if r["window_edge_reached"]: flags.append("window_edge_reached")
    if r["n_5UTR_introns_bridged"] > 0: flags.append("5UTR_intron_bridged")
    if avail < 500: flags.append("tss_space_<500bp")
    rec = min(avail, 1500)  # performance first: allow up to 1.5 kb of native sequence; shorter versions are tested as a truncation series, not assumed
    res.append({"gene_id": g, "kind": r["kind"], "protein": r["swissprot_hit"], "mean_TPM": r["mean_TPM"], "CV_all6": r["CV_all6"], "max_abs_log2_strain_diff": r["max_abs_log2_strain_diff"],
                "strand": st, "est_TSS_coord": tss, "est_5UTR_len_bp": r["est_5UTR_len_bp"], "5UTR_introns": r["n_5UTR_introns_bridged"], "space_upstream_of_TSS_bp": avail,
                "recommended_promoter_bp": rec, "upstream_neighbour": r.get("upstream_neighbour"),
                # divergent = upstream neighbour is head-to-head, so the region carries that gene's
                # promoter too and may act bidirectionally; tandem = the region is this gene's alone.
                # Deliberately NOT part of perf_score, which ranks expression only.
                "unidirectional": r.get("upstream_neighbour") == "tandem",
                "flags": ";".join(flags), "reliable": len(flags) == 0 or flags == ["5UTR_intron_bridged"]})
    for n_ in out:
        p = reg(n_)
        if len(p) >= min(n_, 300): out[n_].append(f">{g}|{r['swissprot_hit']}|{len(p)}bp_upstream_of_est_TSS({s}:{tss}{st})\n{p}\n")
    if u: utr.append(f">{g}|est_5UTR_{len(u)}bp(incl. introns)\n{u}\n")
d = pd.DataFrame(res)
# performance rank (within kind): strength first, then stability across the 6 libraries and strains; promoter length is NOT used
d["perf_score"] = d.groupby("kind").mean_TPM.rank(pct=True) * 0.6 + (1 - d.groupby("kind").CV_all6.rank(pct=True)) * 0.25 + (1 - d.groupby("kind").max_abs_log2_strain_diff.rank(pct=True)) * 0.15
d = d.sort_values(["reliable", "kind", "perf_score"], ascending=[False, True, False])
d.to_csv(O + f"key_promoters_final{SUF}.tsv", sep="\t", index=False)
for n_, v in out.items(): open(O + f"key_promoters_TSS_anchored_{n_}bp{SUF}.fasta", "w").write("".join(v))
open(O + f"key_promoters_5UTR{SUF}.fasta", "w").write("".join(utr))
print("wrote", O + f"key_promoters_final{SUF}.tsv")
pd.set_option("display.width", 250); print(d.reliable.value_counts()); print(d[d.reliable][["gene_id", "kind", "protein", "mean_TPM", "est_5UTR_len_bp", "5UTR_introns", "space_upstream_of_TSS_bp", "recommended_promoter_bp"]].to_string())
