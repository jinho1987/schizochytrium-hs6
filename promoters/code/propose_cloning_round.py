"""Propose a first cloning round from key_promoters_final_3libs.tsv.

Rule, applied in this order and recorded in the output so it can be argued with:
  - reliable only (no unsupported start, no run into the upstream gene, no
    window edge; a bridged 5'UTR intron is tolerated, as the pipeline does)
  - at least 1000 bp of free upstream space, so the 1.5 kb construct is real
    sequence and a truncation series has room
  - every reliable late-inducible promoter is kept (only a handful exist)
  - constitutive: ranked by perf_score, but at most two per protein family,
    so the round is not eight ribosomal-protein promoters
Carries type_IIS_sites across from the expression table, which matters for
Golden Gate assembly.
"""
import io
import re
import sys

import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
O = "I:/1. Manuscript/2. HS6/promoter_candidates/"

SUF = sys.argv[1] if len(sys.argv) > 1 else ""
d = pd.read_csv(O + "key_promoters_final%s.tsv" % SUF, sep="\t")
k = pd.read_csv(O + "key_promoters_both_strains.tsv", sep="\t")
d = d.merge(k[["gene_id", "type_IIS_sites", "min_TPM_all6", "log2_68h_vs_20h"]],
            on="gene_id", how="left")


def family(p):
    """Coarse functional family, so one class cannot dominate the round."""
    if not isinstance(p, str):
        return "unannotated"
    s = p.lower()
    for pat, fam in (("ribosomal", "ribosome"), ("elongation factor", "translation_factor"),
                     ("cytochrome c oxidase", "respiration"), ("atp synthase", "respiration"),
                     ("nadh dehydrogenase", "respiration"), ("histone", "chromatin"),
                     ("ubiquitin", "protein_turnover"), ("autophagy", "protein_turnover"),
                     ("legumain", "protein_turnover")):
        if pat in s:
            return fam
    return re.split(r"[ ,]", s)[0]


d["family"] = d["protein"].map(family)
rel = d[d["reliable"] & (d["space_upstream_of_TSS_bp"] >= 1000)].copy()

ind = rel[rel["kind"] == "late_inducible_both_strains"].sort_values("perf_score", ascending=False)
con = rel[rel["kind"] == "constitutive_both_strains"].sort_values("perf_score", ascending=False)

picked, seen = [], {}
for _, r in con.iterrows():
    if seen.get(r["family"], 0) >= 2:
        continue
    seen[r["family"]] = seen.get(r["family"], 0) + 1
    picked.append(r)
    if len(picked) >= 7:
        break

sel = pd.DataFrame(picked + [r for _, r in ind.iterrows()])
cols = ["gene_id", "kind", "protein", "family", "mean_TPM", "min_TPM_all6", "CV_all6",
        "max_abs_log2_strain_diff", "log2_68h_vs_20h", "strand", "est_TSS_coord",
        "est_5UTR_len_bp", "5UTR_introns", "space_upstream_of_TSS_bp",
        "recommended_promoter_bp", "upstream_neighbour", "unidirectional",
        "type_IIS_sites", "perf_score", "flags"]
sel = sel[cols]
sel.to_csv(O + "cloning_round1_proposed%s.tsv" % SUF, sep="\t", index=False)

pd.set_option("display.width", 260)
print("reliable with >=1000 bp space: %d constitutive, %d late-inducible"
      % (len(con), len(ind)))
print("proposed round: %d promoters\n" % len(sel))
print(sel[["gene_id", "kind", "protein", "mean_TPM", "min_TPM_all6", "CV_all6",
           "max_abs_log2_strain_diff", "recommended_promoter_bp", "upstream_neighbour",
           "type_IIS_sites"]].to_string(index=False))
nt = (sel.upstream_neighbour == "tandem").sum()
print("\nunidirectional (tandem upstream neighbour): %d of %d; the other %d are divergent,"
      % (nt, len(sel), len(sel) - nt))
print("so their upstream region carries the neighbour's promoter as well and may act both ways.")
print("\nwrote " + O + "cloning_round1_proposed%s.tsv" % SUF)
