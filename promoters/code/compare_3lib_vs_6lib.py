"""How much did the three extra libraries move the transcript start estimates?

Compares the 3-library and 6-library runs gene by gene, since the whole point
of remapping was to find out whether the provisional calls held.
"""
import sys

import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")
O = "I:/1. Manuscript/2. HS6/promoter_candidates/"

a = pd.read_csv(O + "key_promoters_final_3libs.tsv", sep="\t").set_index("gene_id")
b = pd.read_csv(O + "key_promoters_final.tsv", sep="\t").set_index("gene_id")

print("genes: 3-lib %d, 6-lib %d, shared %d" % (len(a), len(b), len(a.index.intersection(b.index))))
j = a.join(b, lsuffix="_3", rsuffix="_6", how="inner")

shift = (j.est_TSS_coord_6 - j.est_TSS_coord_3).abs()
print("\n--- |TSS shift| (bp) ---")
print("  identical      : %d / %d" % ((shift == 0).sum(), len(j)))
print("  1-10 bp        : %d" % ((shift.between(1, 10)).sum()))
print("  11-50 bp       : %d" % ((shift.between(11, 50)).sum()))
print("  >50 bp         : %d" % ((shift > 50).sum()))
print("  max            : %d bp" % shift.max())

big = j[shift > 50]
if len(big):
    print("\n  genes shifted >50 bp:")
    for g, r in big.iterrows():
        print("    %-8s %-28s %-7s 3lib UTR %5d -> 6lib %5d  (shift %d)"
              % (g, str(r.protein_3)[:28], r.kind_3.split("_")[0],
                 r.est_5UTR_len_bp_3, r.est_5UTR_len_bp_6,
                 abs(r.est_TSS_coord_6 - r.est_TSS_coord_3)))

print("\n--- reliability ---")
ch = j[j.reliable_3 != j.reliable_6]
print("  genes whose reliable flag changed: %d" % len(ch))
for g, r in ch.iterrows():
    print("    %-8s %s -> %s | 3lib flags: %s | 6lib flags: %s"
          % (g, r.reliable_3, r.reliable_6, r.flags_3, r.flags_6))

fl = j[j.flags_3.fillna("") != j.flags_6.fillna("")]
print("\n  genes whose flags changed at all: %d" % len(fl))
for g, r in fl.iterrows():
    print("    %-8s %r -> %r" % (g, r.flags_3, r.flags_6))

print("\n--- late-inducible, the class the 3-library set constrained worst ---")
ind = j[j.kind_6 == "late_inducible_both_strains"]
for g, r in ind.iterrows():
    print("    %-8s %-42s UTR %5d -> %5d  shift %4d bp  reliable %s -> %s"
          % (g, str(r.protein_6)[:42], r.est_5UTR_len_bp_3, r.est_5UTR_len_bp_6,
             abs(r.est_TSS_coord_6 - r.est_TSS_coord_3), r.reliable_3, r.reliable_6))

print("\n--- recommended promoter length ---")
dl = (j.recommended_promoter_bp_6 - j.recommended_promoter_bp_3)
print("  unchanged: %d | changed: %d | max change %d bp"
      % ((dl == 0).sum(), (dl != 0).sum(), dl.abs().max()))

print("\n--- ranking ---")
ra = a.sort_values("perf_score", ascending=False).index.tolist()
rb = b.sort_values("perf_score", ascending=False).index.tolist()
print("  order identical: %s" % (ra == rb))
top = 12
print("  same genes in top %d: %d / %d" % (top, len(set(ra[:top]) & set(rb[:top])), top))
