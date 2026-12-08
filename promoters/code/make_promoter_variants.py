"""Neighbour-aware trimmed promoters, and promoter + 5'UTR fusions.

Two problems with the plain TSS-anchored FASTAs, both raised when choosing what
to order:

1. They run all the way to the neighbouring gene's CDS edge. For a DIVERGENT
   neighbour that region holds the neighbour's own promoter and 5'UTR, so the
   fragment can transcribe backwards as well as forwards. For a TANDEM
   neighbour it eats into that gene's terminator.
2. They stop at the estimated TSS, excluding the native 5'UTR -- but the 5'UTR
   affects translation and is usually wanted in an expression construct.

So this writes:
  key_promoters_trimmed.fasta            promoter only, neighbour-aware boundary
  key_promoters_promUTR_genomic.fasta    trimmed promoter + genomic 5'UTR (introns kept)
  key_promoters_promUTR_spliced.fasta    same, with the 5'UTR intron removed, where resolvable
  promoter_variants_summary.tsv          what was reserved for whom, and why

Trim rules, applied upstream of the gene's own estimated TSS:
  divergent, neighbour TSS estimated  -> stop 100 bp short of the neighbour's TSS
  divergent, neighbour TSS unknown    -> reserve 300 bp from the neighbour's CDS edge
  tandem                              -> reserve 250 bp for the neighbour's terminator
The 300 and 250 bp figures are conventions, not measurements; 100 bp from a
measured neighbour TSS is the only rule here resting on data. Everything is
capped at 1500 bp and skipped below 300 bp.

Intron removal uses the single intron the estimator recorded as bridged, so it
is only attempted where exactly one was bridged. Genes with more are written to
the genomic file only and flagged.
"""
import csv
import os
import re
import sys

import pandas as pd

sys.stdout.reconfigure(encoding="utf-8")

RESERVE_DIVERGENT_UNKNOWN = 300
RESERVE_TANDEM = 250
CLEAR_OF_NEIGHBOUR_TSS = 100
MAXLEN, MINLEN = 1500, 300


def find_root():
    for dr in ("D:", "I:", "G:", "E:", "F:"):
        p = dr + "/1. Manuscript/2. HS6/"
        if os.path.isdir(p):
            return p
    raise SystemExit("manuscript folder not found")


ROOT = find_root()
O = ROOT + "promoter_candidates/"

# ---------------------------------------------------------------- inputs --
seq, n = {}, None
for line in open(ROOT + "omics_260720/HS6_Genome/HS6_scaf.fasta"):
    if line[0] == ">":
        n = line[1:].split()[0]
        seq[n] = []
    else:
        seq[n].append(line.strip())
seq = {a: "".join(b).upper() for a, b in seq.items()}
COMP = str.maketrans("ACGTN", "TGCAN")
rc = lambda s: s.translate(COMP)[::-1]

genes = {}
for line in open(ROOT + "omics_260720/HS6_Genome/braker.gff3"):
    c = line.rstrip("\n").split("\t")
    if len(c) > 8 and c[2] == "gene":
        gid = dict(kv.split("=", 1) for kv in c[8].rstrip(";").split(";"))["ID"]
        genes[gid] = (c[0], int(c[3]), int(c[4]), c[6])
by_sc = {}
for g, (s, a, b, st) in genes.items():
    by_sc.setdefault(s, []).append((a, b, g))

key = pd.read_csv(O + "key_promoters_final.tsv", sep="\t").set_index("gene_id")
tss = pd.read_csv(O + "mapping/tss_estimates_6libs.tsv", sep="\t").set_index("gene_id")

# ------------------------------------------------------------- variants --
rows, f_trim, f_gen, f_spl = [], [], [], []
agree = disagree = 0

for g, r in key.iterrows():
    if pd.isna(r.get("est_TSS_coord")):
        continue
    sc, ga, gb, st = genes[g]
    T = int(r["est_TSS_coord"])
    cs = int(tss.loc[g, "used_start_coord"])
    others = [x for x in by_sc[sc] if x[2] != g]

    # the neighbour upstream in transcription terms, and which way it points
    if st == "+":
        up = max([x for x in others if x[1] < T], key=lambda x: x[1], default=None)
    else:
        up = min([x for x in others if x[0] > T], key=lambda x: x[0], default=None)
    if up is None:
        continue
    nb = up[2]
    nb_st = genes[nb][3]
    orient = "tandem" if nb_st == st else "divergent"
    if orient == r.get("upstream_neighbour"):
        agree += 1
    else:
        disagree += 1

    # where we must stop
    nb_tss = int(tss.loc[nb, "est_TSS_coord"]) if nb in tss.index else None
    if orient == "divergent" and nb_tss is not None:
        basis = "neighbour_TSS_minus_%dbp" % CLEAR_OF_NEIGHBOUR_TSS
        stop = nb_tss + CLEAR_OF_NEIGHBOUR_TSS if st == "+" else nb_tss - CLEAR_OF_NEIGHBOUR_TSS
    elif orient == "divergent":
        basis = "neighbour_CDS_plus_%dbp" % RESERVE_DIVERGENT_UNKNOWN
        stop = (up[1] + RESERVE_DIVERGENT_UNKNOWN) if st == "+" else (up[0] - RESERVE_DIVERGENT_UNKNOWN)
    else:
        basis = "terminator_reserve_%dbp" % RESERVE_TANDEM
        stop = (up[1] + RESERVE_TANDEM) if st == "+" else (up[0] - RESERVE_TANDEM)

    avail_full = (T - 1 - up[1]) if st == "+" else (up[0] - 1 - T)
    avail_trim = (T - 1 - stop) if st == "+" else (stop - 1 - T)
    use = min(max(avail_trim, 0), MAXLEN)

    prot = r["protein"]
    utr_len = int(r["est_5UTR_len_bp"])
    n_intr = int(r["5UTR_introns"])

    prom = ""
    if use >= MINLEN:
        if st == "+":
            prom = seq[sc][T - 1 - use:T - 1]
        else:
            prom = rc(seq[sc][T:T + use])
        f_trim.append(">%s|%s|%dbp_trimmed_%s(%s:%d%s)\n%s\n"
                      % (g, prot, len(prom), orient, sc, T, st, prom))

    # 5'UTR, genomic (introns retained)
    utr = ""
    if utr_len > 0:
        utr = seq[sc][T - 1:cs - 1] if st == "+" else rc(seq[sc][cs:T])

    fused = spliced = ""
    if prom and utr:
        fused = prom + utr
        f_gen.append(">%s|%s|prom%dbp+5UTR%dbp_genomic(%d_introns)\n%s\n"
                     % (g, prot, len(prom), len(utr), n_intr, fused))
        if n_intr == 0:
            spliced = fused            # nothing to remove
        elif n_intr == 1:
            m = re.match(r"(\d+)-(\d+):", str(tss.loc[g, "top_upstream_intron_start-end:reads"]))
            if m:
                i0, i1 = int(m.group(1)), int(m.group(2))
                if st == "+":
                    lo, hi = T - 1, cs - 1          # UTR span, 0-based half-open
                    if lo <= i0 - 1 and i1 <= hi:
                        u2 = seq[sc][lo:i0 - 1] + seq[sc][i1:hi]
                        spliced = prom + u2
                else:
                    lo, hi = cs, T
                    if lo <= i0 - 1 and i1 <= hi:
                        u2 = rc(seq[sc][lo:i0 - 1] + seq[sc][i1:hi])
                        spliced = prom + u2
        if spliced:
            f_spl.append(">%s|%s|prom%dbp+5UTR%dbp_spliced\n%s\n"
                         % (g, prot, len(prom), len(spliced) - len(prom), spliced))

    rows.append({"gene_id": g, "kind": r["kind"], "protein": prot,
                 "upstream_neighbour_gene": nb, "orientation": orient,
                 "neighbour_TSS_known": nb_tss is not None,
                 "space_full_bp": avail_full, "space_trimmed_bp": max(avail_trim, 0),
                 "trim_basis": basis, "promoter_bp_written": len(prom),
                 "utr_bp": len(utr), "utr_introns": n_intr,
                 "promUTR_genomic_bp": len(fused),
                 "promUTR_spliced_bp": len(spliced),
                 "spliced_resolved": bool(spliced) and n_intr > 0,
                 "reliable": r["reliable"]})

for name, recs in (("key_promoters_trimmed.fasta", f_trim),
                   ("key_promoters_promUTR_genomic.fasta", f_gen),
                   ("key_promoters_promUTR_spliced.fasta", f_spl)):
    open(O + name, "w").write("".join(recs))
    print("%-38s %3d records" % (name, len(recs)))

d = pd.DataFrame(rows)
d.to_csv(O + "promoter_variants_summary.tsv", sep="\t", index=False)
print("\norientation call vs the recorded column: %d agree, %d disagree" % (agree, disagree))
print("\nmedian bp given up to the neighbour, by orientation:")
print((d.space_full_bp - d.space_trimmed_bp).groupby(d.orientation).median().to_string())
print("\ngenes where trimming drops the promoter below %d bp: %s"
      % (MINLEN, ", ".join(d[d.promoter_bp_written == 0].gene_id) or "none"))
print("\nunresolved 5'UTR introns (genomic file only): %s"
      % (", ".join(d[(d.utr_introns > 0) & (~d.spliced_resolved)].gene_id) or "none"))
print("\nwrote " + O + "promoter_variants_summary.tsv")
