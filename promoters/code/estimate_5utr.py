"""Estimate the transcript 5' boundary upstream of each annotated start codon from stranded RNA-seq coverage.
Run inside WSL: micromamba run -n map python estimate_5utr.py   (needs pysam, numpy; BAMs in ~/hs6_map/bam)
Method: strand-specific depth (library: read1 = sense) summed over libraries and scaled to CPM; walk upstream from the start
codon until depth stays below max(20% of first-exon depth, 0.3 CPM) for 60 bp; if a supported intron (>= MINJ reads) ends at that
boundary, jump to its donor side and continue (up to 3 introns). Output: mapping/tss_estimates_<n>libs.tsv on D:."""
import os, csv, numpy as np, pysam
HOME = os.path.expanduser("~/hs6_map/")


def _find_share():
    """The manuscript share is not always on the same drive letter."""
    env = os.environ.get("HS6_ROOT")
    if env and os.path.isdir(env):
        return env.rstrip("/") + "/"
    for mnt in ("/mnt/d/", "/mnt/i/", "/mnt/g/", "/mnt/e/", "/mnt/f/"):
        p = mnt + "1. Manuscript/2. HS6/"
        if os.path.isdir(p):
            return p
    raise SystemExit("manuscript share not found; set HS6_ROOT")


D = _find_share()
print("share:", D)
UP, DOWN, MINJ, K, GAP, FLOOR = 2000, 400, 20, 25, 60, 0.3
# CANDS lets the same estimator run on a different gene list (the low-expression
# anchors, for instance) without touching the default run. First column = gene id,
# one header line skipped.
CANDS = os.environ.get("CANDS") or (D + "promoter_candidates/promoter_candidates_with_regions.tsv")
cands = [l.split("\t")[0].strip() for l in open(CANDS)][1:]
print("gene list:", CANDS, "(%d genes)" % len(cands))
genes, cds, tx2g = {}, {}, {}
for l in open(D + "omics_260720/HS6_Genome/braker.gff3"):
    f = l.rstrip("\n").split("\t")
    if len(f) < 9: continue
    a = dict(kv.split("=", 1) for kv in f[8].rstrip(";").split(";"))
    if f[2] == "gene": genes[a["ID"]] = (f[0], int(f[3]), int(f[4]), f[6])
    elif f[2] == "mRNA": tx2g[a["ID"]] = a["Parent"]
    elif f[2] == "CDS": cds.setdefault(a["Parent"], []).append((int(f[3]), int(f[4])))
sc = {}
for l in open(HOME + "genome.fa"):
    if l[0] == ">": n = l[1:].split()[0]; sc[n] = 0
    else: sc[n] += len(l.strip())
by_sc = {}
for g, (s, a, b, st) in genes.items(): by_sc.setdefault(s, []).append((a, b, g))
libs = [l for l in os.environ.get("LIBS", "WT_20 WT_44 WT_68 MT_20 MT_44 MT_68").split() if os.path.exists(HOME + f"bam/{l}.bam.bai")]  # LIBS/TAG env vars allow the trimmed-read comparison
print("libraries used:", libs)
bams = {l: pysam.AlignmentFile(HOME + f"bam/{l}.bam") for l in libs}
tot = {l: sum(int(x.split("\t")[2]) for x in pysam.idxstats(HOME + f"bam/{l}.bam").splitlines() if x) for l in libs}

def coverage(sc_, lo, hi, strand):
    """Depth per base (CPM) of sense-strand fragments (introns not counted) and a dict of junction read counts."""
    cov = np.zeros(hi - lo + 1); jc = {}
    for l, bam in bams.items():
        w = 1e6 / tot[l]
        for r in bam.fetch(sc_, max(lo - 1, 0), hi):
            if r.is_secondary or r.is_unmapped: continue
            ts = ("-" if r.is_reverse else "+") if r.is_read1 else ("+" if r.is_reverse else "-")
            if ts != strand: continue
            pos = r.reference_start
            for op, ln in r.cigartuples:
                if op in (0, 7, 8):
                    a_, b_ = max(pos + 1, lo), min(pos + ln, hi)
                    if b_ >= a_: cov[a_ - lo:b_ - lo + 1] += w
                    pos += ln
                elif op == 2: pos += ln
                elif op == 3:
                    if ln <= 10000: jc[(pos + 1, pos + ln)] = jc.get((pos + 1, pos + ln), 0) + 1
                    pos += ln
    return cov, jc

def walk(sm, lo, start, step, thr):
    """From `start` (first base to test) move in direction step (-1 upstream for +, +1 for -); return last covered position."""
    p = start; last = None; low = 0; hi = lo + len(sm) - 1
    while lo <= p <= hi:
        if sm[p - lo] >= thr: last = p; low = 0
        else:
            low += 1
            if low >= GAP: break
        p += step
    return last

rows = []
for g in cands:
    s, a, e, st = genes[g]
    tx = [t for t, gg in tx2g.items() if gg == g and t in cds]
    if not tx: continue
    cl = sorted(cds[tx[0]]); cs = cl[0][0] if st == "+" else cl[-1][1]
    ex = cl[0] if st == "+" else cl[-1]
    others = [x for x in by_sc[s] if x[2] != g]
    pe = max((x[1] for x in others if x[1] < a), default=0)
    ns = min((x[0] for x in others if x[0] > e), default=sc[s] + 1)
    gcov, _ = coverage(s, a, e, st)                      # depth over the whole gene
    mask = np.zeros(e - a + 1, bool)
    for c0, c1 in cl: mask[c0 - a:c1 - a + 1] = True
    ref = float(np.median(gcov[mask]))                   # reference depth = median over all CDS bases
    thr = max(0.2 * ref, FLOOR)
    def sup(x): return float(gcov[x[0] - a:x[1] - a + 1].mean() / ref) if ref > 0 else 0.0
    first_exon_support = sup(ex)                         # < 0.2: annotated start exon is hardly expressed (doubtful start codon)
    order = cl if st == "+" else cl[::-1]
    skipped = 0; ex_used = ex
    for x in order:
        if sup(x) >= 0.2: ex_used = x; break
        skipped += 1
    else:
        skipped = 0; ex_used = ex
    cs_ann = cs
    if skipped: cs = ex_used[0] if st == "+" else ex_used[1]   # transcript start constrained by the first supported exon
    if st == "+": lo, hi = max(1, cs - UP), min(sc[s], cs + DOWN)
    else: lo, hi = max(1, cs - DOWN), min(sc[s], cs + UP)
    cov, jc = coverage(s, lo, hi, st)
    up_j = {k: v for k, v in jc.items() if ((st == "+" and k[1] < cs) or (st == "-" and k[0] > cs))}
    span = sum(v for k, v in jc.items() if k[0] <= cs <= k[1])
    top = max(up_j.items(), key=lambda kv: kv[1]) if up_j else None
    cur = cs - 1 if st == "+" else cs + 1; bridged = 0; boundary = cs
    sm = np.convolve(cov, np.ones(K) / K, mode="same")
    for _ in range(4):
        last = walk(sm, lo, cur, -1 if st == "+" else 1, thr)
        if last is None: break
        boundary = last
        cand = [(v, k) for k, v in up_j.items() if v >= MINJ and (abs(k[1] + 1 - last) <= 15 if st == "+" else abs(k[0] - 1 - last) <= 15)]
        if not cand or bridged >= 3: break
        v, k = max(cand); bridged += 1
        cur = k[0] - 1 if st == "+" else k[1] + 1
        boundary = cur
    est = (cs - boundary) if st == "+" else (boundary - cs)
    capped = (boundary <= lo + 25) if st == "+" else (boundary >= hi - 25)
    reach = (boundary <= pe) if st == "+" else (boundary >= ns)
    rows.append([g, st, round(ref, 2), round(first_exon_support, 2), skipped, cs_ann, cs, boundary, est, bridged, bool(capped), bool(reach), sum(up_j.values()), span,
                 f"{top[0][0]}-{top[0][1]}:{top[1]}" if top else ""])
    continue
os.makedirs(D + "promoter_candidates/mapping", exist_ok=True)
out = D + f"promoter_candidates/mapping/tss_estimates_{os.environ.get("TAG", "")}{len(libs)}libs.tsv"
with open(out, "w") as o:
    w = csv.writer(o, delimiter="\t")
    w.writerow(["gene_id", "strand", "ref_CPM_median_CDS", "first_CDS_exon_support", "n_unsupported_5prime_exons_skipped", "annotated_start_coord", "used_start_coord", "est_TSS_coord", "est_5UTR_len_bp", "n_5UTR_introns_bridged", "window_edge_reached", "reaches_upstream_gene",
                "junction_reads_5UTR_intron", "junction_reads_spanning_start_codon", "top_upstream_intron_start-end:reads"]); w.writerows(rows)
print("done", len(rows), out)
