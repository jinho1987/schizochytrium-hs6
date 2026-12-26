"""Build the construct list for the promoter validation protocol.

Everything is read from this repository (nothing from the manuscript drive), so
it can be re-run by anyone. Writes to ../validation/:

  stage1_constructs.tsv         the Stage 1 construct list (26 rows)
  ordering_additions.tsv/.fasta parts to ORDER IN ADDITION to the round-1 order sheet:
                                  - in-cis reference promoters (g7110, g14250)
                                  - the standard 5'UTR (leader) part
                                  - and any part rebuilt here that differs from the
                                    committed round-1 fragment (none while
                                    order_sheet_round1_synthesis.fasta is current)
  crosscheck_parts.tsv/.fasta   parts rebuilt here independently of make_order_sheet.py
                                that are already in the round-1 sheet and match it byte
                                for byte: the BbsI parts (g227, g5973) and the
                                domesticated g4898 (g4898-dom). NOT to be ordered again;
                                the two test scripts use them as a reference.
  stage3_truncation_ladder.tsv  5' truncations of every round-1 + reference promoter
  overhang_check.tsv            digestion check of every fragment in the repo and here

History. make_order_sheet.py and make_runfree_variants.py first flanked every part
with one spacer length and a 4-nt overhang, whatever the enzyme. That is right for
BsaI and BsmBI. BbsI cuts 2 nt from its site, so its fragments yielded GAGN instead
of GGAG; SapI leaves a 3-nt overhang and cannot give a 4-nt fusion site. 7 of the 35
fragments were wrong (see verify_overhangs.py). Both scripts now use the
enzyme-specific spacer and never pick SapI, and the order files in this folder have
been regenerated with them. g4898 has no clean 4-nt enzyme, so it is domesticated for
BsaI (two bases changed); the native sequence needs enzyme-free assembly.

Run from anywhere:  python3 make_assay_manifest.py
Self-test: the script first rebuilds the 23 round-1 parts and requires the site
counts to match order_sheet_round1.tsv and every committed fragment that gives the
intended overhangs to be byte-identical to order_sheet_round1_synthesis.fasta.
"""
import csv
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from verify_overhangs import ENZYMES, OVERHANG, check_fragment, rc, read_fasta  # noqa: E402

P = HERE.parent                      # promoters/
V = P / "validation"
V.mkdir(exist_ok=True)

BUFFER = "GC"
ASSEMBLY_ENZYMES = ["BsaI", "BsmBI", "BbsI"]          # the 4-nt-overhang enzymes
REFERENCE_GENES = ["g7110", "g14250"]
STD_LEADER_GENE = "g227"                               # 50 bp, no intron, native to the benchmark
TRUNC_LENGTHS = [150, 300, 500, 750, 1000, 1500]
CLONES_TARGET = 8                                      # power_analysis.py: s=0.3, 2-fold, 11 comparisons


# ----------------------------------------------------------------- helpers --
def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fasta_by_gene(path):
    d = {}
    for header, seq in read_fasta(path):
        d[header.split("|")[0]] = seq
    return d


def sites(seq, enzyme):
    rec = ENZYMES[enzyme][0]
    return sorted([(m.start(), "+") for m in re.finditer("(?=%s)" % rec, seq)]
                  + [(m.start(), "-") for m in re.finditer("(?=%s)" % rc(rec), seq)])


def longest_run(seq):
    return max((len(m.group(0)) for m in re.finditer(r"(.)\1*", seq)), default=0)


def gc(seq):
    return (seq.count("G") + seq.count("C")) / len(seq)


def flank(core, enzyme, part):
    """Orderable molecule: buffer, site, enzyme-specific spacer, overhang, part,
    overhang, spacer, site, buffer. Spacer length = the enzyme's top-strand cut offset."""
    site, top, _ = ENZYMES[enzyme]
    spacer = "A" * top
    left, right = OVERHANG[part]
    return BUFFER + site + spacer + left + core + right + rc(spacer) + rc(site) + BUFFER


def usable(core, enzyme, part):
    """Enzyme is usable when it has no internal site, the flanked fragment has
    exactly the two intended sites (no site made at a junction), and a simulated
    digest gives the intended overhangs."""
    if sites(core, enzyme):
        return False
    frag = flank(core, enzyme, part)
    return len(sites(frag, enzyme)) == 2 and check_fragment(frag, enzyme, part)[2]


def choose_enzyme(core, part):
    clean = [e for e in ASSEMBLY_ENZYMES if usable(core, e, part)]
    return (clean[0] if clean else None), clean


def domesticate(core, enzyme, tss=None):
    """One transition at the central base of each internal site. Returns (seq, notes)
    where notes give position (1-based, from the 5' end) and distance to the TSS.
    The TSS is the 3' end of the promoter, which is the end of `core` for a
    promoter-only part but NOT for promoter + 5'UTR: pass `tss` (the promoter's
    length) there, or the distance is overstated by the length of the UTR.
    A choice made for convenience, not because the base is known to be unimportant."""
    tss = len(core) if tss is None else tss
    seq, notes = list(core), []
    for pos, _ in sites(core, enzyme):
        mid = pos + len(ENZYMES[enzyme][0]) // 2
        new = {"A": "G", "G": "A", "C": "T", "T": "C"}[core[mid]]
        where = ("%d bp from TSS" % (tss - mid) if mid < tss
                 else "%d bp downstream of TSS" % (mid - tss + 1))
        notes.append("%s@%d %s>%s (%s)" % (enzyme, mid + 1, core[mid], new, where))
        seq[mid] = new
    return "".join(seq), notes


# ------------------------------------------------------------------- inputs --
trimmed = fasta_by_gene(P / "key_promoters_trimmed.fasta")
spliced = fasta_by_gene(P / "key_promoters_promUTR_spliced.fasta")
genomic = fasta_by_gene(P / "key_promoters_promUTR_genomic.fasta")
order = read_tsv(P / "order_sheet_round1.tsv")
key = {r["gene_id"]: r for r in read_tsv(P / "key_promoters_final.tsv")}
both = {r["gene_id"]: r for r in read_tsv(P / "key_promoters_both_strains.tsv")}
repo_frags = {}
for h, s in read_fasta(P / "order_sheet_round1_synthesis.fasta"):
    g, part = h.split("|")[:2]
    repo_frags[(g, part)] = s


def part_sequence(gene, part):
    if part == "promoter":
        return trimmed.get(gene)
    if part == "promoter_5UTR":
        return spliced.get(gene) or genomic.get(gene)
    raise ValueError(part)


# ---------------------------------------------------------------- self-test --
# Every committed fragment that gives the intended overhangs must be exactly what is
# rebuilt here. Those that do not (BbsI with the old 1-nt spacer, SapI) are counted and
# rebuilt below. If make_order_sheet.py has since been re-run with the spacer fix, every
# fragment qualifies, the domesticated g4898 included (rebuilt with domesticate() above).
ok_counts = same_frag = differ = 0
for r in order:
    g, part = r["gene_id"], r["part"]
    core = part_sequence(g, part)
    counts = {e: len(sites(core, e)) for e in ENZYMES}
    assert all(counts[e] == int(r[e]) for e in ENZYMES), "site counts differ for %s %s" % (g, part)
    ok_counts += 1
    enzyme_repo = r["enzyme_recommended"]
    if enzyme_repo in ASSEMBLY_ENZYMES and check_fragment(repo_frags[(g, part)], enzyme_repo, part)[2]:
        built = domesticate(core, enzyme_repo)[0] if r["domestication_needed"] == "True" else core
        assert flank(built, enzyme_repo, part) == repo_frags[(g, part)], \
            "fragment differs for %s %s" % (g, part)
        same_frag += 1
    else:
        differ += 1
print("self-test: site counts agree for %d/%d parts; %d committed fragments are byte-identical to "
      "the independent rebuild%s" % (ok_counts, len(order), same_frag,
                                      "" if not differ else
                                      "; %d give the wrong overhangs (order files made before the spacer "
                                      "fix) and are replaced in ordering_additions" % differ))


# ------------------------------------------------- ordering additions & checks --
FIELDS = ["gene_id", "part", "reason", "enzyme", "part_bp", "fragment_bp", "overhang_ok", "note"]
additions, fasta_out = [], []          # to order, in addition to the round-1 sheet
crosscheck, cross_fasta = [], []       # rebuilt here and already in the round-1 sheet


def add(gene, part, core, why, note="", same_as=None, why_same=None):
    """Build one part. `same_as` is the round-1 fragment it should equal. If it does, the
    part is already in the order sheet: it goes to the cross-check list (reason `why_same`)
    and must not be ordered again. Otherwise it is something to order and goes to the
    additions. A part with no clean enzyme has no fragment and is recorded as a note."""
    enzyme, clean = choose_enzyme(core, part)
    if enzyme is None:
        crosscheck.append({"gene_id": gene, "part": part, "reason": why, "enzyme": "none",
                           "part_bp": len(core), "fragment_bp": "", "overhang_ok": "",
                           "note": ("no 4-nt-overhang enzyme is clean; " + note).strip("; ")})
        return None
    frag = flank(core, enzyme, part)
    ok = check_fragment(frag, enzyme, part)[2]
    already = same_as is not None and frag == same_as
    row = {"gene_id": gene, "part": part, "reason": why_same if already else why,
           "enzyme": enzyme, "part_bp": len(core), "fragment_bp": len(frag),
           "overhang_ok": ok, "note": note}
    record = ">%s|%s|%s_synthesis_%dbp\n%s\n" % (gene, part, enzyme, len(frag), frag)
    (crosscheck if already else additions).append(row)
    (cross_fasta if already else fasta_out).append(record)
    return enzyme


# (a) the round-1 parts that use BbsI (2-nt spacer), rebuilt here and compared with the sheet
for r in order:
    if r["enzyme_recommended"] == "BbsI":
        g, part = r["gene_id"], r["part"]
        add(g, part, part_sequence(g, part), "replaces round-1 fragment (BbsI needs a 2-nt spacer)",
            same_as=repo_frags[(g, part)],
            why_same="BbsI part with the 2-nt spacer, rebuilt independently; identical to the "
                     "round-1 fragment")

# (b) g4898: BsaI 2 sites, BsmBI 2, BbsI 1 -> no 4-nt enzyme is clean for the native sequence.
#     The order sheet domesticates it for BsaI (two bases changed); rebuilt separately here.
for part in ("promoter", "promoter_5UTR"):
    core = part_sequence("g4898", part)
    add("g4898", part, core, "native sequence: no clean 4-nt enzyme",
        "assemble the native sequence enzyme-free (HiFi/Gibson) from PCR if it is wanted")
    assert core.startswith(trimmed["g4898"])         # promoter, then (for the 5'UTR part) its UTR
    dom, notes = domesticate(core, "BsaI", tss=len(trimmed["g4898"]))
    assert not sites(dom, "BsaI")
    add("g4898-dom", part, dom, "replaces round-1 SapI fragment (SapI cannot give a 4-nt overhang)",
        "; ".join(notes), same_as=repo_frags.get(("g4898", part)),
        why_same="domesticated BsaI part (two bases changed), rebuilt independently; identical "
                 "to the round-1 fragment")

# (c) in-cis reference promoters, not in round 1
for g in REFERENCE_GENES:
    for part in ("promoter", "promoter_5UTR"):
        core = part_sequence(g, part)
        if core:
            add(g, part, core, "in-cis reference promoter (flat, unidirectional, no type IIS sites)")

# (d) standard leader = g227's own 50 bp spliced 5'UTR (no intron)
g = STD_LEADER_GENE
assert spliced[g].startswith(trimmed[g])
leader = spliced[g][len(trimmed[g]):]
add("LDR-" + g, "leader", leader, "standard 5'UTR for every promoter-only construct")


def write_tsv(path, rows):
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


write_tsv(V / "ordering_additions.tsv", additions)
(V / "ordering_additions.fasta").write_text("".join(fasta_out))
write_tsv(V / "crosscheck_parts.tsv", crosscheck)
(V / "crosscheck_parts.fasta").write_text("".join(cross_fasta))
print("ordering_additions: %d rows, %d fragments written (to order)" % (len(additions), len(fasta_out)))
print("crosscheck_parts: %d rows, %d fragments written (already in the round-1 sheet)"
      % (len(crosscheck), len(cross_fasta)))
for label, rows_ in (("order", additions), ("cross-check", crosscheck)):
    for a in rows_:
        print("  %-11s %-10s %-14s %-6s %5s bp  ok=%-5s %s" % (label, a["gene_id"], a["part"], a["enzyme"],
                                                              a["part_bp"], a["overhang_ok"], a["reason"]))


# ----------------------------------------------------------- stage 1 table --
def predicted(gene):
    k, b = key.get(gene, {}), both.get(gene, {})
    return {"predicted_class": k.get("kind", "").replace("_both_strains", ""),
            "mean_TPM": k.get("mean_TPM", ""), "CV_all6": k.get("CV_all6", ""),
            "log2_68h_vs_20h": b.get("log2_68h_vs_20h", ""),
            "upstream_neighbour": k.get("upstream_neighbour", ""),
            "flags": k.get("flags", "")}


def assembly_for(core, part):
    """(enzyme, domesticated): an enzyme that is clean for the native part, else the first
    one that is clean after domestication, which is what make_order_sheet.py orders."""
    enzyme, _ = choose_enzyme(core, part)
    if enzyme:
        return enzyme, False
    dom, _ = domesticate(core, ASSEMBLY_ENZYMES[0])
    return (ASSEMBLY_ENZYMES[0], True) if usable(dom, ASSEMBLY_ENZYMES[0], part) else (None, False)


def construct_note(gene, part):
    notes = []
    if gene == "g227" and part == "promoter":
        notes.append("same DNA as S1-g227-PU (the standard leader is g227's own); an assembly-route replicate, "
                     "drop it to save clones")
    if gene == "g5973" and part == "promoter":
        notes.append("no promoter+5'UTR part (estimated 5'UTR 0 bp); first CDS exon has 0.23 of median depth, "
                     "the lowest of the twelve - check the start by RACE first")
    if gene == "g4898":
        notes.append("no clean 4-nt enzyme for the native sequence: the order sheet carries g4898-dom "
                     "(BsaI, two bases changed); the native sequence needs HiFi/Gibson (Stage 3f compares them)")
    if gene == "g10467":
        notes.append("20 bp poly-T at 298-318 bp from the TSS; run-free variants in runfree_variants.tsv "
                     "(BsaI fragments; overhangs verified)")
    if gene in ("g1020", "g7001", "g35") and part == "promoter_5UTR":
        notes.append("the native 5'UTR here is the SPLICED form; the intron-containing form is in "
                     "key_promoters_promUTR_genomic.fasta (Stage 3b)")
    return "; ".join(notes)


ref_gene = REFERENCE_GENES[0]
rows = []
for r in order:
    g, part = r["gene_id"], r["part"]
    core = part_sequence(g, part)
    enzyme, domesticated = assembly_for(core, part)
    leader_note = "native 5'UTR (spliced)" if part == "promoter_5UTR" else "standard leader LDR-%s" % STD_LEADER_GENE
    role = "benchmark" if g == "g227" and part == "promoter_5UTR" else "test"
    rows.append({"construct_id": "S1-%s-%s" % (g, "P" if part == "promoter" else "PU"),
                 "role": role, "test_promoter": g, "test_part": part, "test_part_bp": len(core),
                 "leader": leader_note, "reference_cassette": "%s (promoter_5UTR)" % ref_gene,
                 "assembly_enzyme": ((enzyme + ", domesticated" if domesticated else enzyme)
                                    or "none clean"),
                 **predicted(g), "synthesis_risk": r["synthesis_risk"],
                 "clones_target": CLONES_TARGET, "strain_stage1": "#4",
                 "notes": construct_note(g, part)})
for cid, role, note in [
        ("S1-NEG", "negative", "test cassette has no promoter; reference cassette intact"),
        ("S1-SWAP", "bias control", "g227 drives the REFERENCE reporter and %s the TEST reporter "
                                     "(reporters exchanged)" % ref_gene),
        ("S1-LAB", "positive", "the promoter that drives your working marker, placed in the test cassette "
                               "(fill in; skip if none)")]:
    rows.append({"construct_id": cid, "role": role, "test_promoter": "", "test_part": "", "test_part_bp": "",
                 "leader": "", "reference_cassette": "%s (promoter_5UTR)" % ref_gene, "assembly_enzyme": "",
                 "predicted_class": "", "mean_TPM": "", "CV_all6": "", "log2_68h_vs_20h": "",
                 "upstream_neighbour": "", "flags": "", "synthesis_risk": note,
                 "clones_target": CLONES_TARGET, "strain_stage1": "#4", "notes": ""})
with open(V / "stage1_constructs.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)
print("stage1_constructs: %d constructs (%d promoter-only, %d promoter+5'UTR, 3 controls)"
      % (len(rows), sum(r["construct_id"].endswith("-P") for r in rows),
         sum(r["construct_id"].endswith("-PU") for r in rows)))

# --------------------------------------------------------- truncation ladder --
ladder = []
for g in [r["gene_id"] for r in order if r["part"] == "promoter"] + REFERENCE_GENES:
    full = trimmed[g]
    for L in sorted({x for x in TRUNC_LENGTHS if x < len(full)} | {len(full)}):
        core = full[-L:]                         # anchored at the TSS end
        enz, clean = choose_enzyme(core, "promoter")
        ladder.append({"gene_id": g, "length_bp": L, "full_length": L == len(full),
                       "GC": round(gc(core), 3), "max_homopolymer": longest_run(core),
                       "BsaI": len(sites(core, "BsaI")), "BsmBI": len(sites(core, "BsmBI")),
                       "BbsI": len(sites(core, "BbsI")), "SapI": len(sites(core, "SapI")),
                       "assembly_enzyme": enz or "none clean",
                       "synthesis_risk": ">=8bp homopolymer" if longest_run(core) >= 8 else ""})
with open(V / "stage3_truncation_ladder.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(ladder[0]), delimiter="\t")
    w.writeheader()
    w.writerows(ladder)
print("stage3_truncation_ladder: %d fragments for %d promoters" % (len(ladder), len({r["gene_id"] for r in ladder})))

# ------------------------------------------------------------ overhang check --
check = []
for label, path in [("round-1 order", P / "order_sheet_round1_synthesis.fasta"),
                    ("run-free variants", P / "runfree_variants_synthesis.fasta"),
                    ("ordering_additions", V / "ordering_additions.fasta"),
                    ("cross-check parts", V / "crosscheck_parts.fasta")]:
    for h, s in read_fasta(path):
        f = h.split("|")
        enz = next((e for e in ENZYMES if e in h), None)
        left, right, ok = check_fragment(s, enz, f[1])
        check.append({"file": label, "fragment": h.split("_synthesis")[0], "enzyme": enz,
                      "left_overhang": left, "right_overhang": right, "overhangs_correct": ok})
with open(V / "overhang_check.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(check[0]), delimiter="\t")
    w.writeheader()
    w.writerows(check)
for label in ("round-1 order", "run-free variants", "ordering_additions", "cross-check parts"):
    sub = [c for c in check if c["file"] == label]
    print("overhang check, %-18s %d fragments, %d wrong" % (label, len(sub), sum(not c["overhangs_correct"] for c in sub)))
