"""Offline test for make_runfree_variants.py. Needs no manuscript drive.

Runs the generator on this repository's own copies of its inputs (promoters/),
writes to a temporary folder, and checks what it wrote against verify_overhangs.py,
which keeps its own table of enzyme cut positions and simulates the digestion. The
two tables are written independently, so a mistake in one shows up in the other.

The real data never needs BbsI (no run-free part has a clean BbsI but an unclean
BsaI and BsmBI), so on its own it would leave the 2-nt BbsI spacer untested in this
script. Part A therefore also feeds the generator a small synthetic dataset built to
force each path: BsaI, BbsI, and domestication.

What it checks
  0. The checker itself: the old layout (1-nt BbsI spacer, SapI) is flagged wrong
     and the corrected layout is accepted, so the test cannot pass for lack of teeth.
  A. Synthetic parts: a clean part gets BsaI; one with BsaI and BsmBI sites gets BbsI
     (the 2-nt spacer); one with all three usable enzymes cut gets a domesticated
     BsaI fragment, never SapI. Every fragment gives the intended overhangs.
  B. Real data:
     1. Every fragment gives the intended overhangs, carries exactly two sites of its
        own enzyme, and is not SapI. (Also: with --out-dir, nothing under promoters/
        is created or changed.)
     2. The set of variants, and the sequence inside each fragment, equal what is
        derived here from the trimmed promoters: the run collapsed to 7 bp, or the
        3' stretch below the last run. No run of 8 bp or more is left.
     3. The FASTA and the table agree: enzyme, length, domestication flag.
     4. The committed run-free files are up to date: the FASTA is byte-identical to a
        fresh run and the table agrees with it. This fails if the generator is changed
        without regenerating the files, or the other way round.
     5. The domesticated fragments (g4898) equal the separately built g4898-dom parts
        of validation/crosscheck_parts.fasta (or ordering_additions.fasta if an order
        file is out of date), with the run collapsed.

Run:  python3 test_make_runfree_variants.py       (exit status 1 if anything fails)
Needs pandas, like the generator. Nothing is written inside the repository.
"""
import csv
import importlib.util
import random
import re
import subprocess
import sys
import tempfile
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from verify_overhangs import ENZYMES, OVERHANG, check_fragment, enzyme_of, rc, read_fasta  # noqa: E402

P = HERE.parent                      # promoters/
RUN_FLAG, COLLAPSE_TO, TRUNC_MIN = 8, 7, 200      # the generator's conventions
fails = []


def check(ok, what, detail=""):
    print("  %s  %s%s" % ("PASS" if ok else "FAIL", what, ("  -> " + detail) if detail and not ok else ""))
    if not ok:
        fails.append(what)


def n_sites(seq, enzyme):
    """Recognition sites of `enzyme` on both strands, overlaps included."""
    site = ENZYMES[enzyme][0]
    return len(re.findall("(?=%s)" % site, seq)) + len(re.findall("(?=%s)" % rc(site), seq))


def snapshot():
    """Every file under promoters/ with its modification time (caches excluded)."""
    return {str(p): p.stat().st_mtime_ns for p in P.rglob("*")
            if p.is_file() and "__pycache__" not in p.parts}


def records(path):
    """{(gene, part, variant): (header, sequence)} from a run-free synthesis FASTA."""
    return {tuple(h.split("|")[:3]): (h, s) for h, s in read_fasta(path)}


def tsv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return {(r["gene_id"], r["part"], r["variant"]): r for r in csv.DictReader(f, delimiter="\t")}


def core_of(frag, enzyme):
    """The part between the two flanks: buffer, site, spacer, 4-nt fusion site."""
    site, top, _ = ENZYMES[enzyme]
    n = 2 + len(site) + top + 4
    return frag[n:len(frag) - n]


def runs(seq):
    return [(m.start(), m.end(), m.group(1)) for m in re.finditer(r"(.)\1{%d,}" % (RUN_FLAG - 1), seq)]


def collapse(seq):
    for a, b, base in sorted(runs(seq), reverse=True):
        seq = seq[:a] + base * COLLAPSE_TO + seq[b:]
    return seq


def longest_run(seq):
    return max((len(m.group(0)) for m in re.finditer(r"(.)\1*", seq)), default=0)


def run_generator(data_dir, out_dir):
    return subprocess.run([sys.executable, str(HERE / "make_runfree_variants.py"),
                           "--data-dir", str(data_dir), "--out-dir", str(out_dir)],
                          capture_output=True, text=True, encoding="utf-8")


# ---- 0. the checker has teeth ------------------------------------------------
print("0. the checker flags the old layout and accepts the corrected one")
core = "ACGT" * 40                                    # no site for any of the four enzymes


def build(enzyme, spacer):
    site = ENZYMES[enzyme][0]
    return "GC" + site + spacer + "GGAG" + core + "TACT" + rc(spacer) + rc(site) + "GC"


check(check_fragment(build("BbsI", "A"), "BbsI", "promoter")[2] is False,
      "BbsI with the old 1-nt spacer is flagged wrong")
check(check_fragment(build("BbsI", "AA"), "BbsI", "promoter")[2] is True,
      "BbsI with a 2-nt spacer is accepted")
check(check_fragment(build("BsaI", "A"), "BsaI", "promoter")[2] is True,
      "BsaI with a 1-nt spacer is accepted")
check(check_fragment(build("SapI", "A"), "SapI", "promoter")[2] is False,
      "SapI cannot give a 4-nt overhang whatever the spacer")

if importlib.util.find_spec("pandas") is None:
    raise SystemExit("pandas is required (the generator uses it); pip install pandas")

# ---- A. synthetic parts that force each path -----------------------------------
print("\nA. synthetic parts that force BsaI, BbsI and domestication")
PATS = {s for e in ENZYMES for s in (ENZYMES[e][0], rc(ENZYMES[e][0]))}


def extend(text, n, rng):
    """Append n random bases that never complete a recognition site (either strand,
    any of the four enzymes) or a run of five."""
    for _ in range(n):
        while True:
            cand = text + rng.choice("ACGT")
            if not any(cand.endswith(p) for p in PATS) and len(set(cand[-5:])) > 1:
                text = cand
                break
    return text


def make_promoter(rng, sites):
    """~1.3 kb with a 9-bp poly-A run 260+ bp from the 3' end, then `sites` placed in
    the stretch below it, so both the truncated and the collapsed variants keep them."""
    p = extend("TTAGCATTGC", 990, rng) + "C" + "A" * 9 + "TGCAAC"
    p = extend(p, 130, rng)
    for s in sites:
        p = extend(p, 70, rng) + s
    return extend(p, 120, rng) + "CAGTTGACTA"


rng = random.Random(20240601)
site = {e: ENZYMES[e][0] for e in ENZYMES}
cases = {  # gene: (sites placed, expected enzyme, expected domesticated)
    "s1": ([], "BsaI", False),
    "s2": ([site["BsaI"], site["BsmBI"]], "BbsI", False),
    "s3": ([site["BsaI"], site["BsmBI"], site["BbsI"]], "BsaI", True),
}
tmp = tempfile.TemporaryDirectory()
synth, synth_out = Path(tmp.name) / "in", Path(tmp.name) / "out"
synth.mkdir()
native = {}
for g, (placed, _, _) in cases.items():
    prom = make_promoter(rng, placed)
    utr = extend("GTCATTGACA", 50, rng)
    native[g] = (prom, utr)
want_counts = {"s1": (0, 0, 0), "s2": (1, 1, 0), "s3": (1, 1, 1)}
fixture_ok = all(
    tuple(n_sites(native[g][0], e) for e in ("BsaI", "BsmBI", "BbsI")) == want_counts[g]
    and n_sites(native[g][0], "SapI") == 0 and len(runs(native[g][0])) == 1
    and len(native[g][0]) - runs(native[g][0])[0][1] >= TRUNC_MIN for g in cases)
check(fixture_ok, "the synthetic promoters have the intended sites and one 9-bp run")
(synth / "key_promoters_trimmed.fasta").write_text(
    "".join(">%s|synthetic\n%s\n" % (g, native[g][0]) for g in cases), encoding="utf-8")
(synth / "key_promoters_promUTR_spliced.fasta").write_text(
    "".join(">%s|synthetic\n%s\n" % (g, native[g][0] + native[g][1]) for g in cases), encoding="utf-8")
(synth / "order_sheet_round1.tsv").write_text(
    "gene_id\tpart\tprotein\tmean_TPM\n" + "".join("%s\tpromoter\tsynthetic\t100\n" % g for g in cases),
    encoding="utf-8")
run = run_generator(synth, synth_out)
check(run.returncode == 0, "generator exits 0 on the synthetic data", (run.stderr or run.stdout)[-400:])
if run.returncode != 0:
    raise SystemExit(1)
syn = records(synth_out / "runfree_variants_synthesis.fasta")
check(len(syn) == 12 and {k[0] for k in syn} == set(cases),
      "3 genes x 2 variants x 2 parts = 12 fragments (found %d)" % len(syn))
bad = []
for (g, part, variant), (header, seq) in sorted(syn.items()):
    enz = enzyme_of(header)
    want_enz, want_dom = cases[g][1], cases[g][2]
    left, right, ok = check_fragment(seq, enz, part)
    dom = header.endswith("|domesticated")
    if enz != want_enz or dom != want_dom or not ok or n_sites(seq, enz) != 2:
        bad.append("%s %s %s: %s%s left %s right %s sites %d"
                   % (g, part, variant, enz, " domesticated" if dom else "", left, right, n_sites(seq, enz)))
check(not bad, "clean part -> BsaI; BsaI+BsmBI cut -> BbsI (2-nt spacer); all three cut -> "
      "domesticated BsaI; all give the intended overhangs", "; ".join(bad))
check(not any(enzyme_of(h) == "SapI" for h, _ in syn.values()), "SapI is never chosen")
seq_bad = []
for (g, part, variant), (header, seq) in sorted(syn.items()):
    prom, utr = native[g]
    head = prom[runs(prom)[0][1]:] if variant == "truncated" else collapse(prom)
    want = head + (utr if part == "promoter_5UTR" else "")
    got = core_of(seq, enzyme_of(header))
    diffs = [i for i in range(min(len(got), len(want))) if got[i] != want[i]]
    if len(got) != len(want) or len(diffs) != (1 if cases[g][2] else 0):
        seq_bad.append("%s %s %s: length %d vs %d, %d base(s) changed" % (g, part, variant, len(got), len(want), len(diffs)))
    elif cases[g][2] and n_sites(got, "BsaI") != 0:
        seq_bad.append("%s %s %s: a BsaI site is left" % (g, part, variant))
check(not seq_bad, "each fragment holds the native sequence, run fixed; the domesticated one differs "
      "by exactly the one base that removes its single BsaI site", "; ".join(seq_bad))

# ---- B. the real data ----------------------------------------------------------
print("\nB. running make_runfree_variants.py on this repository's inputs")
out = Path(tmp.name) / "real"
before = snapshot()
run = run_generator(P, out)
check(run.returncode == 0, "generator exits 0 without the manuscript drive", (run.stderr or run.stdout)[-400:])
if run.returncode != 0:
    raise SystemExit(1)
for name in ("runfree_variants.tsv", "runfree_variants_synthesis.fasta", "RUNFREE_VARIANTS.md"):
    check((out / name).exists(), "wrote " + name)
check(snapshot() == before, "with --out-dir, no file under promoters/ is created or changed")

new = records(out / "runfree_variants_synthesis.fasta")
table = tsv(out / "runfree_variants.tsv")
check(len(new) > 0 and set(new) == set(table),
      "FASTA and table list the same %d variants" % len(new))

print("\nB1. every fragment, by simulated digestion")
bad = []
for (g, part, variant), (header, seq) in sorted(new.items()):
    enz = enzyme_of(header)
    left, right, ok = check_fragment(seq, enz, part)
    if enz == "SapI" or not ok or n_sites(seq, enz) != 2:
        bad.append("%s %s %s %s left %s right %s sites %d" % (g, part, variant, enz, left, right, n_sites(seq, enz)))
check(not bad, "all %d fragments: intended overhangs, two sites each, no SapI" % len(new), "; ".join(bad))

print("\nB2. the sequence inside each fragment, derived independently")
trimmed = {h.split("|")[0]: s for h, s in read_fasta(P / "key_promoters_trimmed.fasta")}
spliced = {h.split("|")[0]: s for h, s in read_fasta(P / "key_promoters_promUTR_spliced.fasta")}
adds = {}                                           # bare parts, flanks stripped
for name in ("crosscheck_parts.fasta", "ordering_additions.fasta"):   # where the manifest puts them
    path = P / "validation" / name
    if path.exists():
        adds.update({tuple(h.split("|")[:2]): core_of(s, enzyme_of(h)) for h, s in read_fasta(path)})
genes = {g for g, _, _ in new}
expected, want_keys = {}, set()
for g in genes:
    prom = trimmed[g]
    utr = spliced[g][len(prom):] if g in spliced else ""
    rr = runs(prom)
    survives = len(prom) - max(b for _, b, _ in rr)
    for variant in ("truncated", "runcollapsed"):
        if variant == "truncated" and survives < TRUNC_MIN:
            continue
        for part in ("promoter", "promoter_5UTR"):
            if part == "promoter_5UTR" and not utr:
                continue
            want_keys.add((g, part, variant))
            header = new.get((g, part, variant), ("", ""))[0]
            if header.endswith("|domesticated"):
                # the separately built, domesticated promoter (+UTR) from make_assay_manifest.py
                src = adds.get((g + "-dom", part))
            else:
                src = prom + (utr if part == "promoter_5UTR" else "")
            # then the same run fix: collapse inside the promoter, or keep what lies below it
            expected[(g, part, variant)] = (
                None if src is None else
                src[max(b for _, b, _ in rr):] if variant == "truncated"
                else collapse(src[:len(prom)]) + src[len(prom):])
check(set(new) == want_keys, "the set of variants equals the one derived from the trimmed promoters "
      "(%d)" % len(want_keys), "extra: %s; missing: %s" % (sorted(set(new) - want_keys), sorted(want_keys - set(new))))
wrong = [k for k, (h, s) in new.items() if expected.get(k) is None or core_of(s, enzyme_of(h)) != expected[k]]
check(not wrong, "every fragment holds exactly the expected sequence (run collapsed to %d bp, or the "
      "3' stretch below the last run; domesticated parts compared with the manifest's g4898-dom)" % COLLAPSE_TO,
      ", ".join("%s %s %s" % k for k in wrong))
left_runs = [k for k, (h, s) in new.items() if longest_run(core_of(s, enzyme_of(h))) >= RUN_FLAG]
check(not left_runs, "no variant carries a run of %d bp or more" % RUN_FLAG, ", ".join("%s %s %s" % k for k in left_runs))

print("\nB3. FASTA and table agree")
mism = []
for key, (header, seq) in sorted(new.items()):
    t = table[key]
    enz = enzyme_of(header)
    flagged = header.endswith("|domesticated")
    if (t["enzyme_recommended"] != enz or int(t["synthesis_fragment_bp"]) != len(seq)
            or (t["domestication_needed"] == "True") != flagged
            or bool(t["domestication_changes"]) != flagged
            or (t["native_sequence"] == "True") != (key[2] == "truncated" and not flagged)):
        mism.append("%s %s %s" % key)
check(not mism, "enzyme, length, domestication flag and native-sequence flag match the fragments", "; ".join(mism))

print("\nB4. the committed run-free files are up to date")
committed = records(P / "runfree_variants_synthesis.fasta")
diff = sorted(k for k in set(committed) | set(new) if committed.get(k) != new.get(k))
check(len(committed) > 0 and not diff,
      "all %d committed fragments are byte-identical to a fresh run (header and sequence)" % len(committed),
      ", ".join("%s %s %s" % k for k in diff))
ctable = tsv(P / "runfree_variants.tsv")
cols = ("enzyme_recommended", "enzymes_clean", "domestication_needed", "domestication_changes",
        "synthesis_fragment_bp", "native_sequence", "max_homopolymer")
stale = [k for k in table if k not in ctable or any(ctable[k].get(c) != table[k][c] for c in cols)]
check(set(ctable) == set(table) and not stale,
      "the committed table agrees with a fresh run (enzyme, length, domestication, run length)",
      ", ".join("%s %s %s" % k for k in stale))

print("\nB5. domesticated fragments against the separately built g4898-dom")
flagged = [k for k, (h, s) in new.items() if h.endswith("|domesticated")]
if not adds:
    print("  skipped: %s not found" % "crosscheck_parts.fasta")
else:
    wrong = [k for k in flagged if enzyme_of(new[k][0]) != "BsaI" or (k[0] + "-dom", k[1]) not in adds
             or n_sites(core_of(new[k][1], "BsaI"), "BsaI") != 0]
    check(len(flagged) > 0 and not wrong,
          "%d domesticated fragments are BsaI, with no internal BsaI site, and equal the g4898-dom parts"
          % len(flagged), ", ".join("%s %s %s" % k for k in wrong))

tmp.cleanup()
print("\n%s" % ("all checks passed" if not fails else "%d check(s) FAILED: %s" % (len(fails), "; ".join(fails))))
sys.exit(1 if fails else 0)
