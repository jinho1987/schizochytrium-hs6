"""Offline test for make_order_sheet.py. Needs no manuscript drive.

Runs the generator on this repository's own copies of its inputs (promoters/),
writes to a temporary folder, and checks what it wrote against verify_overhangs.py,
which keeps its own table of enzyme cut positions and simulates the digestion. The
two tables are written independently, so a mistake in one shows up in the other.

What it checks
  0. The checker itself: the old layout (1-nt BbsI spacer, SapI) is flagged wrong
     and the corrected layout is accepted, so the test cannot pass for lack of teeth.
  1. Every synthesis fragment gives the intended overhangs on both ends.
     (Also: with --out-dir, nothing under promoters/ is created or changed.)
  2. No fragment uses SapI, and each carries exactly two sites of its own enzyme.
  3. The FASTA, the order table and the primer table agree with one another:
     enzyme, length, domestication flag, and primer tails equal to the fragment ends.
  4. The committed order files are up to date: the FASTA is byte-identical to a fresh
     run, and the order and primer tables agree with it on enzyme, length,
     domestication and primers. This fails if a generator is changed without
     regenerating the files, or the other way round.
  5. The BbsI fragments and the domesticated g4898 equal the parts that
     make_assay_manifest.py builds separately (validation/crosscheck_parts.fasta, or
     ordering_additions.fasta if an order file is out of date).

Run:  python3 test_make_order_sheet.py        (exit status 1 if anything fails)
Needs pandas, like the generator. Nothing is written inside the repository.
"""
import csv
import importlib.util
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
    """{(gene, part): (header, sequence)} from a synthesis FASTA."""
    return {tuple(h.split("|")[:2]): (h, s) for h, s in read_fasta(path)}


def tsv(path):
    with open(path, newline="", encoding="utf-8") as f:
        return {(r["gene_id"], r["part"]): r for r in csv.DictReader(f, delimiter="\t")}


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

# ---- run the generator -------------------------------------------------------
print("\nrunning make_order_sheet.py on this repository's inputs")
if importlib.util.find_spec("pandas") is None:
    raise SystemExit("pandas is required (the generator uses it); pip install pandas")
tmp = tempfile.TemporaryDirectory()
out = Path(tmp.name)
before = snapshot()
run = subprocess.run([sys.executable, str(HERE / "make_order_sheet.py"),
                      "--data-dir", str(P), "--out-dir", str(out)],
                     capture_output=True, text=True, encoding="utf-8")
check(run.returncode == 0, "generator exits 0 without the manuscript drive",
      (run.stderr or run.stdout)[-400:])
if run.returncode != 0:
    raise SystemExit(1)
for name in ("order_sheet_round1.tsv", "order_sheet_round1_primers.tsv",
             "order_sheet_round1_synthesis.fasta", "ORDER_SHEET_round1.md"):
    check((out / name).exists(), "wrote " + name)
check(snapshot() == before,
      "with --out-dir, no file under promoters/ is created or changed")

new = records(out / "order_sheet_round1_synthesis.fasta")
table = tsv(out / "order_sheet_round1.tsv")
primers = tsv(out / "order_sheet_round1_primers.tsv")
check(len(new) > 0 and set(new) == set(table) == set(primers),
      "FASTA, order table and primer table list the same %d parts" % len(new))

# ---- 1-2. every fragment ------------------------------------------------------
print("\n1-2. every fragment, by simulated digestion")
bad = []
for (gene, part), (header, seq) in sorted(new.items()):
    enz = enzyme_of(header)
    left, right, ok = check_fragment(seq, enz, part)
    if enz == "SapI" or not ok or n_sites(seq, enz) != 2:
        bad.append("%s %s %s left %s right %s sites %d" % (gene, part, enz, left, right, n_sites(seq, enz)))
check(not bad, "all %d fragments: intended overhangs, two sites each, no SapI" % len(new),
      "; ".join(bad))
check(any(enzyme_of(h) == "BbsI" for h, _ in new.values()),
      "at least one BbsI fragment is built, so the 2-nt spacer is exercised")

# ---- 3. the three outputs agree ------------------------------------------------
print("\n3. FASTA, order table and primer table agree")
mism = []
for key, (header, seq) in sorted(new.items()):
    t, pr = table[key], primers[key]
    enz = enzyme_of(header)
    flagged = header.endswith("|domesticated")
    if (t["enzyme_recommended"] != enz or pr["enzyme"] != enz
            or int(t["synthesis_fragment_bp"]) != len(seq) or int(pr["product_bp"]) != len(seq)
            or (t["domestication_needed"] == "True") != flagged
            or bool(pr.get("note")) != flagged):
        mism.append("%s %s" % key)
        continue
    ftail = pr["fwd_primer"][:len(pr["fwd_primer"]) - int(pr["fwd_anneal_nt"])]
    rtail = pr["rev_primer"][:len(pr["rev_primer"]) - int(pr["rev_anneal_nt"])]
    if not (seq.startswith(ftail) and seq.endswith(rc(rtail))):
        mism.append("%s %s (primer tails)" % key)
check(not mism, "enzyme, length, domestication flag and primer tails match the fragments",
      "; ".join(mism))

# ---- 4. the committed files are what the generator produces now ----------------------
print("\n4. the committed order files are up to date")
committed = records(P / "order_sheet_round1_synthesis.fasta")
diff = sorted(k for k in set(committed) | set(new) if committed.get(k) != new.get(k))
check(len(committed) > 0 and not diff,
      "all %d committed fragments are byte-identical to a fresh run (header and sequence)" % len(committed),
      ", ".join("%s %s" % k for k in diff))
ctable, cprimers = tsv(P / "order_sheet_round1.tsv"), tsv(P / "order_sheet_round1_primers.tsv")
cols = ("enzyme_recommended", "enzymes_clean", "domestication_needed", "domestication_changes",
        "synthesis_fragment_bp", "synthesis_risk")
pcols = ("enzyme", "fwd_primer", "rev_primer", "product_bp", "note")
stale = [k for k in table if k not in ctable or k not in cprimers
         or any(ctable[k].get(c) != table[k][c] for c in cols)
         or any(cprimers[k].get(c) != primers[k][c] for c in pcols)]
check(set(ctable) == set(table) == set(cprimers) and not stale,
      "the committed order and primer tables agree with a fresh run (enzyme, length, "
      "domestication, primers)", ", ".join("%s %s" % k for k in stale))

# ---- 5. cross-check against the separately built parts ----------------------------
print("\n5. against the parts that make_assay_manifest.py builds")
adds = {}
for name in ("crosscheck_parts.fasta", "ordering_additions.fasta"):   # where the manifest puts them
    if (P / "validation" / name).exists():
        adds.update(records(P / "validation" / name))
if not adds:
    print("  skipped: no manifest output found under validation/")
else:
    wrong, n = [], 0
    for (gene, part), (header, seq) in sorted(new.items()):
        if enzyme_of(header) == "BbsI":
            other = adds.get((gene, part))
        elif header.endswith("|domesticated"):
            other = adds.get((gene + "-dom", part))
        else:
            continue
        n += 1
        if other is None or other[1] != seq:
            wrong.append("%s %s" % (gene, part))
    check(n > 0 and not wrong, "%d BbsI or domesticated fragments equal the separately built ones" % n,
          ", ".join(wrong))

tmp.cleanup()
print("\n%s" % ("all checks passed" if not fails else "%d check(s) FAILED: %s" % (len(fails), "; ".join(fails))))
sys.exit(1 if fails else 0)
