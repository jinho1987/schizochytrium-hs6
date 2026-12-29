"""Build the replacement order for the fragments whose overhangs were wrong.

The first version of the order files used one spacer length and one overhang
length for every type IIS enzyme. That is right for BsaI and BsmBI and wrong for
BbsI (which cuts 2 nt from its site, not 1) and for SapI (which leaves a 3-nt
overhang and cannot make a 4-nt fusion site at all). Seven fragments were
affected. Both generators and all order files have since been corrected.

This script does not re-derive which seven: it diffs the committed pre-fix order
files against the current ones and emits exactly the records that changed, so
the replacement list cannot drift from what is actually in the repository. Run
it with the two pre-fix FASTAs and the pre-fix primer table, which are obtained
from git:

    git show 44e9165:promoters/order_sheet_round1_synthesis.fasta > old_os.fa
    git show 44e9165:promoters/runfree_variants_synthesis.fasta   > old_rf.fa
    git show 44e9165:promoters/order_sheet_round1_primers.tsv     > old_primers.tsv
    python3 make_replacement_order.py old_os.fa old_rf.fa old_primers.tsv

Writes, into validation/:
    REPLACEMENT_ORDER.fasta   the corrected fragments, ready to send
    REPLACEMENT_ORDER.tsv     what changed per fragment, and why
    REPLACEMENT_PRIMERS.tsv   the corrected primers for the same parts
"""
import io
import os
import re
import sys

sys.stdout.reconfigure(encoding="utf-8")

HERE = os.path.dirname(os.path.abspath(__file__))
P = os.path.join(HERE, os.pardir) + os.sep
V = P + "validation" + os.sep

CUT = {"BsaI": (1, 4), "BsmBI": (1, 4), "BbsI": (2, 4), "SapI": (1, 3)}


def read_fasta(path):
    d, k = {}, None
    for line in io.open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if line[:1] == ">":
            k = line[1:]
            d[k] = []
        elif k is not None:
            d[k].append(line.strip())
    return {h: "".join(v) for h, v in d.items()}


def key_of(header):
    """gene|part, ignoring the variant and the enzyme/length tail."""
    f = header.split("|")
    gene, part = f[0], f[1]
    variant = f[2] if len(f) > 3 else ""
    if variant.endswith("bp") or "_synthesis_" in variant:
        variant = ""
    return (gene, part, variant)


def enzyme_of(header):
    m = re.search(r"\|([A-Za-z0-9]+)_synthesis_", header)
    return m.group(1) if m else "?"


def main():
    if len(sys.argv) < 4:
        raise SystemExit(__doc__)
    old = {}
    for p in sys.argv[1:3]:
        for h, s in read_fasta(p).items():
            old[key_of(h)] = (h, s)
    new = {}
    for name in ("order_sheet_round1_synthesis.fasta", "runfree_variants_synthesis.fasta"):
        for h, s in read_fasta(P + name).items():
            new[key_of(h)] = (h, s, name)

    rows, out = [], []
    for k in sorted(new, key=lambda t: (t[0], t[1], t[2])):
        nh, ns, src = new[k]
        if k not in old:
            continue                      # a part that did not exist before
        oh, os_ = old[k]
        if ns == os_:
            continue                      # unchanged: do NOT reorder
        oe, ne = enzyme_of(oh), enzyme_of(nh)
        # what the old fragment would actually have produced
        sp_o, ln_o = CUT.get(oe, (1, 4))
        sp_n, ln_n = CUT.get(ne, (1, 4))
        why = []
        if oe != ne:
            why.append("enzyme %s -> %s (%s cannot make a 4-nt fusion site)" % (oe, ne, oe)
                       if oe == "SapI" else "enzyme %s -> %s" % (oe, ne))
        if oe == ne and sp_o == 2:
            why.append("spacer corrected to %d nt for %s" % (sp_o, ne))
        if oe == "BbsI" or ne == "BbsI":
            why.append("BbsI cuts 2 nt from its site; the first version used 1 nt")
        if len(ns) != len(os_):
            why.append("%d -> %d bp" % (len(os_), len(ns)))
        rows.append({"gene_id": k[0], "part": k[1], "variant": k[2] or "-",
                     "file": src,
                     "old_enzyme": oe, "new_enzyme": ne,
                     "old_bp": len(os_), "new_bp": len(ns),
                     "part_sequence_changed": "yes" if ("dom" in nh or oe == "SapI") else "no",
                     "reason": "; ".join(why) or "sequence changed",
                     "new_header": nh})
        out.append(">%s\n%s\n" % (nh, ns))

    io.open(V + "REPLACEMENT_ORDER.fasta", "w", encoding="utf-8",
            newline="\n").write("".join(out))
    cols = ["gene_id", "part", "variant", "file", "old_enzyme", "new_enzyme",
            "old_bp", "new_bp", "part_sequence_changed", "reason", "new_header"]
    with io.open(V + "REPLACEMENT_ORDER.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(str(r[c]) for c in cols) + "\n")

    # the primers for the same parts, from the current table
    oldp = {}
    for i, line in enumerate(io.open(sys.argv[3], encoding="utf-8")):
        c = line.rstrip("\n").split("\t")
        if i == 0:
            ph = c
            continue
        oldp[(c[0], c[1])] = dict(zip(ph, c))
    affected = {(r["gene_id"], r["part"]) for r in rows}
    kept = []
    for i, line in enumerate(io.open(P + "order_sheet_round1_primers.tsv", encoding="utf-8")):
        c = line.rstrip("\n").split("\t")
        if i == 0:
            nph = c
            continue
        rec = dict(zip(nph, c))
        if (rec["gene_id"], rec["part"]) in affected:
            o = oldp.get((rec["gene_id"], rec["part"]), {})
            rec["fwd_changed"] = "yes" if o.get("fwd_primer") != rec["fwd_primer"] else "no"
            rec["rev_changed"] = "yes" if o.get("rev_primer") != rec["rev_primer"] else "no"
            kept.append(rec)
    pcols = nph + ["fwd_changed", "rev_changed"]
    with io.open(V + "REPLACEMENT_PRIMERS.tsv", "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\t".join(pcols) + "\n")
        for r in kept:
            fh.write("\t".join(str(r.get(c, "")) for c in pcols) + "\n")

    print("fragments to replace: %d" % len(rows))
    for r in rows:
        print("  %-8s %-14s %-12s %s %s -> %s %s"
              % (r["gene_id"], r["part"], r["variant"], r["old_enzyme"], r["old_bp"],
                 r["new_enzyme"], r["new_bp"]))
    print("\nprimer pairs to replace: %d (fwd changed %d, rev changed %d)"
          % (len(kept), sum(r["fwd_changed"] == "yes" for r in kept),
             sum(r["rev_changed"] == "yes" for r in kept)))
    print("\nwrote REPLACEMENT_ORDER.fasta, REPLACEMENT_ORDER.tsv, REPLACEMENT_PRIMERS.tsv")


if __name__ == "__main__":
    main()
