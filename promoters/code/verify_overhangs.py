"""Check what a type IIS fragment will actually give you once it is cut.

Counting recognition sites is not enough. Each enzyme cuts a fixed distance away
from its site, and that distance decides which four bases end up as the
overhang. This simulates the digestion of each synthesis fragment and compares
the overhangs it would produce with the ones the part is supposed to carry.

Cut geometry, as (top-strand offset, bottom-strand offset) counted from the 3'
end of the recognition site:

    BsaI   GGTCTC   (1/5)  -> 4-nt overhang, 1 nt between site and overhang
    BsmBI  CGTCTC   (1/5)  -> 4-nt overhang, 1 nt between site and overhang
    BbsI   GAAGAC   (2/6)  -> 4-nt overhang, 2 nt between site and overhang
    SapI   GCTCTTC  (1/4)  -> 3-nt overhang, 1 nt between site and overhang

A generator that uses one spacer and one overhang length for every enzyme gets
BsaI and BsmBI right and BbsI and SapI wrong: BbsI then yields GAGN instead of
GGAG, and SapI cannot make a 4-nt overhang at all.

Usage:  python3 verify_overhangs.py FRAGMENTS.fasta [MORE.fasta ...]
FASTA headers are  gene|part|...|ENZYME_synthesis_NNNbp  where part is one of
promoter, promoter_5UTR, leader. Exit status is 1 if any fragment is wrong.
"""
import sys

ENZYMES = {
    "BsaI": ("GGTCTC", 1, 5),
    "BsmBI": ("CGTCTC", 1, 5),
    "BbsI": ("GAAGAC", 2, 6),
    "SapI": ("GCTCTTC", 1, 4),
}
# MoClo / plant common syntax (Patron et al. 2015): fusion sites per part type
OVERHANG = {"promoter": ("GGAG", "TACT"),
            "promoter_5UTR": ("GGAG", "AATG"),
            "leader": ("TACT", "AATG")}

_COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(_COMP)[::-1]


def left_overhang(frag, enzyme):
    """5' overhang produced at the left end, read on the top strand (None if no site)."""
    site, top, bot = ENZYMES[enzyme]
    i = frag.find(site)
    if i < 0:
        return None
    end = i + len(site)
    return frag[end + top:end + bot]


def check_fragment(frag, enzyme, part):
    """Return (left, right, ok). `right` is the overhang as it appears on the
    top strand, so it can be compared directly with the part's right fusion site."""
    want_l, want_r = OVERHANG[part]
    left = left_overhang(frag, enzyme)
    right_rc = left_overhang(rc(frag), enzyme)
    right = rc(right_rc) if right_rc is not None else None
    return left, right, (left == want_l and right == want_r)


def read_fasta(path):
    out, head = [], None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            head = [line[1:], []]
            out.append(head)
        elif head:
            head[1].append(line)
    return [(h, "".join(s).upper()) for h, s in out]


def enzyme_of(header):
    hits = [e for e in ENZYMES if e in header]
    return hits[0] if hits else None


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    wrong = total = 0
    for path in sys.argv[1:]:
        print("##", path)
        for header, seq in read_fasta(path):
            f = header.split("|")
            gene, part, enz = f[0], f[1], enzyme_of(header)
            if enz is None or part not in OVERHANG:
                print("  skipped (cannot read enzyme or part type):", header[:70])
                continue
            left, right, ok = check_fragment(seq, enz, part)
            total += 1
            wrong += not ok
            wl, wr = OVERHANG[part]
            print("  %-8s %-14s %-6s left %-5s (want %s)  right %-5s (want %s)  %s"
                  % (gene, part, enz, left, wl, right, wr, "ok" if ok else "WRONG"))
    print("\n%d of %d fragments give the wrong overhang" % (wrong, total))
    sys.exit(1 if wrong else 0)
