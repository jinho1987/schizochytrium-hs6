"""Shared oligo and type IIS primitives.

Single source for the enzyme cut geometry, the nearest-neighbour Tm and the
primer picker, so make_order_sheet.py and the anchor order sheet cannot drift
apart on any of them. verify_overhangs.py deliberately keeps its OWN copy of the
cut table and simulates the digestion, so that the check is independent of the
code being checked -- do not make it import this module.
"""
import re
from math import log

ENZ = {  # name: recognition site
    "BsaI":  "GGTCTC",
    "BsmBI": "CGTCTC",
    "BbsI":  "GAAGAC",
    "SapI":  "GCTCTTC",
}
# Where each enzyme cuts, as (top strand, bottom strand) offsets from the 3' end of
# its recognition site. The top offset is the number of spacer bases between site
# and overhang; the difference is the overhang length. verify_overhangs.py holds an
# independent copy of this table and simulates the digestion.
CUT = {"BsaI": (1, 5), "BsmBI": (1, 5), "BbsI": (2, 6), "SapI": (1, 4)}
PREF = ["BsaI", "BsmBI", "BbsI", "SapI"]                   # order of preference
USABLE = [e for e in PREF if CUT[e][1] - CUT[e][0] == 4]   # can carry a 4-nt fusion site
BUFFER = "GC"          # 5' buffer so the enzyme has room to sit
SPACER_BASE = "A"      # filler base between recognition site and overhang
TSS_GUARD = 100        # a site this close to the TSS is flagged, not mutated
TM_TARGET, TM_LO, TM_HI = 62.0, 58.0, 66.0
PRIMER_MIN, PRIMER_MAX = 18, 45

COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


def spacer_for(enzyme):
    """The filler bases between recognition site and overhang that make `enzyme`
    cut so that the overhang is exactly a 4-nt MoClo fusion site."""
    top, bottom = CUT[enzyme]
    if bottom - top != 4:
        raise ValueError("%s leaves a %d-nt overhang, so it cannot carry a 4-nt "
                         "MoClo fusion site" % (enzyme, bottom - top))
    return SPACER_BASE * top


# ---- nearest-neighbour Tm (SantaLucia & Hicks 2004 unified parameters) ----
NN = {
    "AA": (-7.6, -21.3), "TT": (-7.6, -21.3),
    "AT": (-7.2, -20.4), "TA": (-7.2, -21.3),
    "CA": (-8.5, -22.7), "TG": (-8.5, -22.7),
    "GT": (-8.4, -22.4), "AC": (-8.4, -22.4),
    "CT": (-7.8, -21.0), "AG": (-7.8, -21.0),
    "GA": (-8.2, -22.2), "TC": (-8.2, -22.2),
    "CG": (-10.6, -27.2),
    "GC": (-9.8, -24.4),
    "GG": (-8.0, -19.9), "CC": (-8.0, -19.9),
}
INIT = {"G": (0.1, -2.8), "C": (0.1, -2.8), "A": (2.3, 4.1), "T": (2.3, 4.1)}
R = 1.9872


def tm(s, na=0.05, ct=0.25e-6):
    s = s.upper()
    if len(s) < 8 or any(c not in "ACGT" for c in s):
        return float("nan")
    dh, ds = 0.0, 0.0
    for a, b in INIT[s[0]], INIT[s[-1]]:
        dh += a
        ds += b
    for i in range(len(s) - 1):
        a, b = NN[s[i:i + 2]]
        dh += a
        ds += b
    ds += 0.368 * (len(s) - 1) * log(na)          # salt correction
    return dh * 1000 / (ds + R * log(ct / 4)) - 273.15


def gc(s):
    return (s.count("G") + s.count("C")) / len(s) if s else float("nan")


def longest_run(s):
    return max((len(m.group(0)) for m in re.finditer(r"(.)\1*", s)), default=0)


def sites(s, rec):
    """Every occurrence of the recognition site on either strand."""
    out = []
    for pat, strand in ((rec, "+"), (rc(rec), "-")):
        out += [(m.start(), strand) for m in re.finditer("(?=%s)" % pat, s)]
    return sorted(out)



def pick_primer(template, want_rev=False):
    """Pick the annealing stretch whose Tm sits closest to TM_TARGET.

    The 5' end is fixed by the part boundary, so only the length can vary -- a
    real designer would slide the start, which we cannot do here. Runs and GC
    are therefore penalised, not rejected: on a G-rich boundary every length is
    awkward, and the least-bad primer is more useful than a fallback.
    """
    best = None
    for n in range(PRIMER_MIN, PRIMER_MAX + 1):
        if n > len(template):
            break
        a = rc(template[-n:]) if want_rev else template[:n]
        t, g, run = tm(a), gc(a), longest_run(a)
        score = (abs(t - TM_TARGET)
                 + 2.0 * max(0, run - 5)
                 + 20.0 * max(0.0, 0.30 - g, g - 0.70)
                 + (0 if a[-1] in "GC" else 0.5))
        if best is None or score < best[0]:
            best = (score, a, t, g, run)
    return best[1:]
