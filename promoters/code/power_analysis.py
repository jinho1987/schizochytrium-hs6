"""How many independent clones per construct does the promoter screen need?

Exact power of a two-sided two-sample t-test (equal group sizes) on log-ratio
values, from the non-central t distribution -- no simulation. The one number the
answer depends on is s, the between-clone standard deviation of ln(reporter
ratio) for the SAME construct. It is not known for this host; the Stage 0 pilot
(12 clones of one construct) measures it. Until then the table brackets it.

Also prints the smallest Spearman rho that is distinguishable from zero for 12
promoters, because Stage 1 asks whether predicted (RNA-seq) rank matches
measured rank across 12 constructs and that test is weak.

Run:  python3 power_analysis.py          (needs numpy and scipy)
Writes ../validation/power_table.tsv
"""
import csv
import sys
from pathlib import Path

import numpy as np
from scipy import stats

OUT = Path(__file__).resolve().parent.parent / "validation" / "power_table.tsv"
S_VALUES = [0.2, 0.3, 0.5, 0.7]          # SD of ln(ratio) between clones
FOLD = [1.5, 2.0, 3.0]                   # smallest difference worth detecting
ALPHAS = {"alpha 0.05": 0.05,
          "alpha 0.05/11 (each of 11 promoters vs the benchmark)": 0.05 / 11}
POWER = 0.80


def power(n, delta, s, alpha):
    df = 2 * n - 2
    ncp = delta / (s * np.sqrt(2.0 / n))
    tc = stats.t.ppf(1 - alpha / 2, df)
    p = 1 - stats.nct.cdf(tc, df, ncp) + stats.nct.cdf(-tc, df, ncp)
    if np.isnan(p):
        # scipy's non-central t returns NaN for a large noncentrality parameter.
        # That happens only when the effect dwarfs the noise, where power is ~1;
        # returning NaN would make min_n walk past the real answer in silence.
        return 1.0 if ncp > tc else float("nan")
    return p


def min_n(delta, s, alpha, target=POWER, nmax=500):
    for n in range(2, nmax + 1):
        if power(n, delta, s, alpha) >= target:
            return n
    return None


def spearman_critical(n=12, alpha=0.05, draws=400_000, seed=1):
    """Two-sided critical |rho| for n items under independence (permutation)."""
    rng = np.random.default_rng(seed)
    x = np.arange(n)
    rho = np.empty(draws)
    for i in range(draws):
        y = rng.permutation(n)
        rho[i] = np.corrcoef(x, y)[0, 1]       # ranks 0..n-1 -> Spearman
    return float(np.quantile(np.abs(rho), 1 - alpha))


rows = []
for label, a in ALPHAS.items():
    for f in FOLD:
        for s in S_VALUES:
            rows.append({"test": label, "fold_difference": f, "sd_ln_ratio_between_clones": s,
                         "clones_per_construct_for_80pct_power": min_n(np.log(f), s, a)})

OUT.parent.mkdir(exist_ok=True)
with open(OUT, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t")
    w.writeheader()
    w.writerows(rows)

print("clones per construct for 80% power (two-sided t-test, equal groups)\n")
for label in ALPHAS:
    print(label)
    print("  fold diff | " + " | ".join("s=%.1f" % s for s in S_VALUES))
    for f in FOLD:
        cells = [str(r["clones_per_construct_for_80pct_power"]) for r in rows
                 if r["test"] == label and r["fold_difference"] == f]
        print("  %-9s | %s" % ("%gx" % f, " | ".join("%5s" % c for c in cells)))
    print()
print("Spearman |rho| needed for p<0.05 with 12 promoters: %.2f (permutation)"
      % spearman_critical())
print("wrote", OUT)
