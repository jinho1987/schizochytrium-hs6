# Harvest recovery and carbon balance — analysis note

29 Nov 2026. All numbers derived from the source workbooks in `Data.zip`; nothing
new was measured. Companion CSVs in this folder are Prism-ready.

---

## 1. Centrifugal recovery fails above a threshold lipid content

**Source:** `230912_ferm_4_HS6.xlsx`, sheet `Growth+Biomass`. 90 g/L glucose,
pH uncontrolled, WT (#4) and HS6 side by side, **both harvested at 20 mL** —
so unlike the WT-vs-HS6 batch run, this comparison is method-matched.

Recovery is the authors' own supernatant-turbidity measure,
`(OD0 − OD_supernatant)/OD0 × 100`, i.e. the fraction of cells cleared from
suspension. It is independent of gravimetry.

| Strain | t (h) | Lipid (% DCW) | Recovery, pH 7 | Recovery, pH 12 |
|---|---|---|---|---|
| WT | 12 | 4.0 | 99.3% | 99.6% |
| WT | 24 | 13.3 | 99.9% | 100.0% |
| WT | 36 | 18.4 | 98.9% | 100.0% |
| WT | 48 | 32.6 | 98.0% | 99.8% |
| HS6 | 12 | 7.2 | 99.5% | 99.8% |
| HS6 | 24 | 24.3 | 99.7% | 100.0% |
| HS6 | 36 | **57.4** | **50.7%** | 99.2% |
| HS6 | 48 | **64.5** | **47.2%** | 99.6% |

Both strains sit on one curve. Recovery holds near 99% up to ~33% lipid, then
collapses to ~50% above ~57%. WT never crosses the threshold; HS6 does, between
24 and 36 h. Alkaline flocculation restores >99% in every case.

This is not a handling artifact: it is reproduced at two time points, in two
independent replicates each, by a method that never weighs a pellet.

## 2. Why — cell density approaches the medium

Two-compartment estimate, `ρ_cell = 1/(f/ρ_lipid + (1−f)/ρ_nonlipid)` with
ρ_lipid 0.92, ρ_nonlipid 1.30, ρ_medium 1.02 g/cm³ (GYP + 20 g/L sea salt,
glucose depleted). Sedimentation velocity scales with ρ_cell − ρ_medium.

| Lipid (% DCW) | ρ_cell | Δρ | Relative v_sed |
|---|---|---|---|
| 5 | 1.274 | 0.254 | 1.00 |
| 20 | 1.201 | 0.181 | 0.71 |
| 33 | 1.144 | 0.124 | 0.49 |
| 45 | 1.096 | 0.076 | 0.30 |
| 57 | 1.052 | 0.032 | **0.13** |
| 65 | 1.025 | 0.005 | **0.02** |
| 74 | 0.996 | −0.024 | cells cream |
| 80 | 0.977 | −0.043 | cells cream |

The predicted collapse zone (0.49 → 0.13 of reference settling velocity between
33% and 57% lipid) coincides with the observed one. Above ~70% lipid the model
puts cells below medium density, so they float rather than pellet — which is
consistent with the erratic late-stage pH-7 values in the fed-batch run
(see §3) rather than with progressive biomass loss.

**Consequence:** the better the strain gets at accumulating lipid, the worse it
is to harvest by centrifugation. That is a process-design result, and it is the
reason the alkaline flocculation step is load-bearing rather than a secondary
trait.

## 3. Carbon balance — brackets the DCW basis, does not settle it

**Source:** `240219_Fed_ferm_HS6.xlsx`. Glucose consumed over the run =
(57.514 − 0.127) + (35.594 − 0.306) + (37.601 − 4.340) = **125.9 g/L**.

Carbon in: 125.9 × 0.400 = 50.4 g C/L from glucose, plus 20 g/L yeast
extract + peptone at ~0.45 g C/g = 9.0 g C/L. **Total 59.4 g C/L.**

Biomass carbon fraction taken as f×0.770 + (1−f)×0.460.

| Basis (88 h) | DCW g/L | Lipid % | Y(X/S) | g C/L in biomass | % of C in | % unaccounted |
|---|---|---|---|---|---|---|
| pH 7, centrifugation | 31.97 | 74.3 | 0.254 | 22.1 | 37.2% | 59.9% |
| pH 12, flocculation | 49.45 | 66.0 | **0.393** | 32.9 | 55.3% | 41.7% |

The pH-12 basis reproduces the ~0.4 g/g figure expected for this organism. Its
carbon retention of 55.3% sits close to, but below, the ~60% ceiling implied by
the thermodynamic maximum for a cell of this composition — so it is high but
**not** thermodynamically forbidden. The pH-7 basis implies ~60% of all input
carbon left as CO₂, which is high for an oleaginous fermentation.

**Correction to an earlier claim of mine:** I previously said Y(X/S) = 0.393
exceeded the thermodynamic ceiling. That comparison was against a
*glucose-only* ceiling of 0.365, and it is not valid — yeast extract and peptone
supply ~15% of the input carbon, so a glucose-referenced yield can legitimately
exceed a glucose-only ceiling. On a total-carbon basis there is no violation.
The pH-12 figure is plausible; it is simply unverified.

### Salt carry-over, from the authors' own ICP-OES

Section 3.6 reports dissolved Mg falling from ~525–610 mg/kg to ~2 mg/kg at
pH 12 (99.7% removal), i.e. ΔMg ≈ 0.55 g/L. As brucite that is
0.55 × 58.32/24.31 = **1.32 g/L of Mg(OH)₂** in the pellet — **2.7% of the
pH-12 DCW**. Correcting for it gives DCW 48.1 g/L and Y(X/S) 0.382.

So brucite alone is a minor correction, not the explanation for the gap between
the two bases. Ca and P also decline (Fig. 8e) but are not quantified in the
text, so total inorganic carry-over is likely somewhat higher than 2.7%.

## 4. What this means for the manuscript

**Robust now, no new experiments:**
- Recovery collapses above a threshold lipid content, in both strains, on one curve.
- A density argument predicts the threshold from lipid content alone.
- Flocculation recovers >99% regardless of lipid content.
- All biomass-derived quantities are basis-dependent; the two bases differ by up to 4×.

**Still required:**
- **Ash content** of both pellet types. This is the one measurement that converts
  the above from a bracketed range into a number. Brucite accounts for only 2.7%,
  so ash will also capture Ca/P and any medium salt occlusion.
- Quantify Ca and P removal, to complete the inorganic mass balance.
- CHN of the biomass would replace the assumed carbon fractions; without it the
  balance carries roughly ±3 percentage points of composition uncertainty.

**Figure suggestion (new panel for CEJ):** recovery (%) against lipid content
(% DCW), both strains, both pH values, with the predicted relative settling
velocity on a secondary axis. That single panel carries the mechanism, the
control and the process consequence.

## Files

| File | Contents |
|---|---|
| `recovery_vs_lipid.csv` | strain, time, lipid %, recovery at pH 7 and pH 12 |
| `cell_density_model.csv` | lipid % → ρ_cell, Δρ, relative settling velocity (0–80%) |
| `carbon_balance.csv` | both bases, with yields, biomass carbon and closure |
