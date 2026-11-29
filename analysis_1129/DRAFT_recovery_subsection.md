# Draft text — harvest recovery (revised 29 Nov, after reading the live file)

## Why this was rewritten

The first version of this draft duplicated the manuscript. Reading
`HS6_manuscript_29 Nov 2026.docx` showed that §3.6 (p139–p140) and the
Discussion (p183) already contain:

- the recovery failure at culture pH, with the full pH titration
  (47.25% at pH 7 → 98.9% at pH 11 → 99.62% at pH 12)
- biomass, lipid and DHA rising with pH, and FA composition unchanged
- the ICP-OES magnesium result and the brucite mechanism, with zeta potential
- the qualitative statement that "lipid-rich cells are expected to have a lower
  buoyant density"
- the conclusion that "biomass determinations of lipid-rich cultures should
  state how cells were recovered"

So the recovery *phenomenon* is already published-ready. What is **not** in the
manuscript is below. All of it comes from `230912_ferm_4_HS6.xlsx`, a run the
manuscript does not currently use.

---

## A. New subsection, to sit BEFORE the existing flocculation section

Existing 3.6 becomes 3.7, 3.7 becomes 3.8, and so on.

**3.6. Loss of centrifugal recovery tracks lipid content and not strain identity**

The incomplete sedimentation described above was examined in a separate 5-L
cultivation of both strains (90 g/L initial glucose, pH uncontrolled), in which
20-mL aliquots were withdrawn at 12, 24, 36 and 48 h and centrifuged either
without adjustment or after adjustment to pH 12. Recovery of the parental strain
was essentially complete throughout, falling only from 99.3% to 98.0% between 12
and 48 h at culture pH. HS6 behaved identically for the first 24 h (99.5% and
99.7% at 12 and 24 h) but then fell abruptly to 50.7% at 36 h and 47.2% at 48 h,
while adjustment to pH 12 restored recovery to 99.2% and 99.6% at the same time
points (Fig. 8a; n = 2 independent aliquots per condition).

The transition coincided with lipid accumulation rather than with genotype. When
recovery was plotted against the lipid content of the recovered biomass, both
strains fell on a single relationship: recovery remained above 98% up to 32.6%
lipid and dropped below 51% at 57.4% lipid (Fig. 8b). The parental strain
reached only 32.6% lipid under these conditions and therefore never crossed the
transition, whereas HS6 passed through it between 24 and 36 h. [The transition
lies between 33% and 57% of dry weight when lipid is referred to the pH-7
pellet and between 19% and 38% when referred to the pH-12 pellet; the two lipid
series differ systematically and should be reconciled before submission.]

This is quantitatively consistent with the buoyant density of the cells.
Treating the cell as a mixture of neutral lipid (0.92 g/cm³) and non-lipid
cell material (1.30 g/cm³) suspended in medium of 1.02 g/cm³, the density
difference driving sedimentation falls from 0.124 g/cm³ at 33% lipid to
0.032 g/cm³ at 57% and 0.005 g/cm³ at 65%, a 25-fold reduction in sedimentation
velocity across the observed transition (Fig. 8c). Above approximately 70%
lipid the calculated cell density falls below that of the medium, so cells are
predicted to cream rather than sediment. The trait selected for in this study
therefore degrades centrifugal harvesting directly, and does so more severely
the better the strain performs.

*(286 words)*

## B. Tracked replacement in the Discussion, p183

Replace the opening clause, which is currently qualitative:

> ~~Lipid-rich cells are expected to have a lower buoyant density, and in broth
> at the culture pH a large fraction of the HS6 biomass did not pellet at
> 4,200–4,500 × g~~

with:

> Lipid-rich cells have a lower buoyant density, and the effect is large enough
> to account for the observation quantitatively: at the lipid contents reached
> by HS6 after 36 h the calculated density difference between cell and medium
> falls to 0.03 g/cm³ or less, against 0.12 g/cm³ at the lipid content the
> parental strain attains, so that sedimentation velocity is reduced by more
> than an order of magnitude at constant cell size. Accordingly, in broth at
> the culture pH a large fraction of the HS6 biomass did not pellet at
> 4,200–4,500 × g

*(89 words added)*

## C. Carbon balance — short addition where yields are discussed

> Because the two harvest routes give different biomass concentrations, the
> derived yields differ accordingly: over the fed-batch run, 125.9 g/L of
> glucose was consumed and the apparent biomass yield was 0.254 g/g on a
> centrifuged basis against 0.393 g/g after alkaline flocculation. Referred to
> total carbon supplied (50.4 g C/L from glucose and approximately 9 g C/L from
> yeast extract and peptone), these correspond to 37% and 55% of input carbon
> recovered in biomass. The co-precipitated magnesium accounts for only part of
> the difference: the measured removal of about 0.55 g/L dissolved Mg
> corresponds to 1.32 g/L of Mg(OH)₂, or 2.7% of the biomass recovered at
> pH 12. The two bases therefore bracket the true value, and ash-free dry
> weight is required to resolve it.

*(118 words)*

## D. Figure panels to add to Fig. 8

Insert as new leading panels; current **a–e** become **d–h**. Keeps the figure
count unchanged.

> **a** Recovery of WT and HS6 at culture pH and at pH 12, against cultivation
> time, in a 5-L cultivation with 90 g/L initial glucose and no pH control;
> recovery was calculated as (OD₀ − OD_supernatant)/OD₀ × 100. **b** The same
> recovery values against the lipid content of the recovered biomass; the shaded
> band marks the interval over which recovery falls. **c** Density difference
> between cell and medium and the corresponding relative sedimentation velocity,
> calculated for a two-compartment cell of neutral lipid (0.92 g/cm³) and
> non-lipid material (1.30 g/cm³) in medium of 1.02 g/cm³; the dashed line marks
> neutral buoyancy. Values in **a** and **b** are means ± standard deviations of
> n = 2 independent aliquots per condition.

## E. Methods addition, to 2.8

> Recovery was calculated as (OD₀ − OD_i)/OD₀ × 100, where OD₀ is the OD₆₀₀ of
> the culture before treatment and OD_i that of the supernatant after
> centrifugation. Cell density was estimated as
> ρ_cell = [f/ρ_lipid + (1 − f)/ρ_non-lipid]⁻¹, where f is the lipid fraction of
> dry weight, ρ_lipid = 0.92 g/cm³ and ρ_non-lipid = 1.30 g/cm³ [add reference];
> medium density was taken as 1.02 g/cm³ [measure or cite]. Sedimentation
> velocity was assumed proportional to ρ_cell − ρ_medium at constant cell size.

---

## Net effect on length

Adds about 493 words of body text, plus legend and methods. Two existing
passages become redundant and can be cut, recovering roughly 150 words: the
statement in §3.5 that HS6 biomass "seemingly declined" after glucose
exhaustion (it did not — recovery failed), and the matching speculation in the
Discussion.

## Still open before submission

1. Confirm the centrifugation g-force for the 230912 run; the text gives
   4,200–4,500 × g in different places.
2. Reconcile the pH-7 and pH-12 lipid series. They differ systematically and the
   pH-12 series has a mean CV of 30% against 13% for pH-7. This fixes where the
   transition sits in panel b.
3. Measure or cite medium density at 20 g/L sea salt.
4. Ash content of both pellet types, which the yields depend on separately.
5. §3.6 currently rests on a single broth sample `[n = X]`; the 230912 run adds
   a second, independent observation of the same effect and should be cited as
   such.
