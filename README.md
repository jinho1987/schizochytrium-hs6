# Schizochytrium sp. HS6 — manuscript working repository

Working repository for the HS6 manuscript: a non-recombinant *Schizochytrium*
mutant obtained by a single round of EMS mutagenesis with fluridone enrichment,
characterised across four cultivation scales and at the genome and
transcriptome level.

**This repository is public, and pre-publication.** The manuscript describing
this work is in preparation and has not been peer reviewed. The genome assembly
has not yet been deposited, so coordinates here refer to an assembly without an
accession. Everything is provisional — several values depend on an unresolved
dry-weight basis (see *Known issues* below) and will change before submission.
Please do not cite these numbers as final, and contact the authors if you want
to use or build on them.

## Endogenous promoter candidates

→ **[Promoter candidates for HS6 and strain #4](promoters/)**

Promoters for driving expression in both strains, derived from the six RNA-seq
libraries and anchored on transcript start sites estimated from coverage: 56 key
genes, sequences in three length tiers plus neighbour-aware trimmed and
promoter+5'UTR variants, a proposed 12-promoter first cloning round with an
[order sheet](promoters/ORDER_SHEET_round1.md), a staged
[validation protocol](promoters/VALIDATION_PROTOCOL.md), and a
[Korean translation](promoters/ko/). These are predictions; none has been tested
in cells.

## The page

`index.html` is a self-contained summary of what the data supports — process
performance, the harvest-recovery finding, the carbon balance, the variant set
with validation primers, and the transcriptome with a claim-check table. It
needs no build step; open it directly or serve it with GitHub Pages.

## What is here

| Path | Contents |
|---|---|
| `index.html` | the project page |
| `analysis_1129/HS6_DEG_qPCR_selection.xlsx` | colour-coded DEG workbook for RT-qPCR target selection, 7 sheets |
| `analysis_1129/HS6_variant_validation_primers.tsv` | Sanger primers for all 10 high-confidence variants, specificity-checked |
| `analysis_1129/NOTE_recovery_and_carbon_balance.md` | derivation of the recovery curve and carbon balance |
| `analysis_1129/recovery_vs_lipid.csv` | recovery against lipid content, both strains, both pH values |
| `analysis_1129/cell_density_model.csv` | lipid fraction → cell density, Δρ, relative settling velocity |
| `analysis_1129/carbon_balance.csv` | fed-batch carbon balance on both harvest bases |
| `analysis_1129/DRAFT_recovery_subsection.md` | manuscript text drafted from the above |
| `analysis_1129/HS6_figures_for_Prism.xlsx` | every figure panel collated for GraphPad Prism, 30 sheets, all values validated against the manuscript |
| [`promoters/`](promoters/) | endogenous promoter candidates for HS6 and #4 — see the section above, or [`promoters/README.md`](promoters/README.md) |

## What is deliberately not here

- **The genome assembly, annotation and raw reads.** Too large for git, and the
  assembly belongs in an NCBI deposit rather than a repository. They live on
  `I:\1. Manuscript\2. HS6\omics_260720\` and `omics_260720_raw\`.
- **The manuscript itself**, which is tracked in Word on `I:`.

## Provenance

Everything on the page traces to a source file. Genome and expression values
come from `omics_260720/`; recovery, carbon balance and primer design from
`analysis_1129/`; cultivation data from the three fermentation workbooks inside
`Dr. 박재현_논문 작업.zip`.

**Two workbooks must not be used for HS6.** `All_DEGs_v6.1_master_summary.xlsx`
and `DEG_results_for_collaborators.xlsx` (both in Downloads) describe a
different experiment — their sheets are `day1.5`, `day2.5`, `mut4-9`,
`baseline`, not HS6 vs #4 at 20/44/68 h.

## Known issues in the current analysis

- Dry cell weight is basis-dependent: centrifugation at culture pH recovers
  23–81% of what alkaline flocculation recovers, so every titer, yield and
  productivity is provisional until ash-free dry weight is measured.
- The 5-L fermentations are single runs with technical duplicates.
- DHA titers are estimates (DCW × lipid% × DHA fraction), not absolute
  quantification.
- RNA-seq has n = 1 per strain per time point, and gene assignment was only
  10.4–17.7% of reads because the annotation is CDS-only.
- Variants were called with `--ploidy 1` against HS6 as reference, with the
  parent supplied as short reads.
