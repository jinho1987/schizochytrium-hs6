# Methods §2.10–2.12, genome and transcriptome

Drafted 1 Dec 2026. Every number below was verified against a source file; the
source is named in the audit table at the end. Items I could not verify are
marked `[...]`.

---

## 2.10. Genome sequencing, assembly, and annotation

High-molecular-weight genomic DNA was extracted from HS6 `[extraction kit]` and
sequenced by Theragen Bio (Seoul, Republic of Korea; project TBD230999_18520,
September 2023). Long-read libraries were prepared with the SMRTbell Express
Template Prep Kit 2.0 and sequenced on a PacBio SMRT platform in HiFi mode,
yielding 399,943 HiFi reads (≥ Q20) totalling 2.60 Gb with a mean read length of
7,082 bp, corresponding to approximately 42-fold coverage of the final assembly.
A paired-end Illumina library was prepared from the same DNA with the TruSeq
Nano DNA Sample Prep Kit and sequenced to 36,524,854 reads (5.52 Gb, 92.9% of
bases ≥ Q30).

Long reads were assembled with hifiasm [38], Flye [39], MaSuRCA [40] and
NextDenovo [41]; each assembly was polished with NextPolish2 [42], and the final
assembly was selected on contiguity and completeness `[state which assembler was
selected]`. The selected assembly comprises 34 scaffolds spanning 61,634,212 bp
with 45.1% GC content, an N50 of 2.08 Mb and no ambiguous bases. Protein-coding
genes were predicted with BRAKER2/AUGUSTUS [43], giving 16,088 genes in a
CDS-only annotation without untranslated regions. Assembly completeness was
assessed with BUSCO v5.7.0 [44] against the eukaryota_odb10 lineage
(255 markers): 226 complete (88.6%), 7 fragmented and 22 missing, i.e. 91.4%
complete or fragmented.

> **Resolved 1 Dec 2026.** The 96.1% stramenopiles_odb12 figure was dropped from
> the manuscript and the project page. The SKKU analysis deck
> (`SKKU 분석_25.09/kribb.pptx`) records BUSCO 5.7.0 against eukaryota_odb10
> (n = 255) at every pipeline stage and contains no stramenopiles run. The
> figure has no source.

The parental strain #4 was characterised by Illumina short-read whole-genome
resequencing (BioTo, Republic of Korea, March 2024; NovaSeq platform, TruSeq
Nano DNA) rather than by independent assembly, giving 49,508,542 reads of mean
length 151 bp (7.48 Gb, 121.5-fold coverage). All parent-to-mutant comparisons
were therefore made against the HS6 assembly as reference.

---

## 2.11. Ploidy, variant and structural-variant analysis

**Ploidy and genome size.** Genome size and heterozygosity were estimated from
the HS6 HiFi reads independently of the assembly. Canonical 21-mers were counted
with KMC (`-k21 -ci1 -cs100000`) and the resulting frequency histogram was
fitted with GenomeScope2 under a diploid model (`-k 21 -p 2`). The fit gave a
haploid genome length of 62.81–62.84 Mb, within 2% of the assembly, with
99.95% homozygous and 0.043–0.050% heterozygous *k*-mer content and a read error
rate of 0.13%. Because the genome is effectively homozygous, a haploid model was
used for variant calling.

**Variant calling.** Two complementary analyses were performed. First, parental
reads were used to construct a consensus genome against the HS6 reference with
bcftools, which was then compared feature by feature against the HS6 assembly
using a custom parser of the BRAKER2 annotation, under permissive and strict
filtering stringencies. This scan reports per-gene counts of differing positions
in coding sequences, introns and intergenic regions together with the implied
amino acid consequences, but does not retain per-variant coordinates.

Second, an independent variant-calling pipeline was run for corroboration.
Parental reads were quality-trimmed with Trimmomatic v0.39 `[confirm settings]`,
aligned to the HS6 assembly with BWA-MEM [45], duplicate-marked with sambamba
[46], and variants were called with bcftools mpileup and call [47] using a
haploid model (`--ploidy 1`) with base and mapping quality thresholds of 20.
Raw calls were filtered in Python for allele fraction ≥ 0.85, mapping quality
≥ 40 and QUAL ≥ 30, and any call within 200 bp of another call was excluded as
a proxy for misalignment in repetitive or paralogous regions. Retained variants
were annotated against gene and coding-sequence coordinates and examined for the
G:C→A:T transition signature characteristic of EMS, in the ancestral (parental)
to derived (HS6) direction. Protein domains of mutation-bearing genes were
assigned with InterProScan [48].

**Structural variants.** Candidate structural variants were called from the same
alignments with Delly `[version and reference]` and intersected with the
BRAKER2 gene and CDS coordinates. `[State the second detection method, since
the Results report that no structural variant was supported by more than one
method.]`

**RNA secondary structure.** The effect of the intronic g14345 variant on
pre-mRNA folding was assessed by folding the ancestral and derived pre-mRNA
sequences with RNAfold `[ViennaRNA version and reference]` under default
parameters and comparing minimum free energies and predicted structures.

---

## 2.12. RNA sequencing and differential expression analysis

*(unchanged from the current draft except where marked)*

WT and HS6 cultures were sampled at 20, 44 and 68 h of fermentation under batch
cultivation (Section 2.4), giving six libraries, one per strain and time point.
Libraries were prepared with the Lexogen CORALL RNA-Seq V2 kit and sequenced on
an Illumina NextSeq 2000 in paired-end 150-bp mode `[RNA extraction method and
RNA integrity values]`. Reads were trimmed with fastp [49] using
`--detect_adapter_for_pe` and `--trim_poly_g`, the latter because the two-colour
chemistry of the NextSeq 2000 reports dark cycles as high-confidence G calls;
97.1–97.5% of reads were retained per sample.

Trimmed reads were aligned to the HS6 assembly with HISAT2 [50] using splice
sites and exons extracted from the annotation, and alignments were sorted and
indexed with SAMtools [51]. Library strandedness was determined empirically with
RSeQC `infer_experiment.py` [52] and confirmed as forward-stranded, and reads
were assigned to genes with featureCounts [53] using `-s 1 -t exon -g gene_id`
with paired-end counting. Overall alignment rates were 51–58% and
gene-assignment rates 10.4–17.7% across the six libraries. These rates reflect a
draft, scaffold-level assembly with a CDS-only annotation and genuine paralogous
content rather than contamination: alignment of unmapped reads against
*Schizochytrium* 18S rRNA matched only 0.22%, DIAMOND blastx of 2,000 unmapped
reads against SwissProt returned hits for 1.8%, and a minimap2 self-alignment
indicated 0.7% high-identity duplicated sequence. Because the rates were
consistent across libraries, they affect the magnitude of expression estimates
rather than the comparison between strains.

Differential expression was analysed with DESeq2 [54] using the design
`~ time + genotype`, so that the genotype effect is reported adjusted for
fermentation time. Genes with fewer than 10 summed counts were removed,
retaining 13,529 of 16,088 genes; the remaining 3,410 are untested rather than
unchanged. Genes were considered differentially expressed at a Benjamini–Hochberg
adjusted *P* < 0.05 [55], and results were cross-checked with NOISeq [56].
Because the design contained a single library per strain and time point, per-gene
dispersion was estimated by pooling information across genes rather than from
repeated measurement of the same condition. To compensate, a descriptive
per-time-point log2 fold change was computed from normalised counts and genes
were flagged as consistent only when the direction of change agreed at all three
time points; genes highlighted in the Results are restricted to this consistent
set. An exploratory genotype × time interaction was fitted with time as a
continuous covariate, since a fully categorical interaction model is saturated at
six samples. The transcriptome analysis is accordingly reported as exploratory
and hypothesis-generating. Principal component analysis was performed on
variance-stabilising-transformed counts (DESeq2 `vst`, `blind = FALSE`) using the
500 most variable genes.

Protein annotations were assigned by DIAMOND blastp against SwissProt [57]
(E-value ≤ 1 × 10⁻⁵, best hit retained), which matched 6,999 of 16,088 genes
(43.5%); Gene Ontology and KEGG cross-references were retrieved for best-hit
accessions from UniProt. Gene Ontology enrichment was tested with
clusterProfiler [58] using a custom TERM2GENE mapping built from these
annotations, run separately for genes significantly up- and down-regulated in
HS6 with Benjamini–Hochberg correction. Because *Schizochytrium* has no
organism-specific KEGG code, pathway mapping was performed through KEGG Orthology
identifiers and rendered on species-independent reference pathways with pathview
[59]. A small number of enriched terms relating to photosynthesis and chloroplast
components arise from distant homology only, as *Schizochytrium* is not
photosynthetic, and are not interpreted literally. Putative cis-regulatory motifs
were searched in the promoter regions `[upstream length; gene sets]` of
differentially expressed genes with STREME `[version and reference; background
model]`.

---

## Audit — what each number was checked against

| Claim | Verified against | Status |
|---|---|---|
| 34 scaffolds, 61.63 Mb, N50 2.08 Mb, 45.1% GC, 0 Ns | computed from `HS6_scaf.fasta` | confirmed |
| 16,088 genes | `braker.gtf`, counted | confirmed |
| 6,999 of 16,088 SwissProt hits (43.5%) | `hs6_swissprot_hits.tsv` | confirmed |
| 13,529 of 16,088 tested | DE / counts / per-timepoint tables | confirmed, identical IDs |
| 399,943 HiFi reads, 2.60 Gb, 7,082 bp mean | Theragen WGDenovo report | confirmed |
| Parent 49,508,542 reads, 121.46× | BioTo report `240327-...v1.pdf` | confirmed |
| Ploidy 99.95% homozygous, 62.8 Mb | `_ploidy_check_tmp/kmc_run.log` | confirmed |
| Ploidy input = **HS6 HiFi reads** | `run_kmc.sh` | confirmed — not the parent |
| **BUSCO 91.4%** | `BUSCO_results.txt` | **is Complete+Fragmented; Complete alone is 88.6%** |
| **BUSCO 96.1% stramenopiles_odb12** | — | **no source file found** |
| DESeq2 fold changes | recomputed from `normalized_counts.tsv` | agree within 0.3 log2 |

## §2.10 describes a different pipeline from the one that was run

The SKKU analysis deck (`kribb.pptx`, 36 slides) documents the actual workflow.
It differs from the manuscript in ways that go beyond detail, and §2.10 needs
rewriting against it rather than patching.

| Stage | SKKU deck | Manuscript §2.10 |
|---|---|---|
| Contamination screen | hifiasm → Funannotate → blastp top match; scaffolds 40, 42 and 44 checked individually, no fungal, bacterial or viral signal | **not mentioned** |
| Assembly | hifiasm, Flye, NextDenovo compared by BUSCO | hifiasm, Flye, MaSuRCA, NextDenovo |
| Polishing | — | NextPolish2 |
| **Scaffolding** | **Rascaf → LR_gapcloser** | **not mentioned** |
| Genome size | Jellyfish → GenomeScope, on both Illumina and PacBio reads | not mentioned |
| Telomeres | tidk — 14 scaffolds with signal both sides, 14 one side, 6 none | not mentioned |
| Repeats | **earlGrey** | not mentioned |
| Gene prediction | **BRAKER3, RNA mode** → blastp top match | **BRAKER2/AUGUSTUS** |
| Functional annotation | eggNOG (`-m diamond`); 49.17% annotated | not mentioned |
| Phylogeny | blastN (NCBI, E ≤ 1e-5) → iqtree2; 192 sequences retained | not mentioned |
| Coverage audit | bowtie2 / bwa → mosdepth, for double-depth scaffolds | not mentioned |
| Synteny | mummer (nucmer, show-coords) → circos, against *Schizochytrium* sp. TIO01 and *Aurantiochytrium* sp. 9LR | not mentioned |

Two of these matter beyond completeness:

**Scaffolding is missing.** The manuscript reports "34 scaffolds" but describes
only assembly and polishing. Rascaf and LR_gapcloser are what produced
scaffolds, and omitting them makes the assembly irreproducible.

**BRAKER2 versus BRAKER3.** The deck says BRAKER3 in RNA mode, preceded by
earlGrey repeat analysis. These are different tools with different inputs —
BRAKER3 in RNA mode uses the RNA-seq data, which also explains the CDS-only
output. Citing BRAKER2 is a misattribution.

Also worth noting: the deck's BUSCO figures are stage-dependent — 85.5%
complete at the assembly stage (which is the 85.5% in Table 2), rising to
90.2–90.6% after scaffolding and gene prediction. The manuscript's text and
table figures come from different stages without saying so.

## Relevant to §2.1 as well

The same folder holds `HS6_18S_v4.fasta_aln.fasta.treefile_simple_Modified.pdf`,
an 18S phylogenetic tree, and the deck cites a type-species reference
(doi:10.3390/microorganisms11112714) under its phylogeny section. That is
exactly the evidence needed to settle the *Schizochytrium* versus
*Aurantiochytrium* question left open in §2.1 — the synteny comparisons were run
against one of each.

## Still open

1. **DNA extraction kit** for the HiFi library.
2. **Which assembler was selected** — four are named, the winner is not.
3. **BUSCO** — restate 91.4% correctly, and either source or drop the 96.1%.
4. **Second SV detection method** — the Results claim corroboration across methods; only Delly is evidenced.
5. **Tool versions** for Delly, RNAfold/ViennaRNA, STREME, and the Trimmomatic settings.
6. **RNA extraction and RIN values.**

## Note

Theragen Bio also performed their own k-mer analysis (Jellyfish, k = 23,
GenomeScope) in the WGDenovo report. That is an independent estimate from the
in-house KMC/GenomeScope2 run and could be cited alongside it, or used to
cross-check the 62.8 Mb figure.
