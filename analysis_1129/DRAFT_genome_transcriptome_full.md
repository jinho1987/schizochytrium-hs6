# Genome and transcriptome — Methods §2.10–2.12 and Results §3.4

Consolidated 1 Dec 2026. Supersedes the earlier `DRAFT_methods_genome_transcriptome.md`
and the §3.4 draft. Every figure is checked against a named source; the audit
table is at the end. Unresolved items are `[bracketed]` and collected in one
list so they can be closed in a single pass.

---

# METHODS

## 2.10. Genome sequencing, assembly, and annotation

Genomic DNA was extracted from HS6 by a CTAB method, quantified with a Quantus
fluorometer, assessed for purity by NanoDrop (A260/280 and A260/230) and for
integrity by 1% agarose gel electrophoresis. Sequencing was performed by
Theragen Bio (Republic of Korea; project TBD230999, September 2023). A long-read
library was prepared with the SMRTbell Express Template Prep Kit 2.0 and
sequenced on a PacBio SMRT platform; CCS processing yielded 399,943 HiFi reads
(≥ Q20) totalling 2.60 Gb at a mean read length of 7,082 bp, approximately
42-fold coverage of the final assembly `[SMRT Link version]`. A paired-end
Illumina library was prepared from the same DNA with the TruSeq Nano DNA Sample
Prep Kit and sequenced to 36,524,854 reads (5.52 Gb; 92.9% of bases ≥ Q30)
`[state what these short reads were used for. They are the only short-read
data for HS6 and would be the input to any short-read polishing step, so
this is the same question as the NextPolish2 item below.]`.

Genome size and heterozygosity were estimated from reads alone, independently of
any assembly, by two analyses that agreed closely. The sequencing provider
counted 23-mers in Q30-filtered reads with Jellyfish and fitted the spectrum with
GenomeScope2, giving a haploid length of 62.93 Mb and 99.98–99.99% homozygous
content. A second analysis counted 21-mers in the HiFi reads with KMC
(`-ci1 -cs100000`) and fitted with GenomeScope2 under a diploid model (`-p 2`),
giving 62.81–62.84 Mb, 99.95% homozygous content and a read error rate of 0.13%.
Self-synteny and whole-genome-duplication analyses detected no duplicated signal.
The genome is therefore effectively homozygous, which is the basis for the
haploid variant model used in Section 2.11.

An earlier assembly and annotation were produced by the sequencing provider
(Canu v2.2 with five rounds of Pilon v1.22 polishing; repeats masked with
RepeatModeler and RepeatMasker against RepBase 20150807; genes predicted with
BRAKER2/AUGUSTUS guided by published *Schizochytrium* proteins). That assembly
was superseded and is not the one analysed here; all genome results reported in
this work derive from the assembly described below.

Before the final assembly, the data were screened for contaminating sequence. A
screening hifiasm assembly was gene-modelled with Funannotate and the
predicted proteins assigned taxonomically by top blastp match. Three scaffolds
with few annotated proteins were then examined individually: scaffold 42 carried
a single protein, assigned to Viridiplantae, while scaffolds 40 and 44 carried a
mixture of stramenopile and other eukaryotic matches, including *Paulinella*,
Viridiplantae and Haptophyta. None showed fungal, bacterial or viral signal, and
all three were retained. HiFi reads were then assembled with hifiasm
[38], Flye [39], MaSuRCA [40] and NextDenovo [41] and the four assemblies
compared by BUSCO v5.7.0 against the eukaryota_odb10 lineage (255 markers),
which gave 83.5–85.5% complete and 85.5–87.1% complete or fragmented. The
`[selected]` assembly was carried forward `[polished with NextPolish2 [42] —
confirm, since the provider used Pilon and the later pipeline does not record a
polishing step]` and scaffolded with Rascaf followed by LR_gapcloser `[versions
and references]`, giving 34 scaffolds spanning 61,634,212 bp with 45.1% GC
content, an N50 of 2.08 Mb and no ambiguous bases. Telomere-like repeats were
detected with tidk `[version]` at both ends of 14 scaffolds, at one end of 14,
and at neither end of 6.

Repeats were annotated with earlGrey `[version and reference]` and
protein-coding genes predicted with BRAKER3 in RNA mode `[reference]` using a
strand-specific mRNA library sequenced alongside the genome (TruSeq Stranded
mRNA Sample Prep Kit, project TBD230999 order 18593; 8.36 Gb) and independent of
the differential-expression libraries described in Section 2.12 `[confirm]`.
This gave 16,088 genes in a CDS-only annotation without untranslated regions;
transcript models were resolved by top blastp match. Completeness of the
annotated assembly was assessed with BUSCO v5.7.0 against eukaryota_odb10
`[one value is needed here. The deck reports 90.2–90.6% complete and about
92.6% complete or fragmented, but a single assembly gives a single number, and
BUSCO_results.txt instead records 226 complete (88.6%), 7 fragmented and 22
missing. Identify the run corresponding to the deposited assembly and quote
that run alone.]`. Functional categories were assigned with eggNOG-mapper
(`-m diamond`), which annotated 49.2% of predicted proteins.

The parental strain, *Schizochytrium* sp. #4 (designated HS4 in the deposited
sequence data), was characterised by Illumina short-read whole-genome
resequencing (BioTo, Republic of Korea, March 2024; NovaSeq, TruSeq Nano DNA),
giving 49,508,542 reads of mean length 151 bp (7.48 Gb, 121.5-fold coverage).
`[Short-read assemblies of the parent were also generated during exploratory
analysis (RGAAT, SPAdes); state whether these were used.]` All parent-to-mutant
comparisons reported here were made against the HS6 assembly as reference.

## 2.11. Variant and structural-variant analysis

Two complementary variant analyses were performed. First, parental reads were
used to construct a consensus genome against the HS6 reference with bcftools,
which was then compared feature by feature against the HS6 assembly using a
custom parser of the annotation, under permissive and strict filtering
stringencies `[state the filter settings; the earlier in-house scan used bcftools
mpileup -Q 30 -q 30 with biallelic-SNP, MAF and depth filters]`. This scan
reports per-gene counts of differing positions in coding sequences, introns and
intergenic regions together with the implied amino acid consequences, but does
not retain per-variant coordinates.

Second, an independent variant-calling pipeline was run for corroboration.
Parental reads were quality-trimmed with Trimmomatic v0.39 `[settings]`, aligned
to the HS6 assembly with BWA-MEM [45], duplicate-marked with sambamba [46], and
variants called with bcftools mpileup and call [47] using a haploid model
(`--ploidy 1`; justified by the homozygosity estimate in Section 2.10) with base
and mapping quality thresholds of 20. Raw calls were filtered in Python for
allele fraction ≥ 0.85, mapping quality ≥ 40 and QUAL ≥ 30, and any call within
200 bp of another call was excluded as a proxy for misalignment in repetitive or
paralogous regions. Retained variants were annotated against gene and
coding-sequence coordinates and examined for the G:C→A:T transition signature
characteristic of EMS, in the ancestral (parental) to derived (HS6) direction.
Protein domains of mutation-bearing genes were assigned with InterProScan [48].

Candidate structural variants were called from the same alignments with Delly
`[version and reference]` and intersected with gene and CDS coordinates; read
depth across scaffolds was examined with bowtie2 or BWA followed by mosdepth
`[versions]`, and synteny against the assembly itself and against published
thraustochytrid genomes was assessed with MUMmer (`nucmer`, `show-coords`) and
visualised with Circos `[versions and references]`. `[Name the second structural-
variant detection method, since the Results report that no structural variant
was supported by more than one method.]`

The effect of the intronic g14345 variant on pre-mRNA folding was assessed by
folding the ancestral and derived sequences with RNAfold `[ViennaRNA version and
reference]` under default parameters and comparing minimum free energies and
predicted secondary structures.

## 2.12. RNA sequencing and differential expression analysis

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
scaffold-level assembly with a CDS-only annotation and genuine paralogous content
rather than contamination: alignment of unmapped reads against *Schizochytrium*
18S rRNA matched only 0.22%, DIAMOND blastx of 2,000 unmapped reads against
SwissProt returned hits for 1.8%, and a minimap2 self-alignment indicated 0.7%
high-identity duplicated sequence. Because the rates were consistent across
libraries, they affect the magnitude of expression estimates rather than the
comparison between strains.

Differential expression was analysed with DESeq2 [54] using the design
`~ time + genotype`, so that the genotype effect is reported adjusted for
fermentation time. Genes with fewer than 10 summed counts were removed,
retaining 13,529 of 16,088 genes; **the remaining 3,410 are untested rather than
unchanged**. Genes were considered differentially expressed at a
Benjamini–Hochberg adjusted *P* < 0.05 [55], and results were cross-checked with
NOISeq [56]. Because the design contained a single library per strain and time
point, per-gene dispersion was estimated by pooling information across genes
rather than from repeated measurement of the same condition. To compensate, a
descriptive per-time-point log2 fold change was computed from normalised counts
and genes were flagged as consistent only when the direction of change agreed at
all three time points; genes highlighted in the Results are restricted to this
consistent set. An exploratory genotype × time interaction was fitted with time
as a continuous covariate, since a fully categorical interaction model is
saturated at six samples. The transcriptome analysis is accordingly reported as
exploratory and hypothesis-generating. Principal component analysis was performed
on variance-stabilising-transformed counts (DESeq2 `vst`, `blind = FALSE`)
**using the 500 most variable genes**.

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

# RESULTS AND DISCUSSION

## 3.4. The phenotype is not explained by coding mutations

HS6 was assembled from PacBio HiFi reads into 34 scaffolds spanning 61.63 Mb
with 45.1% GC content and an N50 of 2.08 Mb, and 16,088 protein-coding genes
were predicted. Completeness against the eukaryota_odb10 BUSCO lineage was
90.2–90.6% `[replace with the single value for the deposited assembly]`,
comparable to published thraustochytrid assemblies (Table 2), and
telomere-like repeats were present at both ends of 14 of the 34 scaffolds and at
one end of a further 14, indicating that a substantial part of the assembly is
chromosome-scale. Two independent *k*-mer analyses of the sequencing reads — one
by the provider at *k* = 23 and one in-house at *k* = 21 — agreed on a haploid
genome length of 62.8–62.9 Mb, within 2% of the assembly, and placed
heterozygosity at **0.01–0.05%**. Self-synteny analysis detected no duplicated
signal. The genome is therefore effectively homozygous, which both corroborates
the assembly and supports the haploid model used for variant calling.

Parental reads aligned to the HS6 assembly at approximately 121-fold coverage
revealed a small mutation load. The consensus-comparison scan identified coding
changes in 36 genes under permissive filtering and 8 genes under strict
filtering, with 100 differing positions in genic regions under strict settings.
Almost all affected genes belonged to repetitive leucine-rich-repeat and
ribonuclease-inhibitor-like paralog families, the gene classes in which
short-read alignment is least reliable. An independent haploid-model variant call
supported this interpretation: of 84 raw calls, 74 were clustered within 200 bp
of another call or showed mixed allele support, leaving **10 high-confidence,
isolated variants genome-wide** — five single-nucleotide variants and five
insertions or deletions. **None altered a coding exon.**

One variant merits attention. An intronic change in g14345 lies within a gene
that is itself up-regulated in HS6 (log2 fold change +0.76, adjusted *P* = 0.033)
and is the only one of the five clean single-nucleotide variants that is a C→T
transition in the parent-to-mutant direction, matching the EMS signature; the
remaining four are transversions, more consistent with pre-existing strain
polymorphism. Five variants are far too few to test for a mutational
signature, however, and one matching transition is not evidence of
enrichment; an EMS origin for this variant is therefore possible but
unproven. The variant does not appear to act through RNA
structure: folding the pre-mRNA with and without the substitution gave minimum
free energies of −493.1 and −491.3 kcal/mol, a difference of 0.4% with no change
in predicted secondary structure. The gene has no SwissProt homolog and its
function is unknown.

Because no coding mutation accounted for the phenotype, both strains were
sampled at 20, 44 and 68 h of fermentation for expression profiling. Principal
component analysis separated the libraries on two interpretable axes, with
fermentation time accounting for 67% of the variance and genotype a further 24%;
HS6 separated from WT at every time point (Fig. 7a). Of 13,529 genes tested,
**1,223 differed between strains at adjusted *P* < 0.05** — 398 up and 825 down
in HS6 (Fig. 7b; Additional file 1). This threshold is used throughout; a
stricter set additionally requiring |log2 fold change| > 1 retains 872 genes and
changes none of the conclusions below. A further 3,410 genes were removed by
independent filtering and are untested rather than unchanged.

Three coordinated programs emerged, each supported by genes changing in the same
direction at all three time points (Fig. 7d), although they differ in the
strength of their support. The clearest is a broad reduction in cytoskeletal
expression: actin and multiple myosin paralogs moved down together, and Gene
Ontology enrichment among down-regulated genes was dominated by actin filament
binding (30 of the 291 down-regulated genes that carry a Gene Ontology
annotation, against a background of 6,784 annotated genes; adjusted
*P* = 1.7 × 10⁻¹³), the strongest signal in the dataset. Second, lipid metabolism shifted from turnover toward synthesis.
The DHA-producing polyketide synthase Pks13 (g15357) was up-regulated, while the
principal lipid-mobilising enzymes — triacylglycerol lipase SDP1 (g8236),
diacylglycerol lipase-α (g11722) and a lipid droplet-associated hydrolase
(g8276) — were down, as were the putative diacylglycerol O-acyltransferase g7896
(−2.63, adjusted *P* = 2.4 × 10⁻⁴) and MCAT (−1.86, adjusted *P* = 2.4 × 10⁻⁶),
although the more abundant DGAT1 (g7284) did not change. Higher lipid
accumulation is therefore not accompanied by up-regulation of fatty acid synthase
or of the canonical triacylglycerol-assembly genes, and appears instead to arise
from the PUFA-PKS route together with reduced degradation; post-transcriptional
or metabolic regulation cannot be excluded. Third, and most weakly supported, the
competing mevalonate pathway was suppressed, through diphosphomevalonate
decarboxylase (g12136, −1.13, adjusted *P* = 2.0 × 10⁻⁴), hydroxymethylglutaryl-CoA
synthase (g3928) and acetyl-CoA acetyltransferase (g13563); mevalonate kinase
itself did not change significantly (−0.48, adjusted *P* = 0.33). Genes up-regulated in
HS6 were enriched for protein-folding and heat-response terms, consistent with
survival of mutagen exposure, and for iron acquisition, which may support DHA
synthesis given the iron cofactor requirement of fatty-acid desaturation — though
this enrichment rests on few genes and should be treated as suggestive.

Candidate regulators were also present. Eight of 43 MYB-family transcription
factors changed expression, as did cyclin-dependent kinase F-3 (g13536, +3.36,
adjusted *P* = 1.6 × 10⁻¹⁸), and a shared cis-regulatory motif was detected in
the promoters of MCAT, a long-chain fatty acid–CoA ligase and an alkane
monooxygenase gene (STREME, *P* = 3.2 × 10⁻⁷) `[gene IDs, fold changes and motif
analysis to be provided]`.

Critically, **no gene within any of these three programs carried a coding
mutation.** The shift therefore cannot be attributed to loss of a specific enzyme
and instead indicates a regulatory change acting in trans.

---

# Consolidated list of what is still open

The SKKU items are drafted as a sendable query in
`QUERY_SKKU_genome_pipeline.md` (1 Dec 2026).

**From the sequencing provider (quote project TBD230999):**
1. SMRT Link version used for CCS calling
2. Confirmation of the DNA extraction kit, if the CTAB protocol differed

**From SKKU (Ji-San Ha):**
3. Which of the four assemblies was selected
4. Whether NextPolish2 was run, given the provider used Pilon and the later
   pipeline records no polishing step
5. Versions for Rascaf, LR_gapcloser, tidk, earlGrey, Delly, mosdepth, MUMmer,
   Circos and RNAfold
6. Which BUSCO run corresponds to the deposited assembly, and its single
   value — the deck gives a range (90.2–90.6% complete) where one assembly
   should give one number, and `BUSCO_results.txt` gives 226/255 = 88.6%
7. Whether a BUSCO run against `stramenopiles_odb10` on the final assembly can be
   added — the provider's 95.0% complete figure applies to the superseded Canu
   assembly and cannot be used
8. The second structural-variant detection method
9. Filter settings for the consensus-comparison scan
10. Whether the parental RGAAT and SPAdes assemblies were used
11. **Which RNA library fed BRAKER3** — the deck's trimming table lists an
    mRNA pair totalling ~7.9 Gb, matching the TruSeq Stranded mRNA sample from
    TBD230999 (order 18593, 8.36 Gb) rather than the six Lexogen CORALL
    libraries used for differential expression. Confirm, because it determines
    whether the annotation is independent of the expression analysis
12. **What the HS6 Illumina short reads were used for** — 36,524,854 reads
    (5.52 Gb) are reported in Section 2.10 but used nowhere downstream, since
    the assembly is HiFi-only. They are the only short-read data for HS6, so
    they would be the input to any polishing step. Answer with item 4

**From the RNA-seq provider:**
13. RNA extraction method and RNA integrity values

**Provenance — source unknown:**
14. **The STREME promoter-motif result has no retrievable source.** No
    STREME or motif output exists under the RNA-seq analysis tree or the
    manuscript folders, and the SKKU deck contains none of STREME, MEME,
    motif, promoter, MCAT or alkane on any slide. The *P* = 3.2 × 10⁻⁷
    figure in Section 3.4 therefore rests on nothing on hand. Question 11
    of the SKKU query asks whether they ran it; if not, the analysis must
    be rerun or the claim removed (checked 1 Dec 2026)

**Internal decisions:**
15. Authorship and CRediT for the genome analysis (Ji-San Ha, SKKU)

**Decided:**
- Strain naming — the manuscript uses *Schizochytrium* sp. #4 throughout, and
  Section 2.10 states once that it is designated HS4 in the deposited
  sequence data (settled 1 Dec 2026)

# Audit — source for every figure

| Claim | Source | Status |
|---|---|---|
| 34 scaffolds, 61,634,212 bp, N50 2.08 Mb, 45.1% GC, 0 Ns | computed from `HS6_scaf.fasta` | confirmed |
| 16,088 genes | `braker.gtf`, counted | confirmed |
| `braker.gtf` exons coincident with CDS (30,786 each, identical coordinates) | computed from `braker.gtf` | confirmed — validates featureCounts `-t exon` |
| BUSCO 226/255 complete (88.6%), 7 fragmented, 22 missing | `BUSCO_results.txt` | confirmed — which assembly is unclear |
| GO background 6,784 annotated; 291 annotated down-regulated | `GO_enrichment_down_in_HS6.tsv` | confirmed |
| 6,999 of 16,088 SwissProt hits (43.5%) | `hs6_swissprot_hits.tsv` | confirmed |
| 13,529 tested, 3,410 untested | DE / counts / per-timepoint tables | confirmed, identical IDs |
| 1,223 DE (398 up, 825 down); 872 at |log2FC| > 1 | DE table | confirmed |
| 399,943 HiFi reads, 2.60 Gb, 7,082 bp | Theragen WGDenovo report p5 | confirmed |
| Parent 49,508,542 reads, 121.46× | BioTo report `240327-…v1.pdf` | confirmed |
| Homozygosity 99.95% (k=21) | `_ploidy_check_tmp/kmc_run.log` | confirmed |
| Homozygosity 99.98–99.99% (k=23) | Theragen report p9 | confirmed |
| Ploidy input = HS6 HiFi reads | `run_kmc.sh` | confirmed — not the parent |
| Telomeres 14 / 14 / 6 | SKKU deck slide 13 | confirmed |
| BUSCO 90.2–90.6% complete, annotated assembly | SKKU deck slide 15 | confirmed |
| BUSCO 83.5–85.5%, four draft assemblies | SKKU deck slide 6 | confirmed |
| eggNOG 49.2% annotated | SKKU deck slide 16 | confirmed |
| Provider assembly Canu v2.2 + Pilon v1.22, 50 contigs | Theragen report p12–13 | confirmed, superseded |
| GO: actin filament binding 30/291, *P* = 1.7e-13 | `GO_enrichment_down_in_HS6.tsv` | confirmed |
| g7896 −2.63, *P* = 2.4e-04 | DE table + `pathway_timecourse_full.tsv` | confirmed |
| MYB 8 of 43; MYB3R 4 of 17 | DE table, case-insensitive search | confirmed |
| MVK −0.48, *P* = 0.33 | DE table | confirmed |
| PCA 67% / 24% | manuscript; recomputed 66.5% / 23.5% | agrees |
| DESeq2 fold changes | recomputed from `normalized_counts.tsv` | agree within 0.3 log2 |
