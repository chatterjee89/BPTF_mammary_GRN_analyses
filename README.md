# BPTF Mammary GRN Analyses

> AI tools were used in developing this repository — see [AI_DISCLOSURE.md](AI_DISCLOSURE.md) for details.

Gene regulatory network (GRN) analyses comparing BPTF knockout (333HL) and wild-type (811NH) mouse mammary epithelial cells. Four parallel analysis arms — scATAC-seq chromatin accessibility, R-SCENIC transcription factor regulon inference, scTenifoldNet GRN rewiring, and transposable element expression — collectively characterise how loss of the BPTF/NURF chromatin remodeller alters the regulatory landscape of the mammary epithelium.

## Biological context

| Sample | Genotype | Short label |
|--------|----------|-------------|
| 333HL | BPTF knockout (KO3) | KO |
| 811NH | Wild-type (WT2) | WT |

**Genome:** mm10 (GRCm38)

**Cell types analysed:**

| Label | Cell type |
|-------|-----------|
| BMyo | Basal myoepithelial |
| BL / ML | Mixed-lineage (basal-luminal hybrid) |
| LASPs | Luminal alveolar secretory progenitors |
| LHS | Luminal hormone-sensing |

---

## Repository structure

```
├── 01_scATAC/
│   └── scATACSeq_Signac_pipeline.R    # CellRanger → Signac QC → LSI → label transfer → DA peaks → motifs
├── 02_SCENIC/
│   ├── 01_run_SCENIC.R                # Gene filtering → GENIE3 → RcisTarget regulons → AUCell scoring
│   ├── 01_run_SCENIC.sh               # SGE job script for 01_run_SCENIC.R (8 cores, 4G/thread)
│   └── 02_SCENIC_downstream_analysis.R # AUC thresholding, binarisation, RSS, CSI, plotting functions
├── 03_scTenifoldNet/
│   ├── scTenifoldNet.R                # HA (KO vs WT) and H0 (KO vs KO) GRN comparison
│   └── scTenifoldNet.sh               # SGE job script for scTenifoldNet.R
└── 04_TE_analysis/
    └── TETranscript.sh                # TEtranscripts: TE expression KO vs WT in ML cell type
```

---

## Analysis arms

### 1. scATAC-seq — Signac pipeline (`01_scATAC/`)

Processes the 333HL (KO) single-sample CellRanger ATAC output through the full Signac workflow.

**Pipeline:**

1. Load CellRanger `filtered_peak_bc_matrix.h5` → build `ChromatinAssay` → `SeuratObject`
2. Add EnsDb.Mmusculus.v79 gene annotations (UCSC chromosome naming)
3. Compute QC metrics: nucleosome signal, TSS enrichment, % reads in peaks, blacklist ratio
4. QC filtering: fragments 3,000–50,000; >60% in peaks; blacklist <2.5%; nucleosome signal <2; TSS enrichment >2
5. Dimensionality reduction: TF-IDF → SVD (LSI) → UMAP on dims 2:30 (dim 1 ≈ sequencing depth)
6. Gene activity matrix (fragments in gene body + 2 kb promoter) as expression proxy for RNA
7. Label transfer from matched scRNA-seq (333HL RNA object via `FindTransferAnchors` / `TransferData`)
8. Subset to epithelial clusters (2, 7, 9, 5, 20, 15) identified by Krt5/Krt8/Krt14/Krt18 expression
9. Differential accessibility: `FindMarkers(test.use = "LR", latent.vars = "peak_region_fragments")`
10. JASPAR2020 motif annotation (`AddMotifs`)
11. HOMER `annotatePeaks.pl` reference block (external shell step)

**Key inputs:** `filtered_peak_bc_matrix.h5`, `singlecell.csv`, `fragments.tsv.gz`, `333HL.Rds` (scRNA reference)  
**Key outputs:** `333HL_epithelia.Rds` (ATAC), `333HL_epithelia_ATACmatched.Rds` (RNA)

---

### 2. R-SCENIC (`02_SCENIC/`)

Classic SCENIC pipeline for inferring transcription factor regulons and scoring cell-level activity.

#### `01_run_SCENIC.R` + `01_run_SCENIC.sh`

Runs all four SCENIC steps on combined 333HL + 811NH epithelial cells:

1. Load expression matrix from `.loom` file (exported from Seurat)
2. Initialise SCENIC options with mm10 cisTarget databases (refseq r80):
   - `mm10__refseq-r80__10kb_up_and_down_tss.mc9nr.feather` — broad 10 kb regulatory window
   - `mm10__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather` — proximal promoter
3. Gene filtering: ≥3 counts in ≥1% of cells
4. GENIE3: random forest TF → target importance matrix (log2+1 transformed input; 8 cores)
5. Step 1: co-expression modules from GENIE3 scores
6. Step 2: regulon pruning by RcisTarget motif enrichment (cisTarget databases above)
7. Step 3: AUCell scoring — area-under-the-curve of ranked gene expression per cell per regulon

**Inputs:** `333HL_811NH_combinedEpi.loom`, cisTarget `.feather` databases  
**Outputs:** `int/scenicOptions.Rds`, GENIE3 importance matrices, regulon files, AUCell scores

#### `02_SCENIC_downstream_analysis.R`

Custom downstream analyses beyond the core SCENIC pipeline.

**Custom functions:**

| Function | Description |
|----------|-------------|
| `auc_thresh_kmeans()` | Per-regulon AUC thresholds via k-means (k=2) on non-zero cells |
| `binarize_regulons()` | Convert continuous AUC to binary ON/OFF per cell per regulon |
| `calculate_rss()` | Regulon Specificity Score — 1 − √(JSD) between regulon activity and cell-type membership |
| `calculate_csi()` | Connection Specificity Index — co-activity fraction for each regulon pair |
| `calc_csi_module_activity()` | Mean AUC per CSI module per cell type |
| `plot_bin_regulon_UMAP()` | Binary ON/OFF overlay on Seurat UMAP |
| `plot_csi_modules()` | Pheatmap of CSI matrix with hierarchical clustering |
| `plot_rss_ranking()` | Scatter plot of regulons ranked by RSS; single cell type or faceted |

**RSS (Regulon Specificity Score):** Quantifies how cell-type-specific a regulon is. For each regulon × cell-type pair, the Jensen-Shannon divergence is computed between the binary regulon activity distribution and the binary cell-type membership vector. RSS = 1 − √(JSD). Higher RSS = more specific to that cell type.

**CSI (Connection Specificity Index):** For a regulon pair (A, B), CSI is the fraction of all other regulon pairs that have lower Pearson AUC correlation than the A–B correlation. CSI = 1 means A and B are maximally co-specific across cells.

---

### 3. scTenifoldNet — GRN rewiring (`03_scTenifoldNet/`)

Compares gene regulatory network topology between KO (333HL) and WT (811NH) using spliced count matrices from the velocyto `spliced` assay.

**Two runs:**

| Run | X | Y | Purpose |
|-----|---|---|---------|
| HA (alternative hypothesis) | 333HL (KO) | 811NH (WT) | Detect BPTF-dependent GRN rewiring |
| H0 (null hypothesis) | 333HL (KO) | 333HL (KO) | Empirical null — KO vs itself |

The H0 run uses the same data for both conditions. Genes significant in HA but not in H0 are candidate BPTF-regulated network nodes. Genes significant in both are likely false positives driven by sample size or stochastic variance.

**Parameters:**
- `nc_nNet = 10` — 10 independent networks built per condition and averaged
- `nc_nCells = 500` — cells sampled per network bootstrap
- `td_K = 3` — tensor decomposition rank
- `qc_minLibSize = 30` — minimum UMI threshold per cell

**Key output:** `outputHA$diffRegulation` — ranked gene list with Z-scores and FDR-adjusted p-values for differential network activity

---

### 4. Transposable Element expression — TEtranscripts (`04_TE_analysis/`)

Quantifies TE expression in the Mixed-Lineage (ML / BL) cell type using sorted BAM files from KO and WT replicates.

**Comparison:** 3 KO replicates (KO1–KO3) vs 2 WT replicates (WT1–WT2)

**Key flags:**
- `--mode multi` — multi-mapping reads are distributed across TE copies (essential for TEs, which have near-identical sequences across the genome; unique-mapping drastically undercounts TE expression)
- `--sortByPos` — input BAMs are coordinate-sorted
- `-f 0.05` — DESeq2 FDR threshold

**Annotations (mm10):**
- Gene GTF: `/grid/dossantos/home/chatter/genome/cds07genes.gtf`
- TE GTF: `/grid/dossantos/home/chatter/genome/mm10_rmsk_TE.gtf` (RepeatMasker-derived)

**Output:** `TETrans_ML_KOvWT_DESeq2_TE_analysis.txt` — TE family-level differential expression (log2FC, p-value, FDR)

---

## Dependencies

### R packages

```r
# Core single-cell
library(Seurat)       # v4
library(Signac)       # scATAC-seq

# SCENIC
library(SCENIC)
library(RcisTarget)
library(loomR)
library(SCopeLoomR)
library(SeuratDisk)
library(AUCell)

# Downstream
library(scTenifoldNet)
library(philentropy)    # Jensen-Shannon divergence (RSS)
library(svMisc)         # progress()
library(ComplexHeatmap)
library(heatmaply)
library(pheatmap)
library(viridis)

# Tidyverse / plotting
library(dplyr)
library(tidyr)
library(tidyverse)
library(ggrepel)
library(ggridges)
library(cowplot)

# Genome
library(EnsDb.Mmusculus.v79)
library(BSgenome.Mmusculus.UCSC.mm10)
library(GenomeInfoDb)
library(JASPAR2020)
library(TFBSTools)
library(motifmatchr)
```

### External tools

| Tool | Version | Use |
|------|---------|-----|
| CellRanger ATAC | — | Fragment calling, peak × barcode matrix |
| HOMER `annotatePeaks.pl` | — | Peak-to-gene annotation |
| TEtranscripts | 2.2.3 | TE-level expression from BAM |

### Cluster environment (SGE)

Scripts `01_run_SCENIC.sh` and `scTenifoldNet.sh` are written for an SGE cluster using EBModules:

```
module load EBModules
module load SingleCell-Conda/1.0-foss-2021b
module load R/4.2.0-foss-2021b
```

---

## Notes on file paths

Original analysis was run on a cluster with absolute paths beginning with `/grid/dossantos/home/chatter/`. Scripts referencing cluster paths:

| Script | Path variable(s) to update |
|--------|---------------------------|
| `01_run_SCENIC.R` | `dbDir` (cisTarget database directory) |
| `TETranscript.sh` | `--GTF`, `--TE`, BAM file paths |
| `scATACSeq_Signac_pipeline.R` | Input files and RDS paths |
