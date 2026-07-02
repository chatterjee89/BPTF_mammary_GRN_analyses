#!/usr/bin/env Rscript
# =============================================================================
# R-SCENIC Pipeline — 333HL (BPTF KO) + 811NH (WT) combined epithelial cells
# Runs all four SCENIC steps: gene filtering → GENIE3 → regulons → cell scoring
# Intended to be submitted via 01_run_SCENIC.sh on an SGE cluster (8 cores)
# =============================================================================

library(Seurat)
library(SCENIC)
library(loomR)
library(SCopeLoomR)
library(SeuratDisk)

# =============================================================================
# 1. LOAD EXPRESSION MATRIX FROM LOOM
# Input: combined epithelial cells exported from Seurat as a .loom file
# =============================================================================
setwd("SCENIC/")

loom    <- open_loom("333HL_811NH_combinedEpi.loom")
exprMat <- get_dgem(loom)
close_loom(loom)

dim(exprMat)
saveRDS(exprMat, "int/exprMat.Rds")

# =============================================================================
# 2. INITIALISE SCENIC OPTIONS
# mm10 cisTarget databases (refseq r80):
#   - 10 kb up + down of TSS (broad regulatory window)
#   - 500 bp up + 100 bp down of TSS (proximal promoter)
# =============================================================================
org   <- "mgi"
dbDir <- "/grid/dossantos/home/chatter/mm10_cisTarget_databases/"
myDatasetTitle <- "SCENIC on combined 333HL and 811NH epithelial cells"

defaultDbNames$mgi[1] <- "mm10__refseq-r80__10kb_up_and_down_tss.mc9nr.feather"
defaultDbNames$mgi[2] <- "mm10__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.feather"

scenicOptions <- initializeScenic(
    org          = "mgi",
    dbDir        = dbDir,
    dbs          = defaultDbNames[["mgi"]],
    datasetTitle = myDatasetTitle
)
saveRDS(scenicOptions, file = "int/scenicOptions.Rds")

# =============================================================================
# 3. GENE FILTERING
# Retain genes expressed in ≥1% of cells with ≥3 counts in those cells
# =============================================================================
genesKept <- geneFiltering(
    exprMat,
    scenicOptions  = scenicOptions,
    minCountsPerGene = 3 * 0.01 * ncol(exprMat),
    minSamples       = ncol(exprMat) * 0.01
)
exprMat_filtered <- exprMat[genesKept, ]
saveRDS(exprMat_filtered, "int/exprMat_filtered.Rds")

# =============================================================================
# 4. GENIE3 CO-EXPRESSION NETWORK
# Builds a TF → target gene importance matrix by random forest regression
# Log2-transforms expression before running (standard SCENIC practice)
# =============================================================================
scenicOptions <- readRDS("int/scenicOptions.Rds")
scenicOptions@settings$nCores <- 8

genesKept        <- loadInt(scenicOptions, "genesKept")
exprMat_filtered <- exprMat[genesKept, ]
exprMat_filtered <- log2(exprMat_filtered + 1)

runCorrelation(exprMat_filtered, scenicOptions)
runGenie3(exprMat_filtered, scenicOptions, resumePreviousRun = FALSE)

# =============================================================================
# 5. STEP 1 — CO-EXPRESSION MODULES
# Converts GENIE3 importance scores into TF-module gene lists
# =============================================================================
scenicOptions <- readRDS("int/scenicOptions.Rds")
scenicOptions@settings$verbose <- TRUE
scenicOptions@settings$seed    <- 123
scenicOptions <- runSCENIC_1_coexNetwork2modules(scenicOptions)

# =============================================================================
# 6. STEP 2 — CREATE REGULONS (RcisTarget motif enrichment)
# Prunes co-expression modules to retain only genes with a TF binding motif
# in their promoter/enhancer region (using cisTarget databases)
# =============================================================================
scenicOptions <- readRDS("int/scenicOptions.Rds")
scenicOptions@settings$verbose <- TRUE
scenicOptions@settings$seed    <- 123
scenicOptions <- runSCENIC_2_createRegulons(scenicOptions)

# =============================================================================
# 7. STEP 3 — SCORE CELLS (AUCell)
# Scores each cell for each regulon using area-under-the-curve (AUC)
# on the ranked gene expression list
# =============================================================================
scenicOptions <- readRDS("int/scenicOptions.Rds")
scenicOptions@settings$verbose <- TRUE
scenicOptions@settings$seed    <- 123

exprMat     <- readRDS("int/exprMat.Rds")
exprMat_log <- log2(exprMat + 1)

scenicOptions <- runSCENIC_3_scoreCells(scenicOptions, exprMat_log)

saveRDS(scenicOptions, file = "int/scenicOptions.Rds")
