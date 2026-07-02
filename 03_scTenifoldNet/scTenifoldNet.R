#!/usr/bin/env Rscript
# =============================================================================
# scTenifoldNet — GRN comparison: 333HL (BPTF KO) vs 811NH (WT)
#
# scTenifoldNet builds single-cell gene regulatory networks (scGRNs) for two
# conditions and then tests for transcription factor activity differences via
# manifold alignment.
#
# Two runs are performed:
#   HA  (alternative hypothesis): KO vs WT   — detects BPTF-dependent rewiring
#   H0  (null hypothesis):        KO vs KO   — empirical null distribution
#       Using X vs X controls for sample size and stochastic variation.
#       Genes with significant HA scores that also score in H0 are false positives.
#
# Input:  Seurat RDS files with a "spliced" RNA assay (from velocyto/scVelo)
#         Spliced counts capture nascent transcription — more informative for GRN
# Output: scTenifoldNet result objects saved as RDS
# =============================================================================

library(Seurat)
library(scTenifoldNet)

# =============================================================================
# 1. LOAD EXPRESSION MATRICES
# Using the spliced count assay (velocyto output stored in a Seurat assay slot)
# =============================================================================
ctrl <- readRDS("333HL_epithelia.Rds")   # BPTF KO (333HL)
stim <- readRDS("811NH_epithelia.Rds")   # WT      (811NH)

# Extract spliced count matrices (genes × cells)
X <- as.matrix(GetAssayData(object = ctrl[["spliced"]], slot = "counts"))
Y <- as.matrix(GetAssayData(object = stim[["spliced"]], slot = "counts"))

# =============================================================================
# 2. RUN ALTERNATIVE HYPOTHESIS (KO vs WT)
# Parameters:
#   nc_nNet   = 10  — number of networks averaged per condition (default)
#   nc_nCells = 500 — cells sampled per network (bootstrap)
#   td_K      = 3   — tensor decomposition rank
#   qc_minLibSize = 30 — minimum UMI count per cell to include
# =============================================================================
outputHA <- scTenifoldNet(
    X            = X,
    Y            = Y,
    nc_nNet      = 10,
    nc_nCells    = 500,
    td_K         = 3,
    qc_minLibSize = 30
)
saveRDS(outputHA, "scTenifoldNet_HA_KOvsWT.Rds")

# =============================================================================
# 3. RUN NULL HYPOTHESIS (KO vs KO)
# X is used for both conditions — generates the expected null distribution of
# network differences when there is no true regulatory change
# =============================================================================
outputH0 <- scTenifoldNet(
    X            = X,
    Y            = X,
    nc_nNet      = 10,
    nc_nCells    = 500,
    td_K         = 3,
    qc_minLibSize = 30
)
saveRDS(outputH0, "scTenifoldNet_H0_KOvsKO.Rds")

# =============================================================================
# 4. RESULTS
# The key output is outputHA$diffRegulation — a ranked gene list with
# Z-scores and FDR-adjusted p-values for differential network activity.
# Genes with significant HA scores that are not significant in H0 are
# candidates for BPTF-dependent GRN rewiring.
# =============================================================================
diff_reg <- outputHA$diffRegulation
head(diff_reg[order(diff_reg$p.adj), ], 30)

# Volcano-style view
plot(diff_reg$Z, -log10(diff_reg$p.adj),
     xlab = "Z-score", ylab = "-log10(FDR)",
     main = "scTenifoldNet: KO vs WT",
     pch  = 20, col = "grey40")
abline(h = -log10(0.05), lty = 2, col = "red")
