#!/usr/bin/env Rscript
# =============================================================================
# scATAC-seq Processing Pipeline — 333HL (BPTF KO) single sample
# Signac + Seurat | mm10 | JASPAR2020 motifs | label transfer from scRNA-seq
# =============================================================================

library(dplyr)
library(Signac)
library(Seurat)
library(GenomeInfoDb)
library(EnsDb.Mmusculus.v79)
library(BSgenome.Mmusculus.UCSC.mm10)
library(ggplot2)
library(patchwork)
library(motifmatchr)
library(JASPAR2020)
library(TFBSTools)
library(readxl)
set.seed(1234)

# =============================================================================
# 1. LOAD CELLRANGER OUTPUT
# =============================================================================
counts <- Read10X_h5("filtered_peak_bc_matrix.h5")
metadata <- read.csv("singlecell.csv", header = TRUE, row.names = 1)

# Build a ChromatinAssay from the peak × cell matrix
atac_assay <- CreateChromatinAssay(
    counts    = counts,
    sep       = c(":", "-"),
    genome    = "mm10",
    fragments = "fragments.tsv.gz",
    min.cells = 1
)

atac <- CreateSeuratObject(
    counts   = atac_assay,
    assay    = "peaks",
    project  = "333HL_ATAC",
    meta.data = metadata
)

# =============================================================================
# 2. GENE ANNOTATIONS
# =============================================================================
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
seqlevelsStyle(annotations) <- "UCSC"   # match CellRanger chr naming
Annotation(atac) <- annotations

# =============================================================================
# 3. QC METRICS
# =============================================================================
atac <- NucleosomeSignal(object = atac)
atac$nucleosome_group <- ifelse(atac$nucleosome_signal > 4, "NS > 4", "NS < 4")
FragmentHistogram(object = atac, group.by = "nucleosome_group",
                  region = "chr1-1-10000000")

atac <- TSSEnrichment(atac, fast = FALSE)
atac$high.tss <- ifelse(atac$TSS.enrichment > 2, "High", "Low")
TSSPlot(atac, group.by = "high.tss") + NoLegend()

atac$pct_reads_in_peaks <- atac$peak_region_fragments / atac$passed_filters * 100
atac$blacklist_ratio    <- atac$blacklist_region_fragments / atac$peak_region_fragments

VlnPlot(
    object   = atac,
    features = c("pct_reads_in_peaks", "peak_region_fragments",
                 "TSS.enrichment", "blacklist_ratio", "nucleosome_signal"),
    pt.size  = 0.1,
    ncol     = 5
)

# =============================================================================
# 4. QC FILTERING
# Thresholds: fragments 3k–50k, >60% in peaks, blacklist <2.5%,
#             nucleosome signal <2, TSS enrichment >2
# =============================================================================
atac <- subset(
    x = atac,
    subset = peak_region_fragments > 3000  &
             peak_region_fragments < 50000 &
             pct_reads_in_peaks   > 60     &
             blacklist_ratio      < 0.025  &
             nucleosome_signal    < 2      &
             TSS.enrichment       > 2
)

# =============================================================================
# 5. DIMENSIONALITY REDUCTION (TF-IDF → SVD → UMAP)
# =============================================================================
atac <- RunTFIDF(atac)
atac <- FindTopFeatures(atac, min.cutoff = "q0")   # use all peaks
atac <- RunSVD(object = atac)

# Check that PC1 doesn't correlate with sequencing depth (exclude if so)
DepthCor(atac, n = 30)

atac <- RegionStats(atac, genome = BSgenome.Mmusculus.UCSC.mm10)

# Use dims 2:30 — dim 1 typically captures sequencing depth
atac <- RunUMAP(object = atac, reduction = "lsi", dims = 2:30)
atac <- FindNeighbors(object = atac, reduction = "lsi", dims = 2:30)
atac <- FindClusters(object = atac, resolution = 0.75, verbose = FALSE)

DimPlot(object = atac, label = TRUE) + NoLegend()

# =============================================================================
# 6. GENE ACTIVITY MATRIX
# Counts fragments in each gene body + 2kb promoter as a proxy for expression
# =============================================================================
gene.activities <- GeneActivity(atac)
atac[["RNA"]] <- CreateAssayObject(counts = gene.activities)
atac <- NormalizeData(
    object             = atac,
    assay              = "RNA",
    normalization.method = "LogNormalize",
    scale.factor       = median(atac$nCount_RNA)
)

DefaultAssay(atac) <- "RNA"
FeaturePlot(
    object    = atac,
    features  = c("Krt5", "Krt14", "Krt8", "Krt18", "Ms4a1", "Ms4a4b"),
    pt.size   = 0.1,
    max.cutoff = "q95",
    ncol      = 3
)

atac <- FindVariableFeatures(atac)
atac <- ScaleData(atac)
atac.markers <- FindAllMarkers(atac, only.pos = TRUE,
                               min.pct = 0.25, logfc.threshold = 0.25)
top10 <- atac.markers %>% group_by(cluster) %>% top_n(n = 5, wt = avg_log2FC)
DoHeatmap(atac, features = top10$gene, slot = "scale.data",
          disp.min = -2, disp.max = 2) +
    scale_fill_gradientn(colors = c("deepskyblue2", "white", "firebrick2"))

# =============================================================================
# 7. LABEL TRANSFER FROM scRNA-seq
# Transfer cluster identities from the matched RNA dataset onto ATAC cells
# =============================================================================
rna <- readRDS("333HL.Rds")
DefaultAssay(rna) <- "spliced"
rna <- NormalizeData(rna)
rna <- ScaleData(rna)
rna <- FindVariableFeatures(rna, nfeatures = 5000)
rna <- FindClusters(rna, resolution = 0.75)
rna <- RunUMAP(rna, dims = 1:60, n.neighbors = 100, min.dist = 0.5)

# Use gene activity as the ATAC "expression" for anchor finding
DefaultAssay(atac) <- "RNA"
atac <- NormalizeData(atac)
atac <- ScaleData(atac)
atac <- FindVariableFeatures(atac, nfeatures = 5000)

transfer.anchors <- FindTransferAnchors(
    reference = atac,
    query     = rna,
    reduction = "cca",
    dims      = 1:40
)

predicted.labels <- TransferData(
    anchorset        = transfer.anchors,
    refdata          = atac$seurat_clusters,
    weight.reduction = rna[["pca"]],
    dims             = 1:30
)
rna <- AddMetaData(object = rna, metadata = predicted.labels)

plot1 <- DimPlot(atac, group.by = "seurat_clusters",
                 label = TRUE, repel = TRUE) + NoLegend() + ggtitle("scATAC-seq")
plot2 <- DimPlot(rna, group.by = "predicted.id",
                 label = TRUE, repel = TRUE) + NoLegend() + ggtitle("scRNA-seq (transferred labels)")
plot1 + plot2

# =============================================================================
# 8. SUBSET TO EPITHELIAL CLUSTERS
# Clusters 2, 7, 9, 5, 20, 15 correspond to epithelial populations
# identified by marker gene expression (Krt5, Krt8, etc.)
# =============================================================================
Idents(rna) <- "predicted.id"
rna  <- subset(rna,  ident = c("2", "7", "9", "5", "20", "15"))
atac <- subset(atac, ident = c("2", "7", "9", "5", "20", "15"))

# Marker check after subsetting
epith_markers <- read_excel("General_Epith_Markers.xlsx")[[1]]
DotPlot(rna,  features = epith_markers) + RotatedAxis()
DotPlot(atac, features = epith_markers) + RotatedAxis()

VlnPlot(rna,  c("Krt5", "Krt14", "Krt8", "Krt18"), pt.size = 0, ncol = 2)
VlnPlot(atac, c("Krt5", "Krt14", "Krt8", "Krt18"), pt.size = 0, ncol = 2)

rna.markers <- FindAllMarkers(rna,  only.pos = TRUE,
                              min.pct = 0.25, logfc.threshold = 0.25)
atac.markers <- FindAllMarkers(atac, only.pos = TRUE,
                               min.pct = 0.25, logfc.threshold = 0.25)
top15 <- rna.markers %>% group_by(cluster) %>% top_n(n = 15, wt = avg_log2FC)
DoHeatmap(rna, features = top15$gene, slot = "scale.data",
          disp.min = -2, disp.max = 2) +
    scale_fill_gradientn(colors = c("deepskyblue2", "white", "firebrick2"))

saveRDS(atac, "333HL_epithelia.Rds")
saveRDS(rna,  "333HL_epithelia_ATACmatched.Rds")

# =============================================================================
# 9. DIFFERENTIAL ACCESSIBILITY PEAKS
# Test cluster 2 against all others using logistic regression (LR test)
# controlling for sequencing depth as a latent variable
# =============================================================================
DefaultAssay(atac) <- "peaks"
da_peaks <- FindMarkers(
    object      = atac,
    ident.1     = "2",
    min.pct     = 0.05,
    test.use    = "LR",
    latent.vars = "peak_region_fragments"
)

open_ident1 <- rownames(da_peaks[da_peaks$avg_log2FC >  0.25, ])
open_ident2 <- rownames(da_peaks[da_peaks$avg_log2FC < -0.25, ])
closest_ident1 <- ClosestFeature(atac, open_ident1)
closest_ident2 <- ClosestFeature(atac, open_ident2)
head(closest_ident1, 40)
head(closest_ident2, 40)

CoveragePlot(
    object           = atac,
    region           = c("Ets1", "Ets2"),
    extend.upstream  = 1000,
    extend.downstream = 1000,
    ncol             = 1
)

# =============================================================================
# 10. MOTIF ANALYSIS
# Add JASPAR2020 position frequency matrices to the ATAC object
# =============================================================================
pwm <- getMatrixSet(
    x    = JASPAR2020,
    opts = list(species = 9606, all_versions = FALSE)
)
DefaultAssay(atac) <- "peaks"
atac <- AddMotifs(atac, genome = BSgenome.Mmusculus.UCSC.mm10, pfm = pwm)

# =============================================================================
# 11. PEAK ANNOTATION (run annotatePeaks.pl externally)
# Export peaks as BED, then annotate with HOMER
# =============================================================================
# la <- ... (GRanges object of peaks of interest)
# df <- data.frame(
#     seqnames = seqnames(la),
#     starts   = start(la) - 1,
#     ends     = end(la),
#     names    = ".",
#     scores   = ".",
#     strands  = strand(la)
# )
# write.table(df, file = "peaks_to_annotate.bed",
#             quote = FALSE, sep = "\t", row.names = FALSE, col.names = FALSE)
#
# Then in terminal:
# annotatePeaks.pl peaks_to_annotate.bed mm10 -annStats annStats.txt > annotated_output.txt
