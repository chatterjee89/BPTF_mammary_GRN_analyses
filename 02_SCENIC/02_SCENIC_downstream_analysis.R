#!/usr/bin/env Rscript
# =============================================================================
# SCENIC Downstream Analysis — 333HL (KO) + 811NH (WT) combined epithelial cells
#
# Implements five custom analyses beyond the core SCENIC pipeline:
#   1. AUC thresholding via k-means (fast alternative to AUCell_exploreThresholds)
#   2. Regulon binarisation
#   3. Regulon Specificity Score (RSS) — Jensen-Shannon divergence
#   4. Connection Specificity Index (CSI) — pairwise regulon co-activity
#   5. CSI module activity across cell types
#
# Visualisations: heatmaps (ComplexHeatmap / heatmaply), RSS ranking plots,
#                 binary regulon UMAP overlays, CSI module heatmaps
# =============================================================================

library(dplyr)
library(philentropy)
library(svMisc)
library(tidyr)
library(SCENIC)
library(Seurat)
library(RcisTarget)
library(tidyverse)
library(pheatmap)
library(heatmaply)
library(viridis)
library(ggrepel)
library(cowplot)
library(ggridges)

# =============================================================================
# 1. LOAD DATA
# =============================================================================
setwd("SCENIC/333_811/")

scenicOptions <- readRDS("int/scenicOptions.Rds")

# Load Seurat object and define cell identities split by cluster × condition
seurat <- readRDS("int/333HL_811NH_combinedEpi.Rds")
seurat$split_clusters <- paste(Idents(seurat), seurat$orig.ident, sep = "_")
Idents(seurat) <- "split_clusters"
cellInfo <- data.frame(Cluster = Idents(seurat))

# Load regulon AUC scores; keep only non-duplicated extended regulons
regulonAUC <- loadInt(scenicOptions, "aucell_regulonAUC")
regulonAUC <- regulonAUC[onlyNonDuplicatedExtended(rownames(regulonAUC)), ]

# =============================================================================
# 2. AVERAGE REGULON ACTIVITY PER CLUSTER
# =============================================================================
regulonActivity_byCluster <- sapply(
    split(rownames(cellInfo), cellInfo$seuratCluster),
    function(cells) rowMeans(getAUC(regulonAUC)[, cells])
)
regulonActivity_byCellType_Scaled <- t(scale(t(regulonActivity_byCluster),
                                              center = TRUE, scale = TRUE))

# Static heatmap
ComplexHeatmap::Heatmap(regulonActivity_byCellType_Scaled, name = "Regulon activity")

# Interactive heatmap
heatmaply(regulonActivity_byCellType_Scaled,
          name = "Regulon activity",
          scale_fill_gradient_fun = ggplot2::scale_fill_gradient2(
              low = "blue", high = "red"))

# Subset to specific regulons of interest
sel_regulons <- c("Jund (131g)", "Fosb (105g)", "Sox9_extended (37g)")
select_scaled <- t(scale(t(regulonActivity_byCluster[sel_regulons, ]),
                          center = TRUE, scale = TRUE))
select_scaled <- na.omit(select_scaled)
ComplexHeatmap::Heatmap(select_scaled, name = "Regulon activity")

# Visualise a single TF's regulon AUC on the UMAP
dr_coords <- Embeddings(seurat, reduction = "umap")
AUCell::AUCell_plotTSNE(dr_coords,
                        cellsAUC = selectRegulons(regulonAUC, "Bptf"),
                        plots = "AUC")


# =============================================================================
# CUSTOM FUNCTIONS
# =============================================================================

# -----------------------------------------------------------------------------
# auc_thresh_kmeans()
# Determines per-regulon AUC binarisation thresholds using k-means clustering
# (k=2). Cells with AUC=0 are excluded before clustering to avoid bias.
# The threshold is set to the maximum AUC value of the LOW-activity cluster.
# Faster than AUCell_exploreThresholds; less conservative.
# -----------------------------------------------------------------------------
auc_thresh_kmeans <- function(regulonAUC) {
    regulons <- rownames(regulonAUC@assays@data@listData$AUC)
    kmeans_thresholds <- list()
    print("Processing regulon distributions...")

    for (regulon_no in seq_along(regulons)) {
        progress(regulon_no)
        regulon <- regulons[regulon_no]
        df <- data.frame(
            auc    = regulonAUC@assays@data@listData$AUC[regulon, ],
            cells  = names(regulonAUC@assays@data@listData$AUC[regulon, ]),
            regulon = regulon
        )
        df <- df %>% subset(auc > 0)   # remove zeros before clustering

        km <- kmeans(df$auc, centers = 2)
        df$cluster <- as.factor(km$cluster)

        # Ensure cluster 2 = high-activity cluster
        cluster1_max <- max(subset(df, cluster == 1)$auc)
        cluster2_max <- max(subset(df, cluster == 2)$auc)
        if (cluster1_max > cluster2_max) {
            df <- df %>%
                mutate(cluster = gsub(2, 3, cluster)) %>%
                mutate(cluster = gsub(1, 2, cluster)) %>%
                mutate(cluster = gsub(3, 1, cluster))
        }

        # Threshold = top of low-activity cluster (cluster 1)
        df_sub <- df %>% arrange(desc(auc)) %>% subset(cluster == 1)
        kmeans_thresholds[[regulon]] <- df_sub[1, ]$auc
    }

    print("Done evaluating thresholds...")
    return(kmeans_thresholds)
}


# -----------------------------------------------------------------------------
# binarize_regulons()
# Converts continuous AUC scores to binary (0/1) using per-regulon thresholds.
# Returns a list of data frames, one per regulon, with columns: cells, regulon.
# -----------------------------------------------------------------------------
binarize_regulons <- function(regulonAUC, thresholds) {
    binary_regulon_list <- list()

    for (regulon_no in seq_along(names(thresholds))) {
        progress(regulon_no)
        regulon <- names(thresholds)[regulon_no]
        auc_df <- data.frame(
            auc   = regulonAUC@assays@data@listData$AUC[regulon, ],
            cells = names(regulonAUC@assays@data@listData$AUC[regulon, ])
        )
        auc_df <- auc_df %>%
            mutate(regulon = if_else(auc >= thresholds[regulon], 1, 0)) %>%
            select(-auc)
        colnames(auc_df) <- c("cells", regulon)
        binary_regulon_list[[regulon]] <- auc_df
    }
    return(binary_regulon_list)
}


# -----------------------------------------------------------------------------
# calculate_rss()
# Regulon Specificity Score: measures how specifically a regulon is active in
# one cell type vs all others. Uses Jensen-Shannon divergence between the
# binary regulon activity distribution and the cell-type membership vector.
# RSS = 1 - sqrt(JSD). Higher RSS → more cell-type-specific regulon.
# -----------------------------------------------------------------------------
calculate_rss <- function(metadata, binary_regulons, cell_type_column) {
    cell_types <- unique(metadata[, cell_type_column])
    regulons   <- rownames(binary_regulons)

    jsd_matrix_ct <- data.frame(regulon   = character(),
                                cell_type = character(),
                                RSS       = numeric())

    cell_type_counter <- 0
    for (ct in unique(cell_types)) {
        cell_type_counter <- cell_type_counter + 1
        print(paste("Processing cell type:", cell_type_counter, ct))

        for (regulon in regulons) {
            regulon_vec     <- binary_regulons[regulon, ]
            regulon_vec_sum <- sum(regulon_vec)

            if (regulon_vec_sum > 0) {
                regulon_norm <- regulon_vec / regulon_vec_sum

                genotype_vec <- metadata[colnames(binary_regulons), ] %>%
                    mutate(cell_class = if_else(get(cell_type_column) == ct, 1, 0))
                genotype_norm <- genotype_vec$cell_class / sum(genotype_vec$cell_class)

                dist_df        <- rbind(regulon_norm, genotype_norm)
                jsd_divergence <- suppressMessages(philentropy::JSD(dist_df))
                rss            <- 1 - sqrt(jsd_divergence)

                jsd_matrix_ct <- rbind(
                    jsd_matrix_ct,
                    data.frame(regulon = regulon, cell_type = ct, RSS = rss[1])
                )
            } else {
                print(paste("Filtered out:", regulon,
                            "— no cells with binary activity > 0"))
            }
        }
    }
    return(jsd_matrix_ct %>% arrange(desc(RSS)))
}


# -----------------------------------------------------------------------------
# calculate_csi()
# Connection Specificity Index: for each regulon pair (A, B), CSI measures
# what fraction of all other regulons have a lower Pearson correlation with
# both A and B than A has with B. CSI=1 → maximally co-specific pair.
# calc_extended = FALSE uses only core regulons (not extended).
# -----------------------------------------------------------------------------
calculate_csi <- function(regulonAUC, calc_extended = FALSE, verbose = FALSE) {

    compare_pcc <- function(vector_of_pcc, pcc) {
        pcc_larger <- length(vector_of_pcc[vector_of_pcc > pcc])
        if (pcc_larger == length(vector_of_pcc)) return(0)
        return(length(vector_of_pcc))
    }

    calc_csi <- function(reg, reg2, pearson_cor) {
        test_cor  <- pearson_cor[reg, reg2]
        total_n   <- ncol(pearson_cor)
        pcc_sub   <- subset(pearson_cor,
                            rownames(pearson_cor) == reg | rownames(pearson_cor) == reg2)
        sums      <- apply(pcc_sub, MARGIN = 2, FUN = compare_pcc, pcc = test_cor)
        return(length(sums[sums == nrow(pcc_sub)]) / total_n)
    }

    regulonAUC_sub <- regulonAUC@assays@data@listData$AUC
    if (calc_extended) {
        regulonAUC_sub <- subset(regulonAUC_sub,  grepl("extended", rownames(regulonAUC_sub)))
    } else {
        regulonAUC_sub <- subset(regulonAUC_sub, !grepl("extended", rownames(regulonAUC_sub)))
    }

    pearson_cor     <- cor(t(regulonAUC_sub))
    regulon_names   <- rownames(pearson_cor)
    n               <- length(regulon_names)
    csi_regulons    <- data.frame(regulon_1 = character(n * n),
                                  regulon_2 = character(n * n),
                                  CSI       = numeric(n * n))
    f <- 0
    for (reg in regulon_names) {
        if (verbose) print(reg)
        for (reg2 in regulon_names) {
            f <- f + 1
            csi_regulons[f, ] <- list(reg, reg2, calc_csi(reg, reg2, pearson_cor))
        }
    }
    csi_regulons$CSI <- as.numeric(csi_regulons$CSI)
    return(csi_regulons)
}


# -----------------------------------------------------------------------------
# calc_csi_module_activity()
# Given a data frame of CSI-based regulon clusters (csi_cluster column),
# computes mean AUC activity per CSI module per cell type.
# Returns a wide matrix: modules × cell types.
# -----------------------------------------------------------------------------
calc_csi_module_activity <- function(clusters_df, regulonAUC, metadata,
                                     cell_type_column) {
    metadata$cell_type <- metadata[, cell_type_column]
    cell_types         <- unique(metadata$cell_type)
    regulons           <- unique(clusters_df$regulon)
    auc_sub            <- regulonAUC@assays@data@listData$AUC[regulons, ]

    csi_cluster_activity <- data.frame(csi_cluster  = character(),
                                       mean_activity = numeric(),
                                       cell_type     = character())

    ct_aucs_list <- lapply(cell_types, function(ct) {
        ct_means <- rowMeans(auc_sub[, rownames(subset(metadata, cell_type == ct))])
        data.frame(regulon  = names(ct_means),
                   activity = ct_means,
                   cell_type = ct)
    })
    names(ct_aucs_list) <- cell_types

    for (ct in cell_types) {
        for (cluster in unique(clusters_df$csi_cluster)) {
            cluster_regs  <- subset(clusters_df, csi_cluster == cluster)$regulon
            cluster_means <- subset(ct_aucs_list[[ct]], regulon %in% cluster_regs)
            csi_cluster_activity <- rbind(
                csi_cluster_activity,
                data.frame(csi_cluster   = cluster,
                           mean_activity = mean(cluster_means$activity),
                           cell_type     = ct)
            )
        }
    }

    csi_cluster_activity[is.na(csi_cluster_activity)] <- 0
    out <- csi_cluster_activity %>%
        spread(cell_type, mean_activity) %>%
        tibble::column_to_rownames("csi_cluster")
    return(as.matrix(out))
}


# -----------------------------------------------------------------------------
# plot_bin_regulon_UMAP()
# Overlays binary (ON/OFF) regulon activity on the Seurat UMAP
# -----------------------------------------------------------------------------
plot_bin_regulon_UMAP <- function(seurat_object, binary_regulons,
                                  regulon_name, orientation = "wide",
                                  highlight_color = "red") {
    umap_mapping <- as.data.frame(seurat_object@reductions$umap@cell.embeddings)
    umap_mapping$cells <- rownames(umap_mapping)

    cell_types <- seurat_object@meta.data %>%
        mutate(cells = rownames(seurat_object@meta.data)) %>%
        select(cells, cell_type)

    regulon <- binary_regulons[[regulon_name]]
    colnames(regulon) <- c("cells", "regulon_activity")
    regulon_umap <- full_join(umap_mapping, regulon, by = "cells") %>%
                    full_join(cell_types, by = "cells")

    cell_type_umap <- DimPlot(seurat_object, label = TRUE) +
        theme(legend.position = "none")

    binary_umap <- ggplot(regulon_umap,
                          aes(UMAP_1, UMAP_2, colour = as.factor(regulon_activity))) +
        geom_point(data = subset(regulon_umap, regulon_activity == 0),
                   alpha = 0.75) +
        geom_point(data = subset(regulon_umap, regulon_activity == 1),
                   alpha = 0.75) +
        scale_color_manual("Activity",
                           labels = c("OFF", "ON"),
                           values = c("grey50", highlight_color))

    legend <- get_legend(binary_umap)
    if (orientation == "wide") {
        plot_grid(cell_type_umap, binary_umap + theme(legend.position = "none"),
                  legend, nrow = 1, labels = c("A", "B"), rel_widths = c(3, 3, 1))
    } else {
        plot_grid(cell_type_umap, binary_umap, legend,
                  ncol = 1, labels = c("A", "B"), rel_widths = c(3, 3, 1))
    }
}


# -----------------------------------------------------------------------------
# plot_csi_modules()
# Pheatmap of the full CSI matrix, with hierarchical clustering cut into
# nclust modules (shown as row/col colour bars)
# -----------------------------------------------------------------------------
plot_csi_modules <- function(csi_df, nclust = 10, font_size_regulons = 6) {
    csi_mat <- csi_df %>%
        spread(regulon_2, CSI) %>%
        tibble::column_to_rownames("regulon_1") %>%
        as.matrix()

    pheatmap(csi_mat,
             show_colnames            = FALSE,
             color                    = viridis(n = 10),
             cutree_cols              = nclust,
             cutree_rows              = nclust,
             fontsize_row             = font_size_regulons,
             cluster_cols             = TRUE,
             cluster_rows             = TRUE,
             treeheight_row           = 300,
             treeheight_col           = 300,
             clustering_distance_rows = "euclidean",
             clustering_distance_cols = "euclidean")
}


# -----------------------------------------------------------------------------
# plot_rss_ranking()
# Scatter plot of regulons ranked by RSS for a given cell type.
# Top-ranked regulons are highlighted in red and labelled.
# cell_type = "all" produces a faceted plot across all cell types.
# -----------------------------------------------------------------------------
plot_rss_ranking <- function(rss_df, cell_type,
                             ggrepel_force = 1, ggrepel_point_padding = 0.2,
                             top_genes = 4, plot_extended = FALSE) {
    if (plot_extended) {
        rss_df <- rss_df %>% subset(grepl("extended", regulon))
    } else {
        rss_df <- rss_df %>% subset(!grepl("extended", regulon))
    }

    if (cell_type != "all") {
        rss_sub <- rss_df %>%
            subset(cell_type == cell_type) %>%
            arrange(desc(RSS)) %>%
            mutate(rank = as.numeric(rownames(.)))

        p <- ggplot(rss_sub, aes(rank, RSS, label = regulon)) +
            geom_point(color = "grey20", size = 2) +
            geom_point(data = subset(rss_sub, rank < top_genes),
                       color = "red", size = 2) +
            geom_text_repel(data = subset(rss_sub, rank < top_genes),
                            force = ggrepel_force,
                            point.padding = ggrepel_point_padding) +
            labs(x = "Rank", y = "RSS", title = cell_type)
    } else {
        rss_sub <- rss_df %>%
            group_by(cell_type) %>%
            mutate(rank = order(order(RSS, decreasing = TRUE)))

        p <- ggplot(rss_sub, aes(rank, RSS, label = regulon)) +
            geom_point(color = "grey20", size = 2) +
            geom_point(data = subset(rss_sub, rank < top_genes),
                       color = "red", size = 2) +
            geom_text_repel(data = subset(rss_sub, rank < top_genes),
                            force = ggrepel_force,
                            point.padding = ggrepel_point_padding) +
            labs(x = "Rank", y = "RSS", title = cell_type) +
            facet_wrap(~ cell_type)
    }
    return(p)
}


# =============================================================================
# 3. APPLY CUSTOM FUNCTIONS
# =============================================================================

# --- 3a. Threshold AUC scores and binarise regulons -------------------------
kmeans_thresholds <- auc_thresh_kmeans(regulonAUC)
binary_regulons   <- binarize_regulons(regulonAUC, kmeans_thresholds)

# Combine into a single cells × regulons binary matrix
binary_matrix <- binary_regulons %>%
    purrr::reduce(left_join, by = "cells") %>%
    tibble::column_to_rownames("cells")

binary_matrix_t <- as.matrix(t(binary_matrix))   # regulons × cells

# --- 3b. Regulon Specificity Score -------------------------------------------
metadata_sub <- seurat@meta.data

rss_df <- calculate_rss(
    metadata         = metadata_sub,
    binary_regulons  = binary_matrix_t,
    cell_type_column = "split_clusters"
)
head(rss_df)

# All-cell-type RSS ranking facet
plot_rss_ranking(rss_df, cell_type = "all",
                 ggrepel_force = 1, ggrepel_point_padding = 0.2,
                 top_genes = 4, plot_extended = FALSE)

# Ridge plot of RSS distributions across cell types
rss_nona <- subset(rss_df, RSS > 0)
ggplot(rss_nona, aes(RSS, cell_type, fill = cell_type)) +
    geom_density_ridges(scale = 5, alpha = 0.75) +
    geom_vline(xintercept = 0.1) +
    theme(legend.position = "none")

# Heatmap: regulons with RSS > 0.4 in at least one cell type
rss_wide <- rss_df %>% spread(cell_type, RSS)
rownames(rss_wide) <- rss_wide$regulon
rss_wide  <- rss_wide[, 2:ncol(rss_wide)]
rss_specific <- rss_wide[apply(rss_wide, 1, function(x) any(x > 0.4)), ]
heatmaply(rss_specific)

# --- 3c. Connection Specificity Index (CSI) ----------------------------------
regulons_csi <- calculate_csi(regulonAUC, calc_extended = FALSE)
plot_csi_modules(regulons_csi, nclust = 10, font_size_regulons = 8)

# CSI ranking for a specific regulon (Ezh2)
ezh2_csi <- regulons_csi[regulons_csi$regulon_1 == "Ezh2 (28g)", ] %>%
    arrange(desc(CSI)) %>%
    mutate(rank = as.numeric(rownames(.)))

ggplot(ezh2_csi, aes(rank, CSI, label = regulon_2)) +
    geom_point(color = "grey20", size = 2, alpha = 0.6) +
    geom_point(data = subset(ezh2_csi, rank < 50), color = "red", size = 2) +
    geom_text_repel(data = subset(ezh2_csi, rank < 50),
                    force = 10, point.padding = 0.9) +
    labs(x = "Rank", y = "CSI", title = "Ezh2 (28g) CSI") +
    theme_minimal()
