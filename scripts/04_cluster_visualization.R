###############################################################################
# IMC ANALYSIS WORKFLOW
# Author: Mona Synnove Bjune
# Script: 04_cluster_visualization.R
# Last updated: 2026-11-03
#
# Purpose:
# Visualize Phenograph clusters and explore marker expression profiles.
#
# Input:
# - Clustered SingleCellExperiment object
#
# Output:
# - UMAP visualizations
# - Cluster marker heatmaps
# - Aggregated cluster expression profiles
###############################################################################

#==============================================================================
# LOAD PACKAGES
#==============================================================================

library(SingleCellExperiment)
library(scuttle)
library(dittoSeq)
library(ggplot2)
library(viridis)
library(SummarizedExperiment)

#==============================================================================
# LOAD DATA
#==============================================================================

spe <- readRDS("results/spe_clustered.rds")

cat("=== CLUSTER VISUALIZATION ===\n")

#==============================================================================
# UMAP BY CLUSTER
#==============================================================================

p1 <- dittoDimPlot(
  spe,
  var = "pg_clusters",
  reduction.use = "UMAP",
  size = 0.2,
  do.label = TRUE
) +
  ggtitle("Phenograph clusters")

ggsave(
  "figures/02_umap_clusters.png",
  p1,
  width = 8,
  height = 6,
  dpi = 300
)

#==============================================================================
# UMAP BY SAMPLE OR PATIENT
#==============================================================================

p2 <- dittoDimPlot(
  spe,
  var = "patient_id",
  reduction.use = "UMAP",
  size = 0.2
) +
  ggtitle("Patient distribution")

ggsave(
  "figures/03_umap_patients.png",
  p2,
  width = 8,
  height = 6,
  dpi = 300
)

#==============================================================================
# AGGREGATE EXPRESSION
#==============================================================================

celltype_mean <- aggregateAcrossCells(
  as(spe, "SingleCellExperiment"),
  ids = spe$pg_clusters,
  statistics = "mean",
  use.assay.type = "exprs",
  subset.row = rownames(spe)[rowData(spe)$use_channel]
)

# Development check:
# Uncomment to inspect available metadata columns
# print(colnames(colData(celltype_mean)))

saveRDS(
  celltype_mean,
  "results/celltype_mean_clusters.rds"
)

cat("Cluster-aggregated expression saved.\n")

#==============================================================================
# CLUSTER HEATMAP
#==============================================================================

p_heatmap <- dittoHeatmap(
  celltype_mean,
  assay = "exprs",
  cluster_cols = FALSE,
  annot.by = c("pg_clusters", "ncells")
) +
  ggtitle("Cluster marker expression heatmap")

ggsave(
  "figures/04_cluster_heatmap.png",
  p_heatmap,
  width = 12,
  height = 8,
  dpi = 300
)

#==============================================================================
# SUMMARY
#==============================================================================

cat(
  "Number of clusters:",
  nlevels(spe$pg_clusters),
  "\n"
)

cat(
  "Heatmap saved: figures/04_cluster_heatmap.png\n"
)

cat(
  "Aggregated data saved: results/celltype_mean_clusters.rds\n"
)
