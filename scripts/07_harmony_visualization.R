###############################################################################
# IMC ANALYSIS WORKFLOW
# Author: Mona Synnove Bjune
# Script: 07_harmony_visualization.R
# Last updated: 2026-11-03
#
# Purpose:
# Visualize Harmony-corrected cell populations and examine
# cluster-specific marker expression profiles.
#
# Input:
# - Annotated SingleCellExperiment object
#
# Output:
# - Annotated UMAP visualization
# - Aggregated cluster expression profiles
# - Cluster heatmaps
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

spe <- readRDS("results/spe_annotated.rds")

cat("=== HARMONY VISUALIZATION ===\n")

#==============================================================================
# ANNOTATED UMAP
#==============================================================================

p_umap <- dittoDimPlot(
  spe,
  var = "celltype",
  reduction.use = "UMAP_harmony",
  size = 0.3,
  do.label = TRUE,
  color.panel = metadata(spe)$celltype_colors
) +
  ggtitle("Annotated cell populations")

ggsave(
  "figures/06_annotated_umap.png",
  p_umap,
  width = 10,
  height = 8,
  dpi = 300
)

cat("Saved: figures/06_annotated_umap.png\n")

#==============================================================================
# AGGREGATE EXPRESSION
#==============================================================================

celltype_mean <- aggregateAcrossCells(
  as(spe, "SingleCellExperiment"),
  ids = spe$celltype,
  statistics = "mean",
  use.assay.type = "exprs",
  subset.row = rownames(spe)[rowData(spe)$use_channel]
)

saveRDS(
  celltype_mean,
  "results/celltype_mean_harmony.rds"
)

cat("Saved: results/celltype_mean_harmony.rds\n")

# Development check:
# Uncomment when needed
# print(colnames(colData(celltype_mean)))

#==============================================================================
# CLEAN MARKER NAMES
#==============================================================================

celltype_mean_plot <- celltype_mean

rownames(celltype_mean_plot) <- sub(
  "^[^_]+_",
  "",
  rownames(celltype_mean_plot)
)

rownames(celltype_mean_plot) <- gsub(
  "^Collagen1$",
  "Collagen I",
  rownames(celltype_mean_plot)
)

rownames(celltype_mean_plot) <- gsub(
  "^PancytoK$",
  "PanCK",
  rownames(celltype_mean_plot)
)

rownames(celltype_mean_plot) <- gsub(
  "^GranenzymeB$",
  "Granzyme B",
  rownames(celltype_mean_plot)
)

rownames(celltype_mean_plot) <- gsub(
  "^CD279_PD-1$",
  "PD-1",
  rownames(celltype_mean_plot)
)

rownames(celltype_mean_plot) <- gsub(
  "^CD274_PD-L1$",
  "PD-L1",
  rownames(celltype_mean_plot)
)

#==============================================================================
# CLUSTER HEATMAP
#==============================================================================

p_heatmap <- dittoHeatmap(
  celltype_mean_plot,
  assay = "exprs",
  cluster_cols = FALSE,
  scaled.to.max = TRUE,
  heatmap.colors.max.scaled = viridis(100),
  annot.by = "ncells"
)

ggsave(
  "figures/07_celltype_heatmap.png",
  p_heatmap,
  width = 14,
  height = 8,
  dpi = 300
)

cat("Saved: figures/07_celltype_heatmap.png\n")

#==============================================================================
# SUMMARY
#==============================================================================

cat(
  "Cell populations:",
  length(unique(spe$celltype)),
  "\n"
)

print(
  table(spe$celltype)
)

cat("\n=== VISUALIZATION COMPLETE ===\n")
