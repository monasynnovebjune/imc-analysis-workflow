###############################################################################
# IMC ANALYSIS WORKFLOW
# Author: Mona Synnove Bjune
# Script: 03_phenograph_clustering.R
# Last updated: 2026-11-03
#
# Purpose:
# Perform dimensionality reduction and Phenograph clustering
# on IMC data.
#
# Input:
# - QC-filtered and marker-selected SingleCellExperiment object
#
# Output:
# - UMAP embeddings
# - Phenograph cluster assignments
###############################################################################

#==============================================================================
# LOAD PACKAGES
#==============================================================================

library(SingleCellExperiment)
library(scater)
library(Rphenograph)
library(igraph)
library(dittoSeq)
library(ggplot2)

#==============================================================================
# LOAD DATA
#==============================================================================

spe <- readRDS("results/spe_marker_selection.rds")

cat("=== PHENOGRAPH CLUSTERING ===\n")

#==============================================================================
# UMAP DIMENSIONALITY REDUCTION
#==============================================================================

set.seed(220225)

spe <- runUMAP(
  spe,
  subset_row = rowData(spe)$use_channel,
  exprs_values = "exprs"
)

cat("UMAP completed.\n")

#==============================================================================
# PREPARE MATRIX
#==============================================================================

mat <- t(
  assay(spe, "exprs")[
    rowData(spe)$use_channel,
  ]
)

#==============================================================================
# PHENOGRAPH CLUSTERING
#==============================================================================

# k= Number of nearest neighbours used by Phenograph
# Higher values generally produce larger, broader clusters

# Typical values:
# k = 20
# k = 30
# k = 45
# Depending on tissue complexity and desired cluster granularity.

k_value <- 20

set.seed(230619)

out <- Rphenograph(
  mat,
  k = k_value
)
 
clusters <- factor(
  membership(out[[2]])
)

spe$pg_clusters <- clusters

#==============================================================================
# UMAP VISUALIZATION
#==============================================================================

p_umap <- dittoDimPlot(
  spe,
  var = "pg_clusters",
  reduction.use = "UMAP",
  size = 0.2,
  do.label = TRUE
) +
  ggtitle("Phenograph clusters on UMAP")

ggsave(
  "figures/01_umap_clusters.png",
  p_umap,
  width = 8,
  height = 6,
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

cat("Cluster sizes:\n")

print(
  table(spe$pg_clusters)
)

#==============================================================================
# SAVE
#==============================================================================

metadata(spe)$phenograph_k <- k_value

saveRDS(
  spe,
  "results/spe_clustered.rds"
)
