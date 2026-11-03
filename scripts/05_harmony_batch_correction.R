###############################################################################
# IMC ANALYSIS WORKFLOW
# Author: Mona Synnove Bjune
# Script: 05_harmony_batch_correction.R
# Last updated: 2026-11-03
#
# Purpose:
# Correct batch effects using Harmony and re-cluster the corrected data.
#
# Input:
# - Clustered SingleCellExperiment object
#
# Output:
# - Harmony-corrected embeddings
# - Harmony UMAP visualization
# - Re-clustered cell populations
###############################################################################

#==============================================================================
# LOAD PACKAGES
#==============================================================================

library(SingleCellExperiment)
library(scater)
library(harmony)
library(Rphenograph)
library(igraph)
library(dittoSeq)
library(ggplot2)
library(BiocSingular)

#==============================================================================
# LOAD DATA
#==============================================================================

spe <- readRDS("results/spe_clustered.rds")

cat("=== HARMONY BATCH CORRECTION ===\n")

#==============================================================================
# PCA
#==============================================================================

spe <- runPCA(
  spe,
  subset_row = rowData(spe)$use_channel,
  exprs_values = "exprs",
  ncomponents = 30,
  BSPARAM = ExactParam()
)

cat("PCA complete.\n")

#==============================================================================
# HARMONY BATCH CORRECTION
#==============================================================================

set.seed(230616)

out <- RunHarmony(
  spe,
  group.by.vars = "patient_id"
)

stopifnot(
  all.equal(
    colnames(spe),
    colnames(out)
  )
)

reducedDim(
  spe,
  "harmony"
) <- reducedDim(
  out,
  "HARMONY"
)

cat("Harmony correction complete.\n")

#==============================================================================
# HARMONY UMAP
#==============================================================================

set.seed(220228)

spe <- runUMAP(
  spe,
  dimred = "harmony",
  name = "UMAP_harmony"
)

cat("Harmony UMAP complete.\n")

#==============================================================================
# RE-CLUSTERING
#==============================================================================

mat <- reducedDim(
  spe,
  "harmony"
)

k_value <- 20

set.seed(230619)

out <- Rphenograph(
  mat,
  k = k_value
)

clusters_harmony <- factor(
  membership(out[[2]])
)

spe$pg_clusters_harmony <- clusters_harmony

cat(
  "Harmony re-clustering completed using k =",
  k_value,
  "\n"
)

#==============================================================================
# UMAP VISUALIZATION
#==============================================================================

p_harmony <- dittoDimPlot(
  spe,
  var = "pg_clusters_harmony",
  reduction.use = "UMAP_harmony",
  do.label = TRUE,
  size = 0.2
) +
  ggtitle("Harmony-corrected Phenograph clusters")

ggsave(
  "figures/05_harmony_umap.png",
  p_harmony,
  width = 8,
  height = 6,
  dpi = 300
)

cat("Saved: figures/05_harmony_umap.png\n")

#==============================================================================
# SUMMARY
#==============================================================================

cat(
  "Number of Harmony clusters:",
  nlevels(spe$pg_clusters_harmony),
  "\n"
)

print(
  table(spe$pg_clusters_harmony)
)

#==============================================================================
# SAVE
#==============================================================================

metadata(spe)$harmony_k <- k_value
metadata(spe)$batch_variable <- "patient_id"

saveRDS(
  spe,
  "results/spe_harmony.rds"
)

cat("Saved: results/spe_harmony.rds\n")
cat("\n=== HARMONY COMPLETE ===\n")
