###############################################################################
# IMC ANALYSIS WORKFLOW
# Author: Mona Synnove Bjune
# Script: 08_spatial_analysis.R
# Last updated: 2026-11-03
#
# Purpose:
# Perform spatial analysis of imaging mass cytometry data using
# neighborhood analysis and cell-cell interaction analysis.
#
# Input:
# - Annotated SpatialExperiment object
#
# Output:
# - Spatial graphs
# - Cellular neighborhood definitions
# - Neighborhood composition heatmaps
# - Cell-cell interaction statistics
###############################################################################

#==============================================================================
# LOAD PACKAGES
#==============================================================================

library(SingleCellExperiment)
library(SpatialExperiment)
library(imcRtools)
library(BiocNeighbors)
library(lisaClust)
library(dplyr)
library(ggplot2)
library(viridis)
library(pheatmap)
library(tidyr)

#==============================================================================
# LOAD DATA
#==============================================================================

spe <- readRDS("results/spe_annotated.rds")

cat("=== SPATIAL ANALYSIS ===\n")

cat(
  "Cells:",
  ncol(spe),
  "\n"
)

cat(
  "Cell types:",
  length(unique(spe$celltype)),
  "\n"
)

#==============================================================================
# K-NEAREST NEIGHBOUR GRAPH
#==============================================================================

spe <- buildSpatialGraph(
  spe,
  img_id = "sample_id",
  type = "knn",
  k = 15,
  BNPARAM = KmknnParam()
)

cat("k-NN graph constructed\n")

#==============================================================================
# NEIGHBORHOOD AGGREGATION
#==============================================================================

spe <- aggregateNeighbors(
  spe,
  colPairName = "knn_interaction_graph",
  aggregate_by = "celltype"
)

cat("Neighborhood composition matrix created\n")

#==============================================================================
# DETERMINE NUMBER OF NEIGHBORHOODS
#==============================================================================

k_values <- 3:10

within_ss <- numeric(
  length(k_values)
)

set.seed(220705)

for(i in seq_along(k_values)) {

  km <- kmeans(
    spe$aggregatedNeighbors,
    centers = k_values[i],
    nstart = 20
  )

  within_ss[i] <- km$tot.withinss
}

scree_df <- data.frame(
  k = k_values,
  withinss = within_ss
)

###SCREE PLOT###

p_scree <- ggplot(
  scree_df,
  aes(k, withinss)
) +
  geom_line() +
  geom_point(size = 3) +
  theme_classic() +
  labs(
    title = "Neighborhood Selection",
    x = "Number of neighborhoods",
    y = "Within-cluster sum of squares"
  )

ggsave(
  "figures/08_CN_scree_plot.png",
  p_scree,
  width = 7,
  height = 5,
  dpi = 300
)

cat("Saved: figures/08_CN_scree_plot.png\n")

#==============================================================================
# CELLULAR NEIGHBORHOODS
#==============================================================================

# Selected after evaluating the scree plot and neighborhood stability
cn_k <- 7

set.seed(230815)

cn_kmeans <- kmeans(
  spe$aggregatedNeighbors,
  centers = cn_k,
  nstart = 20
)

spe$neighborhood_type <- factor(
  cn_kmeans$cluster
)

cat(
  "Number of neighborhoods:",
  nlevels(spe$neighborhood_type),
  "\n"
)

print(
  table(spe$neighborhood_type)
)

cn_composition <- table(
  CN = spe$neighborhood_type,
  CellType = spe$celltype
)

#==============================================================================
# NEIGHBORHOOD COMPOSITION
#==============================================================================

cn_composition_prop <-
  prop.table(
    cn_composition,
    margin = 1
  ) * 100

write.csv(
  cn_composition_prop,
  "results/neighborhood_composition.csv"
)

#==============================================================================
# NEIGHBORHOOD HEATMAP
#==============================================================================

png(
  "figures/09_CN_heatmap.png",
  width = 12,
  height = 8,
  units = "in",
  res = 300
)

pheatmap(
  cn_composition_prop,
  color = viridis(100),
  main = "Neighborhood Composition (%)"
)

dev.off()

cat("Saved: figures/09_CN_heatmap.png\n")

#==============================================================================
# CELL-CELL INTERACTIONS
#==============================================================================

edges <- colPair(
  spe,
  "knn_interaction_graph"
)

interaction_df <- data.frame(
  from = edges@from,
  to = edges@to
)

interaction_df$from_type <-
  spe$celltype[
    interaction_df$from
  ]

interaction_df$to_type <-
  spe$celltype[
    interaction_df$to
  ]

#==============================================================================
# INTERACTION SUMMARY
#==============================================================================

interaction_df$interaction <-
  paste(
    pmin(
      interaction_df$from_type,
      interaction_df$to_type
    ),
    pmax(
      interaction_df$from_type,
      interaction_df$to_type
    ),
    sep = " - "
  )

interaction_summary <- as.data.frame(
  sort(
    table(interaction_df$interaction),
    decreasing = TRUE
  )
)

write.csv(
  interaction_summary,
  "results/cell_interactions.csv"
)

#==============================================================================
# SAVE
#==============================================================================

saveRDS(
  spe,
  "results/spe_spatial.rds"
)

cat("Saved: results/spe_spatial.rds\n")
cat("Saved: figures/08_CN_scree_plot.png\n")
cat("Saved: figures/09_CN_heatmap.png\n")
cat("Saved: results/cell_interactions.csv\n")

cat(
  "Neighborhoods identified:",
  nlevels(spe$neighborhood_type),
  "\n"
)

cat(
  "Unique interactions:",
  length(unique(interaction_df$interaction)),
  "\n"
)

cat("\n=== SPATIAL ANALYSIS COMPLETE ===\n")
