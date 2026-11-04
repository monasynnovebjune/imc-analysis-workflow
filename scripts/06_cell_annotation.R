###############################################################################
# IMC ANALYSIS WORKFLOW
# Author: Mona Synnove Bjune
# Script: 06_cell_annotation.R
# Last updated: 2026-11-03
#
# Purpose:
# Annotate Harmony-corrected Phenograph clusters based on marker
# expression profiles.
#
# Input:
# - Harmony-corrected SingleCellExperiment object
#
# Output:
# - Annotated cell populations
# - Cell type color palette
# - Updated SingleCellExperiment object
###############################################################################

#==============================================================================
# LOAD PACKAGES
#==============================================================================

library(SingleCellExperiment)
library(dplyr)

#==============================================================================
# LOAD DATA
#==============================================================================

spe <- readRDS("results/spe_harmony.rds")

cat("=== CELL ANNOTATION ===\n")

#==============================================================================
# CLUSTER ANNOTATION (Based on characteristic marker expression for cell types)
#==============================================================================

cluster_celltype <- recode(

  spe$pg_clusters_harmony,

  "1"  = "Neutrophils",
  "2"  = "PD-1+ MSCs",
  "3"  = "Decorin Hi MSCs",
  "4"  = "Uncharacterized",
  "5"  = "PD-1+ MSCs",
  "6"  = "Uncharacterized",
  "7"  = "Macrophages",
  "8"  = "Decorin Hi MSCs",
  "9"  = "MSCs",
  "10" = "Podoplanin+ PDGFRA+ MSCs",
  "11" = "Uncharacterized",
  "12" = "Uncharacterized",
  "13" = "Uncharacterized",
  "14" = "Uncharacterized",
  "15" = "T-cells",
  "16" = "Endothelial Cells",
  "17" = "Uncharacterized",
  "18" = "HLA-DR+ MSCs",
  "19" = "ECs/SMCs",
  "20" = "Uncharacterized",
  "21" = "Nidogen+ CD146+ MSCs",
  "22" = "Uncharacterized",
  "23" = "Uncharacterized"

)

spe$celltype <- cluster_celltype

#==============================================================================
# CELL TYPE ORDER
#==============================================================================

spe$celltype <- factor(

  spe$celltype,

  levels = c(
    "Neutrophils",
    "Macrophages",
    "T-cells",
    "Endothelial Cells",
    "ECs/SMCs",
    "MSCs",
    "PD-1+ MSCs",
    "Decorin Hi MSCs",
    "Podoplanin+ PDGFRA+ MSCs",
    "HLA-DR+ MSCs",
    "Nidogen+ CD146+ MSCs",
    "Uncharacterized"
  )

)

#==============================================================================
# CELL TYPE COLORS
#==============================================================================

celltype_colors <- c(

  "Neutrophils"              = "#E7298A",
  "Macrophages"              = "#1B9E77",
  "T-cells"                  = "#8E44AD",

  "Endothelial Cells"        = "#0072B2",
  "ECs/SMCs"                 = "#56B4E9",

  "MSCs"                     = "#C9A227",
  "PD-1+ MSCs"               = "#F39C12",
  "Decorin Hi MSCs"          = "#8C6D1F",
  "Podoplanin+ PDGFRA+ MSCs" = "#A6611A",
  "HLA-DR+ MSCs"             = "#D95F02",
  "Nidogen+ CD146+ MSCs"     = "#A50F15",

  "Uncharacterized"          = "#B3B3B3"

)

metadata(spe)$celltype_colors <- celltype_colors

#==============================================================================
# SUMMARY
#==============================================================================

cat(
  "Annotated cell types:\n"
)

print(
  table(spe$celltype)
)

#==============================================================================
# SAVE
#==============================================================================

saveRDS(
  spe,
  "results/spe_annotated.rds"
)

cat(
  "Saved: results/spe_annotated.rds\n"
)

cat(
  "\n=== CELL ANNOTATION COMPLETE ===\n"
)
