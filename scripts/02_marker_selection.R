###############################################################################
# IMC ANALYSIS WORKFLOW
# Author: Mona Synnove Bjune
# Script: 02_marker_selection.R
# Last updated: 2026-11-03
#
# Purpose:
# Select markers for downstream dimensionality reduction and clustering.
#
# Input:
# - QC-filtered SingleCellExperiment object
#
# Output:
# - Updated SingleCellExperiment object with marker selection metadata
###############################################################################

#==============================================================================
# LOAD PACKAGES
#==============================================================================

library(SingleCellExperiment)

#==============================================================================
# LOAD DATA
#==============================================================================

spe <- readRDS("results/spe_qc.rds")

cat("=== MARKER SELECTION ===\n")

#==============================================================================
# INSPECT AVAILABLE MARKERS
#==============================================================================

cat("Available markers:\n")
print(rownames(spe))

#==============================================================================
# MARKER SELECTION
#==============================================================================

# Exclude DNA channels and selected markers not used for clustering

rowData(spe)$use_channel <- !grepl(
  paste(
    c(
      "191Ir_DNA",
      "193Ir_DNA",
      "115In_CD20",
      "155Gd_FoxP3",
      "172Yb_EpCAM",
      "158Gd_E-cadherin",
      "168Er_TenasinC"
    ),
    collapse = "|"
  ),
  rownames(spe)
)

#==============================================================================
# SUMMARY
#==============================================================================

cat(
  "Markers used for analysis:",
  sum(rowData(spe)$use_channel),
  "\n"
)

cat(
  "Excluded markers:\n"
)

print(
  rownames(spe)[!rowData(spe)$use_channel]
)

#==============================================================================
# SAVE
#==============================================================================

saveRDS(
  spe,
  "results/spe_marker_selection.rds"
)
