###############################################################################
# IMC ANALYSIS WORKFLOW
# Author: Mona Synnove Bjune
# Script: 01_data_import_and_qc.R
# Last updated: 2026-11-03
#
# Purpose:
# Import imaging mass cytometry (IMC) data generated with Steinbock,
# perform quality control, and create diagnostic visualizations prior
# to downstream clustering and spatial analyses.
#
# Input:
# - Steinbock output files
# - Sample metadata table
#
# Output:
# - Filtered SingleCellExperiment object
# - Quality control figures
# - Processed objects for downstream analyses
###############################################################################

#==============================================================================
# LOAD PACKAGES
#==============================================================================

library(readr)
library(SingleCellExperiment)
library(SpatialExperiment)
library(imcRtools)
library(scuttle)
library(scater)
library(ggplot2)
library(dplyr)
library(cytomapper)

#==============================================================================
# PROJECT DIRECTORIES
#==============================================================================

data_dir <- "data"
figure_dir <- "figures"
results_dir <- "results"

dir.create(figure_dir, showWarnings = FALSE)
dir.create(results_dir, showWarnings = FALSE)

#==============================================================================
# LOAD DATA
#==============================================================================

# Example code for loading Steinbock output
# Uncomment and modify paths when using raw data

# spe <- read_steinbock(
#   file.path(data_dir, "steinbock_output"),
#   intensities_folder = "intensities",
#   regionprops_folder = "regionprops",
#   graphs_folder = NULL,
#   extract_cellid_from = "Object",
#   extract_coords_from = c("centroid-1", "centroid-0"),
#   image_file = "images.csv",
#   panel_file = "panel.csv",
#   return_as = "spe"
# )

# Load previously saved objects

spe <- readRDS(file.path(results_dir, "spe.rds"))
images <- readRDS(file.path(results_dir, "images.rds"))
masks <- readRDS(file.path(results_dir, "masks.rds"))

cat("=== DATA LOADED ===\n")
cat("Cells:", ncol(spe), "\n")
cat("Markers:", nrow(spe), "\n")

#==============================================================================
# LOAD METADATA
#==============================================================================

meta <- read_csv(file.path(data_dir, "metadata.csv"))

spe$condition <- meta$Condition[
  match(spe$sample_id, meta$Sample_ID)
]

spe$patient_id <- meta$Patient_ID[
  match(spe$sample_id, meta$Sample_ID)
]

spe$roi <- meta$ROI[
  match(spe$sample_id, meta$Sample_ID)
]

cat("\n=== METADATA LOADED ===\n")
cat("Conditions:",
    paste(unique(spe$condition), collapse = ", "),
    "\n")

#==============================================================================
# QUALITY CONTROL
#==============================================================================

cat("\n=== QUALITY CONTROL ===\n")

# Calculate QC metrics

spe <- addPerCellQC(spe)

# Log-transformed cell area

colData(spe)$logarea <- log1p(colData(spe)$area)

# QC summaries

print(
  summary(
    colData(spe)[, c("sum", "detected", "logarea", "area")]
  )
)

#==============================================================================
# Diagnostic plots
#==============================================================================

p1 <- plotObsQC(
  spe,
  plot_type = "scatter",
  x_metric = "sum",
  y_metric = "logarea"
) +
  ggtitle("Sum intensity vs cell area")

p2 <- plotObsQC(
  spe,
  plot_type = "scatter",
  x_metric = "sum",
  y_metric = "detected"
) +
  ggtitle("Sum intensity vs detected markers")

p3 <- plotObsQC(
  spe,
  plot_type = "scatter",
  x_metric = "logarea",
  y_metric = "detected"
) +
  ggtitle("Cell area vs detected markers")

png(
  file.path(figure_dir, "qc_diagnostic_plots.png"),
  width = 14,
  height = 5,
  units = "in",
  res = 200
)

print(p1 + p2 + p3)

dev.off()

#==============================================================================
# Cell area distribution
#==============================================================================

plotObsQC(
  spe,
  plot_type = "histogram",
  x_metric = "logarea"
)

#==============================================================================
# Example filtering threshold
#==============================================================================

# Thresholds should be adjusted based on dataset-specific
# quality control assessment.

keep_cells <- colData(spe)$logarea < 5.5

spe <- spe[, keep_cells]

cat("Cells after filtering:", ncol(spe), "\n")

#==============================================================================
# EXPRESSION TRANSFORMATION
#==============================================================================

assay(spe, "exprs") <- asinh(counts(spe) / 1)

#==============================================================================
# SAVE PROCESSED OBJECTS
#==============================================================================

saveRDS(
  spe,
  file.path(results_dir, "spe_qc.rds")
)

saveRDS(
  images,
  file.path(results_dir, "images.rds")
)

saveRDS(
  masks,
  file.path(results_dir, "masks.rds")
)
