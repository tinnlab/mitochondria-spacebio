# =============================================================================
# GLDS-402 Single-Cell RNA-seq Preprocessing (Femur Bone Marrow)
# =============================================================================
#
# Description:
#   This script preprocesses single-cell RNA-seq data from NASA GeneLab
#   dataset GLDS-402 (Femur bone marrow from mice exposed to spaceflight).
#
# Author: JangKeun Kim (jak4013@med.cornell.edu)
# Affiliation: Institute of Computational Biomedicine, Weill Cornell Medicine
# Date: August 2022
#
# Data Source:
#   - GLDS-402: https://genelab-data.ndc.nasa.gov/genelab/accession/GLDS-402/
#
# Experimental Design:
#   - Conditions: Flight (FLT) vs Ground Control (GC)
#   - Age groups: Young (YNG) vs Old (OLD)
#   - Tissue: Bone marrow from femur
#
# Input:
#   - CellRanger count matrix outputs
#
# Output:
#   - Preprocessed and annotated Seurat objects
#
# =============================================================================

# -----------------------------------------------------------------------------
# 1. Load Required Libraries
# -----------------------------------------------------------------------------

# Core Seurat packages
library(Seurat)
library(SeuratWrappers)
library(SeuratDisk)

# ATAC-seq support (for multiome if applicable)
library(Signac)
library(GenomicRanges)

# Visualization
library(ggplot2)
library(patchwork)

# Data manipulation
library(dplyr)
library(tidyr)
library(data.table)

# Set random seed for reproducibility
set.seed(1234)

# -----------------------------------------------------------------------------
# 2. Configuration
# -----------------------------------------------------------------------------

# Paths (modify for your environment)
RAW_DATA_DIR <- "data/raw"
PROCESSED_DIR <- "data/processed"
OUTPUT_DIR <- "results/figures/scRNAseq"

# Create directories
dir.create(PROCESSED_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Define sample information for GLDS-402 (Femur)
glds402_samples <- data.frame(
  sample_id = c(
    "Femur_BM_FLT_LAR_OLD_FO1", "Femur_BM_FLT_LAR_OLD_FO4",
    "Femur_BM_FLT_LAR_OLD_FO6", "Femur_BM_FLT_LAR_OLD_FO9",
    "Femur_BM_FLT_LAR_YNG_FY1", "Femur_BM_FLT_LAR_YNG_FY4",
    "Femur_BM_FLT_LAR_YNG_FY6", "Femur_BM_FLT_LAR_YNG_FY9",
    "Femur_BM_GC_LAR_OLD_GO1", "Femur_BM_GC_LAR_OLD_GO4",
    "Femur_BM_GC_LAR_OLD_GO6", "Femur_BM_GC_LAR_OLD_GO9",
    "Femur_BM_GC_LAR_YNG_GY1", "Femur_BM_GC_LAR_YNG_GY4",
    "Femur_BM_GC_LAR_YNG_GY6", "Femur_BM_GC_LAR_YNG_GY9"
  ),
  stringsAsFactors = FALSE
)

# Parse sample metadata from sample IDs
glds402_samples <- glds402_samples %>%
  mutate(
    tissue = "Femur_BM",
    condition = ifelse(grepl("FLT", sample_id), "Flight", "Ground_Control"),
    age = ifelse(grepl("OLD", sample_id), "Old", "Young"),
    dataset = "GLDS-402"
  )

# -----------------------------------------------------------------------------
# 3. Function Definitions
# -----------------------------------------------------------------------------

#' Load CellRanger output and create Seurat object
#'
#' @param sample_id Sample identifier
#' @param data_dir Directory containing CellRanger output
#' @return Seurat object
load_cellranger_sample <- function(sample_id, data_dir) {
  cat(sprintf("Loading %s...\n", sample_id))

  # Path to filtered feature barcode matrix
  matrix_dir <- file.path(data_dir, sample_id, "outs", "filtered_feature_bc_matrix")

  # Read 10X data
  data <- Read10X(data.dir = matrix_dir)

  # Create Seurat object
  seurat_obj <- CreateSeuratObject(
    counts = data,
    project = sample_id,
    min.cells = 3,
    min.features = 200
  )

  # Add sample ID to metadata
  seurat_obj$sample_id <- sample_id

  return(seurat_obj)
}

#' Run standard QC filtering
#'
#' @param seurat_obj Seurat object
#' @param min_features Minimum number of genes per cell
#' @param max_features Maximum number of genes per cell
#' @param max_mt_percent Maximum mitochondrial percentage
#' @return Filtered Seurat object
run_qc_filtering <- function(seurat_obj,
                              min_features = 200,
                              max_features = 5000,
                              max_mt_percent = 20) {

  # Calculate mitochondrial percentage
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-")

  # Calculate ribosomal percentage
  seurat_obj[["percent.ribo"]] <- PercentageFeatureSet(seurat_obj, pattern = "^Rp[sl]")

  # Apply filters
  seurat_obj <- subset(
    seurat_obj,
    subset = nFeature_RNA > min_features &
             nFeature_RNA < max_features &
             percent.mt < max_mt_percent
  )

  return(seurat_obj)
}

#' Run standard Seurat preprocessing workflow
#'
#' @param seurat_obj Seurat object
#' @return Preprocessed Seurat object
run_preprocessing <- function(seurat_obj) {

  # Normalize using SCTransform
  seurat_obj <- SCTransform(
    seurat_obj,
    vars.to.regress = "percent.mt",
    verbose = FALSE
  )

  # PCA
  seurat_obj <- RunPCA(seurat_obj, verbose = FALSE)

  # UMAP
  seurat_obj <- RunUMAP(seurat_obj, dims = 1:30, verbose = FALSE)

  # Clustering
  seurat_obj <- FindNeighbors(seurat_obj, dims = 1:30, verbose = FALSE)
  seurat_obj <- FindClusters(seurat_obj, resolution = 0.5, verbose = FALSE)

  return(seurat_obj)
}

# -----------------------------------------------------------------------------
# 4. Process GLDS-402 (Femur Bone Marrow)
# -----------------------------------------------------------------------------

cat("=== Processing GLDS-402 (Femur Bone Marrow) ===\n")

# Load all samples
glds402_objects <- list()

for (i in 1:nrow(glds402_samples)) {
  sample_info <- glds402_samples[i, ]

  # Load data
  obj <- load_cellranger_sample(
    sample_id = sample_info$sample_id,
    data_dir = file.path(RAW_DATA_DIR, "GLDS-402")
  )

  # Add metadata
  obj$tissue <- sample_info$tissue
  obj$condition <- sample_info$condition
  obj$age <- sample_info$age
  obj$dataset <- sample_info$dataset

  # Run QC
  obj <- run_qc_filtering(obj)

  glds402_objects[[sample_info$sample_id]] <- obj
}

# Merge all samples
cat("Merging GLDS-402 samples...\n")
glds402_merged <- merge(
  glds402_objects[[1]],
  y = glds402_objects[2:length(glds402_objects)],
  add.cell.ids = glds402_samples$sample_id,
  project = "GLDS-402"
)

# Run preprocessing
cat("Running preprocessing for GLDS-402...\n")
glds402_merged <- run_preprocessing(glds402_merged)

# Generate QC plots
pdf(file.path(OUTPUT_DIR, "GLDS402_QC_plots.pdf"), width = 12, height = 8)

# Violin plots
print(VlnPlot(glds402_merged,
              features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
              group.by = "sample_id",
              pt.size = 0) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)))

# UMAP by condition
print(DimPlot(glds402_merged, group.by = "condition",
              cols = c("Flight" = "firebrick3", "Ground_Control" = "navy")))

# UMAP by age
print(DimPlot(glds402_merged, group.by = "age",
              cols = c("Old" = "orange", "Young" = "purple")))

# UMAP by cluster
print(DimPlot(glds402_merged, label = TRUE))

dev.off()

# Save processed object
cat("Saving GLDS-402 Seurat object...\n")
saveRDS(glds402_merged, file.path(PROCESSED_DIR, "GLDS402_seurat.rds"))

# -----------------------------------------------------------------------------
# 5. Summary Statistics
# -----------------------------------------------------------------------------

cat("\n=== Summary Statistics ===\n")

cat("\nGLDS-402 (Femur):\n")
cat(sprintf("  Total cells: %d\n", ncol(glds402_merged)))
cat(sprintf("  Cells per condition:\n"))
print(table(glds402_merged$condition))
cat(sprintf("  Cells per age:\n"))
print(table(glds402_merged$age))

# -----------------------------------------------------------------------------
# 6. Session Information
# -----------------------------------------------------------------------------

cat("\n=== Preprocessing Complete ===\n")
cat("\n=== Session Info ===\n")
sessionInfo()
