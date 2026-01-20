# =============================================================================
# Inspiration4 ATAC-seq Analysis: Mitochondrial Transcription Factors
# =============================================================================
#
# Description:
#   This script analyzes chromatin accessibility (ATAC-seq) data from the
#   Inspiration4 mission to identify changes in mitochondrial-related
#   transcription factor motifs across different timepoints (pre-flight,
#   immediately post-flight, and long-term recovery).
#
# Author: JangKeun Kim (jak4013@med.cornell.edu)
# Affiliation: Institute of Computational Biomedicine, Weill Cornell Medicine
# Date: September 2024
#
# Input:
#   - Seurat object with ATAC-seq data and ChromVAR motif analysis
#   - Motif ID to TF name mapping file
#
# Output:
#   - Dot plots showing chromatin accessibility for mitochondrial TF motifs
#   - Differential accessibility analysis results
#
# =============================================================================

# -----------------------------------------------------------------------------
# 1. Load Required Libraries
# -----------------------------------------------------------------------------

# Core Seurat packages for single-cell analysis
library(Seurat)
library(SeuratWrappers)
library(SeuratDisk)

# ATAC-seq specific packages
library(Signac)
library(GenomicRanges)

# Visualization
library(ggplot2)
library(patchwork)
library(ggrepel)
library(ggpubr)

# Data manipulation
library(dplyr)
library(tidyr)
library(stringr)

# Genome annotations
library(EnsDb.Hsapiens.v86)
library(BSgenome.Hsapiens.UCSC.hg38)

# Motif analysis
library(TFBSTools)
library(JASPAR2020)

# Parallel processing
library(BiocParallel)
register(SerialParam())

# Set random seed for reproducibility
set.seed(1234)

# Set ggplot theme
theme_set(theme_classic(base_size = 20))

# -----------------------------------------------------------------------------
# 2. Configuration and Parameters
# -----------------------------------------------------------------------------

# Define input/output directories (modify these paths for your system)
INPUT_DIR <- "data/processed"
OUTPUT_DIR <- "results/figures/ATAC"

# Create output directory if it doesn't exist
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 3. Define Mitochondrial Transcription Factor Gene Sets
# -----------------------------------------------------------------------------

# Mitochondrial Biogenesis TFs
# These transcription factors are involved in mitochondrial biogenesis and
# are known regulators of mitochondrial gene expression
mt_biogenesis <- c(
  "CREB1", "ATF2",                           # CREB family
  "PPARA", "PPARD", "PPARG",                 # PPARs - lipid metabolism
  "ESRRA", "ESRRB", "ESRRG",                 # Estrogen-related receptors
  "SREBP1",                                   # Sterol regulatory element
  "GABPA",                                    # GA-binding protein
  "YY1",                                      # Yin Yang 1
  "RNRA", "HNF4A", "TFEB",                   # Other key regulators
  "MEF2A", "MEF2B", "MEF2C", "MEF2D",        # MEF2 family
  "NRF1", "NFE2L2",                          # Nuclear respiratory factors
  "FOXO1", "FOXP3",                          # Forkhead box proteins
  "MYC",                                      # c-Myc
  "HIF1A", "ARNT", "EPAS1", "HIF3A"          # Hypoxia-inducible factors
)

# Antioxidant Response TFs
# These TFs regulate antioxidant gene expression and protect against oxidative stress
antioxidant <- c(
  "NRF1", "NFE2L2",                           # NRF family
  "FOXO1", "FOXO3", "FOXO4",                 # FOXO family
  "ETS1",                                     # ETS transcription factor
  "MAFF", "MAFG", "MAFK"                     # Small MAF proteins
)

# Mitochondrial Stress Response TFs
# These TFs are activated in response to mitochondrial dysfunction
mt_stress <- c(
  "DDIT3", "CEBPB",                          # C/EBP family
  "JUN", "FOS", "CREBBP",                    # AP-1 complex components
  "ATF3", "ATF4", "ATF5",                    # ATF family - UPRmt
  "HSF1", "HSF2", "HSF3",                    # Heat shock factors
  "CHCHD2",                                   # Mitochondrial protein
  "XBP1",                                     # ER stress response
  "NFKB1", "NFKB2", "RELA", "RELB",          # NF-kB family
  "IRF3", "IRF7", "IRF9"                     # Interferon regulatory factors
)

# -----------------------------------------------------------------------------
# 4. Load and Prepare Data
# -----------------------------------------------------------------------------

# Load Seurat object with ChromVAR motif analysis
# Note: This object should contain ATAC-seq data processed with Signac
# and ChromVAR motif deviation scores
cat("Loading Seurat object...\n")
seurat_obj <- readRDS(file.path(INPUT_DIR, "i4_atac_chromvar.rds"))

# Load motif ID to TF name mapping
# This maps JASPAR motif IDs (e.g., MA0004.1) to TF names (e.g., Arnt)
id_to_name <- read.csv(file.path(INPUT_DIR, "motif_id_to_name.csv"))
colnames(id_to_name)[1] <- 'motif'

# -----------------------------------------------------------------------------
# 5. Add Metadata Annotations
# -----------------------------------------------------------------------------

# Standardize cell type names (remove spaces for compatibility)
seurat_obj$predicted.id <- case_when(
  seurat_obj$celltype == 'CD4 T' ~ 'CD4_T',
  seurat_obj$celltype == 'CD8 T' ~ 'CD8_T',
  seurat_obj$celltype == 'other T' ~ 'other_T',
  seurat_obj$celltype == 'CD14 Mono' ~ 'CD14_Mono',
  seurat_obj$celltype == 'CD16 Mono' ~ 'CD16_Mono',
  TRUE ~ seurat_obj$celltype
)

# Create timepoint labels with mission day notation
# L-X = X days before launch, R+X = X days after return
seurat_obj$Timepoint <- case_when(
  seurat_obj$timepoint == 'June 2021' ~ 'L-92',
  seurat_obj$timepoint == 'August 2021' ~ 'L-44',
  seurat_obj$timepoint == 'September Pre-launch' ~ 'L-3',
  seurat_obj$timepoint == 'September Post-launch' ~ 'R+1',
  seurat_obj$timepoint == 'November 2021' ~ 'R+45',
  TRUE ~ 'R+82'
)

# Create simplified timepoint categories for analysis
seurat_obj$tp <- case_when(
  seurat_obj$timepoint %in% c('June 2021', 'August 2021', 'September Pre-launch') ~ 'Pre-flight',
  seurat_obj$timepoint == 'September Post-launch' ~ 'R+1',
  seurat_obj$timepoint == 'November 2021' ~ 'R+45',
  TRUE ~ 'R+82'
)

# -----------------------------------------------------------------------------
# 6. Subset by Cell Type
# -----------------------------------------------------------------------------

# Define cell types to analyze
cell_list <- c("CD4_T", "CD8_T", "other_T", "B", "NK",
               "CD14_Mono", "CD16_Mono", "DC", "other")

# Create Seurat objects for each cell type
cat("Subsetting by cell type...\n")
Idents(seurat_obj) <- 'predicted.id'

cell_type_objects <- list()
for (cell_type in cell_list) {
  cell_type_objects[[cell_type]] <- subset(seurat_obj, idents = cell_type)
  cat(sprintf("  %s: %d cells\n", cell_type, ncol(cell_type_objects[[cell_type]])))
}

# Add PBMC (all cells) to the analysis list
cell_type_objects[["pbmc"]] <- seurat_obj
all_list <- c("pbmc", cell_list)

# -----------------------------------------------------------------------------
# 7. Filter Motifs by TF Categories
# -----------------------------------------------------------------------------

# Get motif IDs for each TF category
id_to_name_mt_biogenesis <- id_to_name %>%
  dplyr::filter(name %in% mt_biogenesis)

id_to_name_antioxidant <- id_to_name %>%
  dplyr::filter(name %in% antioxidant)

id_to_name_mt_stress <- id_to_name %>%
  dplyr::filter(name %in% mt_stress)

cat(sprintf("Found %d biogenesis, %d antioxidant, %d stress motifs\n",
            nrow(id_to_name_mt_biogenesis),
            nrow(id_to_name_antioxidant),
            nrow(id_to_name_mt_stress)))

# -----------------------------------------------------------------------------
# 8. Generate Dot Plots for Each Cell Type
# -----------------------------------------------------------------------------

cat("Generating dot plots...\n")

for (sample_name in all_list) {
  cat(sprintf("  Processing %s...\n", sample_name))

  # Get the Seurat object for this sample
  obj <- cell_type_objects[[sample_name]]

  # Set identity and assay
  Idents(obj) <- 'tp'
  DefaultAssay(obj) <- 'chromvar'

  # --- Mitochondrial Biogenesis TFs ---
  p_biogenesis <- DotPlot(
    object = obj,
    features = id_to_name_mt_biogenesis$motif
  ) +
    theme(
      text = element_text(size = 15),
      axis.text.x = element_text(size = 15),
      axis.text.y = element_text(size = 15)
    ) +
    coord_flip() +
    scale_x_discrete(labels = id_to_name_mt_biogenesis$name) +
    xlab('Motif') +
    ylab('Timepoint') +
    scale_color_gradient2(
      low = "navy",
      mid = "white",
      high = "firebrick3",
      midpoint = 0
    ) +
    ggtitle("Mitochondrial Biogenesis TFs")

  # Save plots
  ggsave(
    file.path(OUTPUT_DIR, paste0(sample_name, "_mt_biogenesis.pdf")),
    plot = p_biogenesis,
    width = 8, height = 6, dpi = 300
  )

  # --- Antioxidant Response TFs ---
  p_antioxidant <- DotPlot(
    object = obj,
    features = id_to_name_antioxidant$motif
  ) +
    theme(
      text = element_text(size = 15),
      axis.text.x = element_text(size = 15),
      axis.text.y = element_text(size = 15)
    ) +
    coord_flip() +
    scale_x_discrete(labels = id_to_name_antioxidant$name) +
    xlab('Motif') +
    ylab('Timepoint') +
    scale_color_gradient2(
      low = "navy",
      mid = "white",
      high = "firebrick3",
      midpoint = 0
    ) +
    ggtitle("Antioxidant Response TFs")

  ggsave(
    file.path(OUTPUT_DIR, paste0(sample_name, "_antioxidant.pdf")),
    plot = p_antioxidant,
    width = 8, height = 6, dpi = 300
  )

  # --- Mitochondrial Stress Response TFs ---
  p_stress <- DotPlot(
    object = obj,
    features = id_to_name_mt_stress$motif
  ) +
    theme(
      text = element_text(size = 15),
      axis.text.x = element_text(size = 15),
      axis.text.y = element_text(size = 15)
    ) +
    coord_flip() +
    scale_x_discrete(labels = id_to_name_mt_stress$name) +
    xlab('Motif') +
    ylab('Timepoint') +
    scale_color_gradient2(
      low = "navy",
      mid = "white",
      high = "firebrick3",
      midpoint = 0
    ) +
    ggtitle("Mitochondrial Stress Response TFs")

  ggsave(
    file.path(OUTPUT_DIR, paste0(sample_name, "_mt_stress.pdf")),
    plot = p_stress,
    width = 8, height = 6, dpi = 300
  )
}

# -----------------------------------------------------------------------------
# 9. Session Information
# -----------------------------------------------------------------------------

cat("\n=== Session Info ===\n")
sessionInfo()
