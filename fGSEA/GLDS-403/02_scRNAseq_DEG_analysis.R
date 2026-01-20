# =============================================================================
# GLDS-403 Single-Cell RNA-seq Differential Expression Analysis
# =============================================================================
#
# Description:
#   This script performs differential gene expression analysis on preprocessed
#   single-cell RNA-seq data from GLDS-403 (Humerus bone marrow). Analysis is
#   performed for each cell type separately, comparing Flight vs Ground Control.
#
# Author: JangKeun Kim (jak4013@med.cornell.edu)
# Affiliation: Institute of Computational Biomedicine, Weill Cornell Medicine
# Date: March 2024
#
# Data Source:
#   - GLDS-403: https://genelab-data.ndc.nasa.gov/genelab/accession/GLDS-403/
#
# Input:
#   - Preprocessed Seurat objects with cell type annotations
#
# Output:
#   - Differential expression results per cell type
#   - Volcano plots and visualization
#
# =============================================================================

# -----------------------------------------------------------------------------
# 1. Load Required Libraries
# -----------------------------------------------------------------------------

# Core Seurat packages
library(Seurat)
library(SeuratWrappers)
library(SeuratDisk)

# ATAC support
library(Signac)
library(GenomicRanges)

# Visualization
library(ggplot2)
library(patchwork)
library(ggrepel)
library(pheatmap)

# Data manipulation
library(dplyr)
library(tidyr)
library(data.table)

# Set random seed
set.seed(1234)

# -----------------------------------------------------------------------------
# 2. Configuration
# -----------------------------------------------------------------------------

# Paths
PROCESSED_DIR <- "data/processed"
OUTPUT_DIR <- "results/figures/scRNAseq"

# Create output directories
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 3. Load Preprocessed Data
# -----------------------------------------------------------------------------

cat("Loading preprocessed Seurat objects...\n")

# Load GLDS-403 (Humerus) - assumes cell type annotation has been performed
seurat_obj <- readRDS(file.path(PROCESSED_DIR, "GLDS403_annotated.rds"))

# Print available cell types
cat("Available cell types:\n")
print(table(seurat_obj$celltype))

# Get unique cell types
cell_list <- unique(seurat_obj$celltype)

cat(sprintf("\nWill analyze %d cell types\n", length(cell_list)))

# -----------------------------------------------------------------------------
# 4. Subset by Cell Type
# -----------------------------------------------------------------------------

cat("\nSubsetting by cell type...\n")

# Create separate Seurat objects for each cell type
Idents(seurat_obj) <- "celltype"

cell_type_objects <- list()
for (cell_type in cell_list) {
  cell_type_obj <- subset(seurat_obj, idents = cell_type)
  cat(sprintf("  %s: %d cells\n", cell_type, ncol(cell_type_obj)))
  cell_type_objects[[cell_type]] <- cell_type_obj
}

# Add "all" category (pseudo-bulk of all cells)
cell_type_objects[["all_cells"]] <- seurat_obj
all_list <- c("all_cells", cell_list)

# -----------------------------------------------------------------------------
# 5. Differential Expression Analysis Functions
# -----------------------------------------------------------------------------

#' Run differential expression analysis for Flight vs Ground Control
#'
#' @param seurat_obj Seurat object
#' @param ident1 First identity (condition)
#' @param ident2 Second identity (condition)
#' @return Data frame with DEG results
run_deg_analysis <- function(seurat_obj, ident1 = "Flight", ident2 = "Ground_Control") {

  # Set identity to condition
  Idents(seurat_obj) <- "condition"

  # Set default assay to SCT
  DefaultAssay(seurat_obj) <- "SCT"

  # Run FindMarkers
  markers <- FindMarkers(
    seurat_obj,
    ident.1 = ident1,
    ident.2 = ident2,
    test.use = "wilcox",  # Wilcoxon rank sum test
    min.pct = 0.1,        # At least 10% of cells express the gene
    logfc.threshold = 0.1 # Log fold change threshold
  )

  # Add gene names as column
  markers$gene <- rownames(markers)
  markers <- markers %>%
    arrange(p_val_adj) %>%
    mutate(
      significance = case_when(
        p_val_adj < 0.05 & abs(avg_log2FC) > 0.5 ~ "Significant",
        TRUE ~ "Not Significant"
      )
    )

  return(markers)
}

#' Generate volcano plot
#'
#' @param deg_results DEG results data frame
#' @param title Plot title
#' @return ggplot object
create_volcano_plot <- function(deg_results, title = "") {

  # Create volcano plot
  p <- ggplot(deg_results, aes(x = avg_log2FC, y = -log10(p_val))) +
    geom_point(aes(color = significance), alpha = 0.6, size = 2) +
    scale_color_manual(
      values = c("Significant" = "firebrick3", "Not Significant" = "grey60")
    ) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed", color = "grey40") +
    geom_text_repel(
      data = deg_results %>%
        filter(p_val_adj < 0.05 & abs(avg_log2FC) > 0.5) %>%
        head(20),
      aes(label = gene),
      size = 3,
      max.overlaps = 20
    ) +
    theme_classic(base_size = 14) +
    labs(
      title = title,
      subtitle = "Flight vs Ground Control",
      x = "log2 Fold Change",
      y = "-log10(p-value)"
    ) +
    theme(legend.position = "bottom")

  return(p)
}

# -----------------------------------------------------------------------------
# 6. Run DEG Analysis for Each Cell Type
# -----------------------------------------------------------------------------

cat("\nRunning differential expression analysis...\n")

deg_results_all <- list()

for (sample_name in all_list) {
  cat(sprintf("  Processing %s...\n", sample_name))

  obj <- cell_type_objects[[sample_name]]

  # Check if both conditions are present
  condition_counts <- table(obj$condition)

  if (length(condition_counts) < 2) {
    cat(sprintf("    Skipping - only one condition present\n"))
    next
  }

  if (min(condition_counts) < 10) {
    cat(sprintf("    Skipping - too few cells in one condition\n"))
    next
  }

  # Run DEG analysis
  tryCatch({
    deg_results <- run_deg_analysis(obj)

    # Save results
    write.csv(
      deg_results,
      file.path(OUTPUT_DIR, paste0("GLDS403_DEG_", sample_name, "_Flight_vs_GC.csv")),
      row.names = FALSE
    )

    # Store results
    deg_results$cell_type <- sample_name
    deg_results_all[[sample_name]] <- deg_results

    # Create volcano plot
    p <- create_volcano_plot(deg_results, title = paste("GLDS-403:", sample_name))
    ggsave(
      file.path(OUTPUT_DIR, paste0("GLDS403_volcano_", sample_name, ".pdf")),
      plot = p,
      width = 8, height = 8
    )

    # Print summary
    n_sig <- sum(deg_results$significance == "Significant", na.rm = TRUE)
    n_up <- sum(deg_results$significance == "Significant" &
                  deg_results$avg_log2FC > 0, na.rm = TRUE)
    n_down <- sum(deg_results$significance == "Significant" &
                    deg_results$avg_log2FC < 0, na.rm = TRUE)
    cat(sprintf("    Found %d significant DEGs (%d up, %d down)\n",
                n_sig, n_up, n_down))

  }, error = function(e) {
    cat(sprintf("    Error: %s\n", e$message))
  })
}

# -----------------------------------------------------------------------------
# 7. Combine and Summarize Results
# -----------------------------------------------------------------------------

cat("\nCombining results...\n")

# Combine all DEG results
all_deg <- bind_rows(deg_results_all)

# Save combined results
write.csv(
  all_deg,
  file.path(OUTPUT_DIR, "GLDS403_DEG_all_cell_types_combined.csv"),
  row.names = FALSE
)

# Create summary table
deg_summary <- all_deg %>%
  group_by(cell_type) %>%
  summarise(
    total_genes_tested = n(),
    significant_genes = sum(significance == "Significant", na.rm = TRUE),
    upregulated = sum(significance == "Significant" & avg_log2FC > 0, na.rm = TRUE),
    downregulated = sum(significance == "Significant" & avg_log2FC < 0, na.rm = TRUE)
  )

write.csv(
  deg_summary,
  file.path(OUTPUT_DIR, "GLDS403_DEG_summary_by_cell_type.csv"),
  row.names = FALSE
)

print(deg_summary)

# -----------------------------------------------------------------------------
# 8. Create Summary Heatmap of Top DEGs
# -----------------------------------------------------------------------------

cat("\nGenerating summary heatmap...\n")

# Get top DEGs across all cell types
top_degs <- all_deg %>%
  filter(significance == "Significant") %>%
  group_by(gene) %>%
  summarise(
    n_cell_types = n(),
    mean_log2FC = mean(avg_log2FC),
    min_pval = min(p_val_adj)
  ) %>%
  arrange(min_pval) %>%
  head(50)

# Create log2FC matrix for heatmap
deg_matrix <- all_deg %>%
  filter(gene %in% top_degs$gene) %>%
  select(gene, cell_type, avg_log2FC) %>%
  pivot_wider(names_from = cell_type, values_from = avg_log2FC) %>%
  tibble::column_to_rownames("gene")

# Replace NA with 0
deg_matrix[is.na(deg_matrix)] <- 0

# Generate heatmap
if (nrow(deg_matrix) > 0 && ncol(deg_matrix) > 0) {
  pdf(file.path(OUTPUT_DIR, "GLDS403_DEG_top50_heatmap.pdf"), width = 12, height = 15)
  pheatmap(
    deg_matrix,
    color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
    breaks = seq(-2, 2, length.out = 101),
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    fontsize_row = 8,
    main = "GLDS-403: Top 50 DEGs Across Cell Types\n(Flight vs Ground Control)"
  )
  dev.off()
}

# -----------------------------------------------------------------------------
# 9. Session Information
# -----------------------------------------------------------------------------

cat("\n=== DEG Analysis Complete ===\n")
cat(sprintf("Results saved to: %s\n", OUTPUT_DIR))

cat("\n=== Session Info ===\n")
sessionInfo()
