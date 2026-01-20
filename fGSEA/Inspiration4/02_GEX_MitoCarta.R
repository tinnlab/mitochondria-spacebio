# =============================================================================
# Inspiration4 Gene Expression Analysis: MitoCarta Pathways
# =============================================================================
#
# Description:
#   This script analyzes gene expression data from the Inspiration4 mission
#   focusing on mitochondrial genes using the MitoCarta database. It performs
#   differential expression analysis and gene set enrichment analysis (GSEA)
#   for mitochondrial pathways.
#
# Author: JangKeun Kim (jak4013@med.cornell.edu)
# Affiliation: Institute of Computational Biomedicine, Weill Cornell Medicine
# Date: September 2024
#
# Input:
#   - Normalized gene expression count matrix
#   - Sample metadata with timepoint information
#   - MitoCarta pathway gene sets (GMT format)
#
# Output:
#   - Differential expression results
#   - GSEA enrichment results for mitochondrial pathways
#   - Heatmaps and volcano plots
#
# =============================================================================

# -----------------------------------------------------------------------------
# 1. Load Required Libraries
# -----------------------------------------------------------------------------

# Visualization
library(ggplot2)
library(pheatmap)
library(ggrepel)
library(ggthemes)
library(ggtext)
library(ggpubr)
library(RColorBrewer)

# Data manipulation
library(dplyr)
library(tidyr)
library(tidyverse)
library(stringr)
library(forcats)

# Differential expression and pathway analysis
library(DESeq2)
library(fgsea)

# Set random seed for reproducibility
set.seed(1234)

# -----------------------------------------------------------------------------
# 2. Configuration and Parameters
# -----------------------------------------------------------------------------
# Configure paths (modify for your environment)
INPUT_DIR <- "data/processed"
OUTPUT_DIR <- "results/figures/GEX"
PATHWAY_DIR <- "data/pathways"

# Create output directories
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Define color palettes
myPalette <- colorRampPalette(rev(brewer.pal(11, "Spectral")))
sc <- scale_colour_gradientn(colours = myPalette(20))

# -----------------------------------------------------------------------------
# 3. Load Data
# -----------------------------------------------------------------------------

cat("Loading data...\n")

# Load count matrix (genes x samples)
count_matrix <- read.csv(
  file.path(INPUT_DIR, "i4_gex_counts.csv"),
  row.names = 1
)

# Load sample metadata
sample_metadata <- read.csv(
  file.path(INPUT_DIR, "i4_sample_metadata.csv"),
  row.names = 1
)

# Load MitoCarta pathway gene sets
# These are custom pathway definitions based on MitoCarta 3.0
mitocarta_pathways <- gmtPathways(file.path(PATHWAY_DIR, "MitoCarta3.0_MitoPathways.gmt"))

cat(sprintf("Loaded %d genes, %d samples, %d pathways\n",
            nrow(count_matrix),
            ncol(count_matrix),
            length(mitocarta_pathways)))

# -----------------------------------------------------------------------------
# 4. Prepare DESeq2 Object
# -----------------------------------------------------------------------------

cat("Setting up DESeq2 analysis...\n")

# Ensure metadata and count matrix are aligned
sample_metadata <- sample_metadata[colnames(count_matrix), ]

# Add timepoint categories
sample_metadata$Timepoint <- case_when(
  sample_metadata$timepoint %in% c('June 2021', 'August 2021', 'September Pre-launch') ~ 'Pre-flight',
  sample_metadata$timepoint == 'September Post-launch' ~ 'R+1',
  sample_metadata$timepoint == 'November 2021' ~ 'R+45',
  TRUE ~ 'R+82'
)

# Convert to factors with Pre-flight as reference
sample_metadata$Timepoint <- factor(
  sample_metadata$Timepoint,
  levels = c("Pre-flight", "R+1", "R+45", "R+82")
)

# Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(
  countData = round(count_matrix),
  colData = sample_metadata,
  design = ~ Timepoint
)

# Filter low-count genes
# Keep genes with at least 10 counts in at least 3 samples
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]

cat(sprintf("Retained %d genes after filtering\n", nrow(dds)))

# -----------------------------------------------------------------------------
# 5. Run Differential Expression Analysis
# -----------------------------------------------------------------------------

cat("Running DESeq2...\n")

# Run DESeq2
dds <- DESeq(dds)

# Get normalized counts for visualization
normalized_counts <- counts(dds, normalized = TRUE)

# Define comparisons (each timepoint vs Pre-flight)
comparisons <- list(
  "R+1_vs_Pre-flight" = c("Timepoint", "R+1", "Pre-flight"),
  "R+45_vs_Pre-flight" = c("Timepoint", "R+45", "Pre-flight"),
  "R+82_vs_Pre-flight" = c("Timepoint", "R+82", "Pre-flight")
)

# Store results
deg_results <- list()

for (comp_name in names(comparisons)) {
  cat(sprintf("  Processing %s...\n", comp_name))

  res <- results(dds, contrast = comparisons[[comp_name]])
  res <- as.data.frame(res) %>%
    tibble::rownames_to_column("gene") %>%
    arrange(pvalue) %>%
    mutate(comparison = comp_name)

  deg_results[[comp_name]] <- res

  # Save results
  write.csv(
    res,
    file.path(OUTPUT_DIR, paste0("DEG_", comp_name, ".csv")),
    row.names = FALSE
  )
}

# Combine all results
all_deg <- bind_rows(deg_results)

# -----------------------------------------------------------------------------
# 6. Generate Volcano Plots
# -----------------------------------------------------------------------------

cat("Generating volcano plots...\n")

for (comp_name in names(deg_results)) {
  res <- deg_results[[comp_name]]

  # Identify significant genes
  res$significance <- case_when(
    res$padj < 0.05 & abs(res$log2FoldChange) > 1 ~ "Significant",
    TRUE ~ "Not Significant"
  )

  # Create volcano plot
  p <- ggplot(res, aes(x = log2FoldChange, y = -log10(pvalue))) +
    geom_point(aes(color = significance), alpha = 0.6, size = 2) +
    scale_color_manual(values = c("Significant" = "firebrick3", "Not Significant" = "grey60")) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
    geom_text_repel(
      data = res %>% filter(padj < 0.05 & abs(log2FoldChange) > 1) %>% head(20),
      aes(label = gene),
      size = 3,
      max.overlaps = 20
    ) +
    theme_classic(base_size = 14) +
    labs(
      title = gsub("_", " ", comp_name),
      x = "log2 Fold Change",
      y = "-log10(p-value)"
    ) +
    theme(legend.position = "bottom")

  ggsave(
    file.path(OUTPUT_DIR, paste0("volcano_", comp_name, ".pdf")),
    plot = p,
    width = 8, height = 8
  )
}

# -----------------------------------------------------------------------------
# 7. Gene Set Enrichment Analysis (GSEA)
# -----------------------------------------------------------------------------

cat("Running GSEA for mitochondrial pathways...\n")

gsea_results <- list()

for (comp_name in names(deg_results)) {
  res <- deg_results[[comp_name]]

  # Create ranked gene list
  # Rank by signed -log10(p-value)
  ranks <- res %>%
    filter(!is.na(pvalue) & !is.na(log2FoldChange)) %>%
    mutate(rank = sign(log2FoldChange) * -log10(pvalue)) %>%
    arrange(desc(rank))

  ranked_genes <- setNames(ranks$rank, ranks$gene)

  # Run fgsea
  fgsea_res <- fgsea(
    pathways = mitocarta_pathways,
    stats = ranked_genes,
    minSize = 10,
    maxSize = 500,
    nPermSimple = 10000
  )

  fgsea_res <- as.data.frame(fgsea_res) %>%
    arrange(pval) %>%
    mutate(comparison = comp_name)

  gsea_results[[comp_name]] <- fgsea_res

  # Save results
  write.csv(
    fgsea_res %>% select(-leadingEdge),
    file.path(OUTPUT_DIR, paste0("GSEA_MitoCarta_", comp_name, ".csv")),
    row.names = FALSE
  )
}

# -----------------------------------------------------------------------------
# 8. Visualize GSEA Results
# -----------------------------------------------------------------------------

cat("Generating GSEA visualizations...\n")

# Combine GSEA results
all_gsea <- bind_rows(gsea_results)

# Create summary heatmap of NES values
gsea_wide <- all_gsea %>%
  select(pathway, NES, comparison) %>%
  pivot_wider(names_from = comparison, values_from = NES) %>%
  tibble::column_to_rownames("pathway")

# Filter to significant pathways (padj < 0.25 in any comparison)
sig_pathways <- all_gsea %>%
  filter(padj < 0.25) %>%
  pull(pathway) %>%
  unique()

if (length(sig_pathways) > 0) {
  gsea_wide_sig <- gsea_wide[sig_pathways, , drop = FALSE]

  # Generate heatmap
  pdf(file.path(OUTPUT_DIR, "GSEA_NES_heatmap.pdf"), width = 10, height = 12)
  pheatmap(
    gsea_wide_sig,
    color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
    cluster_cols = FALSE,
    fontsize_row = 10,
    main = "MitoCarta Pathway Enrichment (NES)",
    breaks = seq(-3, 3, length.out = 101)
  )
  dev.off()
}

# Create enrichment barplot for each comparison
for (comp_name in names(gsea_results)) {
  fgsea_res <- gsea_results[[comp_name]] %>%
    filter(padj < 0.25) %>%
    arrange(NES)

  if (nrow(fgsea_res) > 0) {
    fgsea_res$pathway <- factor(fgsea_res$pathway, levels = fgsea_res$pathway)

    p <- ggplot(fgsea_res, aes(x = NES, y = pathway, fill = NES)) +
      geom_col() +
      scale_fill_gradient2(
        low = "navy",
        mid = "white",
        high = "firebrick3",
        midpoint = 0
      ) +
      theme_classic(base_size = 12) +
      labs(
        title = paste("MitoCarta Enrichment:", gsub("_", " ", comp_name)),
        x = "Normalized Enrichment Score (NES)",
        y = NULL
      ) +
      theme(legend.position = "right")

    ggsave(
      file.path(OUTPUT_DIR, paste0("GSEA_barplot_", comp_name, ".pdf")),
      plot = p,
      width = 10, height = max(6, nrow(fgsea_res) * 0.3)
    )
  }
}

# -----------------------------------------------------------------------------
# 9. Heatmap of Top Mitochondrial Genes
# -----------------------------------------------------------------------------

cat("Generating gene expression heatmap...\n")

# Get all genes from significant MitoCarta pathways
mito_genes <- unique(unlist(mitocarta_pathways[sig_pathways]))

# Filter to genes in our dataset
mito_genes_present <- mito_genes[mito_genes %in% rownames(normalized_counts)]

if (length(mito_genes_present) > 0) {
  # Get normalized counts for mitochondrial genes
  mito_counts <- normalized_counts[mito_genes_present, ]

  # Z-score normalize
  mito_counts_z <- t(scale(t(mito_counts)))

  # Create annotation for columns
  col_annotation <- data.frame(
    Timepoint = sample_metadata$Timepoint,
    row.names = colnames(mito_counts_z)
  )

  # Generate heatmap
  pdf(file.path(OUTPUT_DIR, "mitochondrial_genes_heatmap.pdf"), width = 12, height = 15)
  pheatmap(
    mito_counts_z,
    color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
    annotation_col = col_annotation,
    show_rownames = length(mito_genes_present) < 100,
    show_colnames = FALSE,
    cluster_cols = TRUE,
    cluster_rows = TRUE,
    main = "Mitochondrial Gene Expression (Z-score)",
    breaks = seq(-3, 3, length.out = 101)
  )
  dev.off()
}

# -----------------------------------------------------------------------------
# 10. Session Information
# -----------------------------------------------------------------------------

cat("\n=== Analysis Complete ===\n")
cat(sprintf("Results saved to: %s\n", OUTPUT_DIR))

cat("\n=== Session Info ===\n")
sessionInfo()
