# =============================================================================
# Mouse WGBS Methylation Analysis with Custom Mitochondrial Pathways
# =============================================================================
#
# Description:
#   This script analyzes Whole Genome Bisulfite Sequencing (WGBS) data from
#   NASA GeneLab mouse datasets. The analysis focuses on DNA methylation
#   changes in mitochondrial pathway genes following spaceflight.
#
# Author: JangKeun Kim (jak4013@med.cornell.edu)
# Affiliation: Institute of Computational Biomedicine, Weill Cornell Medicine
# Date: November 2025
#
# Input:
#   - WGBS methylation data (gene-level methylation values)
#   - Custom mitochondrial pathway gene sets
#
# Output:
#   - Differential methylation results
#   - Pathway enrichment analysis
#   - Visualization of methylation changes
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

# Set random seed
set.seed(1234)

# -----------------------------------------------------------------------------
# 2. Configuration
# -----------------------------------------------------------------------------

# Paths (modify for your environment)
INPUT_DIR <- "data/processed"
PATHWAY_DIR <- "data/pathways"
OUTPUT_DIR <- "results/figures/WGBS"

# Create output directory
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

# Define color palette
myPalette <- colorRampPalette(rev(brewer.pal(11, "Spectral")))

# -----------------------------------------------------------------------------
# 3. Load Data
# -----------------------------------------------------------------------------

cat("Loading methylation data...\n")

# Load gene-level methylation data
# Rows: genes, Columns: samples
# Values: methylation beta values (0-1)
methylation_matrix <- read.csv(
  file.path(INPUT_DIR, "wgbs_gene_methylation.csv"),
  row.names = 1
)

# Load sample metadata
sample_metadata <- read.csv(
  file.path(INPUT_DIR, "wgbs_sample_metadata.csv"),
  row.names = 1
)

# Load custom mitochondrial pathways
# These are gene sets specific to mitochondrial functions
mito_pathways <- gmtPathways(file.path(PATHWAY_DIR, "custom_mito_pathways_mouse.gmt"))

cat(sprintf("Loaded %d genes, %d samples\n",
            nrow(methylation_matrix),
            ncol(methylation_matrix)))
cat(sprintf("Loaded %d mitochondrial pathways\n", length(mito_pathways)))

# Print pathway names
cat("\nMitochondrial pathways:\n")
for (pathway in names(mito_pathways)) {
  cat(sprintf("  - %s (%d genes)\n", pathway, length(mito_pathways[[pathway]])))
}

# -----------------------------------------------------------------------------
# 4. Define Custom Mitochondrial Pathways
# -----------------------------------------------------------------------------

# If GMT file is not available, define pathways manually
# These pathways are based on MitoCarta 3.0 and custom curation

custom_mito_pathways <- list(
  # Oxidative Phosphorylation
  "OXPHOS_Complex_I" = c(
    "Ndufa1", "Ndufa2", "Ndufa3", "Ndufa4", "Ndufa5",
    "Ndufb1", "Ndufb2", "Ndufb3", "Ndufb4", "Ndufb5",
    "Ndufs1", "Ndufs2", "Ndufs3", "Ndufs4", "Ndufs5"
  ),
  "OXPHOS_Complex_II" = c(
    "Sdha", "Sdhb", "Sdhc", "Sdhd"
  ),
  "OXPHOS_Complex_III" = c(
    "Uqcrb", "Uqcrc1", "Uqcrc2", "Uqcrfs1", "Uqcrh", "Uqcrq"
  ),
  "OXPHOS_Complex_IV" = c(
    "Cox4i1", "Cox5a", "Cox5b", "Cox6a1", "Cox6b1", "Cox6c", "Cox7a1", "Cox7a2", "Cox7b", "Cox8a"
  ),
  "OXPHOS_Complex_V" = c(
    "Atp5a1", "Atp5b", "Atp5c1", "Atp5d", "Atp5e", "Atp5f1", "Atp5g1", "Atp5g2", "Atp5g3"
  ),

  # TCA Cycle
  "TCA_Cycle" = c(
    "Cs", "Aco2", "Idh2", "Idh3a", "Idh3b", "Idh3g",
    "Ogdh", "Sucla2", "Suclg1", "Suclg2", "Sdha", "Sdhb",
    "Fh1", "Mdh2"
  ),

  # Mitochondrial Dynamics
  "Mito_Fission" = c(
    "Dnm1l", "Fis1", "Mff", "Mid49", "Mid51"
  ),
  "Mito_Fusion" = c(
    "Mfn1", "Mfn2", "Opa1"
  ),

  # Mitophagy
  "Mitophagy" = c(
    "Pink1", "Park2", "Bnip3", "Bnip3l", "Fundc1", "Phb2"
  ),

  # Mitochondrial Biogenesis
  "Mito_Biogenesis" = c(
    "Ppargc1a", "Ppargc1b", "Nrf1", "Tfam", "Tfb1m", "Tfb2m",
    "Polg", "Polg2", "Twinkle", "Ssbp1"
  ),

  # mtDNA Transcription
  "mtDNA_Transcription" = c(
    "Tfam", "Tfb1m", "Tfb2m", "Polrmt", "Mterf1", "Mterf2", "Mterf3", "Mterf4"
  ),

  # Mitochondrial Translation
  "Mito_Translation" = c(
    "Mrps5", "Mrps7", "Mrps9", "Mrps10", "Mrps11",
    "Mrpl1", "Mrpl2", "Mrpl3", "Mrpl4", "Mrpl9",
    "Tufm", "Gfm1", "Gfm2"
  ),

  # Antioxidant Defense
  "Antioxidant" = c(
    "Sod2", "Gpx1", "Gpx4", "Prdx3", "Prdx5", "Txn2", "Txnrd2", "Cat"
  ),

  # Apoptosis
  "Mito_Apoptosis" = c(
    "Bax", "Bak1", "Bcl2", "Bcl2l1", "Cycs", "Aifm1", "Endog"
  )
)

# Use custom pathways if GMT not loaded
if (length(mito_pathways) == 0) {
  mito_pathways <- custom_mito_pathways
}

# -----------------------------------------------------------------------------
# 5. Differential Methylation Analysis
# -----------------------------------------------------------------------------

cat("\nRunning differential methylation analysis...\n")

# Ensure sample order matches
sample_metadata <- sample_metadata[colnames(methylation_matrix), ]

# Add condition column if not present
if (!"condition" %in% colnames(sample_metadata)) {
  sample_metadata$condition <- ifelse(
    grepl("FLT|Flight", sample_metadata$group),
    "Flight",
    "Ground_Control"
  )
}

# Convert condition to factor
sample_metadata$condition <- factor(
  sample_metadata$condition,
  levels = c("Ground_Control", "Flight")
)

# Calculate differential methylation using limma-like approach
# For each gene, compare methylation between conditions

differential_results <- data.frame(
  gene = rownames(methylation_matrix),
  stringsAsFactors = FALSE
)

# Split samples by condition
flight_samples <- rownames(sample_metadata)[sample_metadata$condition == "Flight"]
control_samples <- rownames(sample_metadata)[sample_metadata$condition == "Ground_Control"]

# Calculate statistics for each gene
for (gene in rownames(methylation_matrix)) {
  flight_meth <- as.numeric(methylation_matrix[gene, flight_samples])
  control_meth <- as.numeric(methylation_matrix[gene, control_samples])

  # Mean difference
  diff <- mean(flight_meth, na.rm = TRUE) - mean(control_meth, na.rm = TRUE)

  # T-test
  if (sum(!is.na(flight_meth)) >= 2 && sum(!is.na(control_meth)) >= 2) {
    test_result <- t.test(flight_meth, control_meth)
    pval <- test_result$p.value
  } else {
    pval <- NA
  }

  differential_results[differential_results$gene == gene, "mean_diff"] <- diff
  differential_results[differential_results$gene == gene, "flight_mean"] <- mean(flight_meth, na.rm = TRUE)
  differential_results[differential_results$gene == gene, "control_mean"] <- mean(control_meth, na.rm = TRUE)
  differential_results[differential_results$gene == gene, "pvalue"] <- pval
}

# Adjust p-values
differential_results$padj <- p.adjust(differential_results$pvalue, method = "BH")

# Add significance
differential_results$significance <- case_when(
  differential_results$padj < 0.05 & abs(differential_results$mean_diff) > 0.1 ~ "Significant",
  TRUE ~ "Not Significant"
)

# Save results
write.csv(
  differential_results,
  file.path(OUTPUT_DIR, "differential_methylation_results.csv"),
  row.names = FALSE
)

# Print summary
n_sig <- sum(differential_results$significance == "Significant", na.rm = TRUE)
cat(sprintf("Found %d significantly differentially methylated genes\n", n_sig))

# -----------------------------------------------------------------------------
# 6. Pathway Enrichment Analysis
# -----------------------------------------------------------------------------

cat("\nRunning pathway enrichment analysis...\n")

# Create ranked gene list for GSEA
# Rank by signed -log10(p-value)
ranks <- differential_results %>%
  filter(!is.na(pvalue)) %>%
  mutate(rank = sign(mean_diff) * -log10(pvalue)) %>%
  arrange(desc(rank))

ranked_genes <- setNames(ranks$rank, ranks$gene)

# Run fgsea
gsea_results <- fgsea(
  pathways = mito_pathways,
  stats = ranked_genes,
  minSize = 5,
  maxSize = 500,
  nPermSimple = 10000
)

# Format results
gsea_results <- as.data.frame(gsea_results) %>%
  arrange(pval)

# Save results
write.csv(
  gsea_results %>% select(-leadingEdge),
  file.path(OUTPUT_DIR, "GSEA_mito_pathways_methylation.csv"),
  row.names = FALSE
)

# Print significant results
cat("\nSignificant pathways (padj < 0.25):\n")
sig_pathways <- gsea_results %>% filter(padj < 0.25)
if (nrow(sig_pathways) > 0) {
  print(sig_pathways %>% select(pathway, pval, padj, NES, size))
} else {
  cat("  No pathways reached significance\n")
}

# -----------------------------------------------------------------------------
# 7. Visualization
# -----------------------------------------------------------------------------

cat("\nGenerating visualizations...\n")

# --- Volcano Plot ---
p_volcano <- ggplot(differential_results, aes(x = mean_diff, y = -log10(pvalue))) +
  geom_point(aes(color = significance), alpha = 0.6, size = 2) +
  scale_color_manual(
    values = c("Significant" = "firebrick3", "Not Significant" = "grey60")
  ) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = c(-0.1, 0.1), linetype = "dashed", color = "grey40") +
  geom_text_repel(
    data = differential_results %>%
      filter(significance == "Significant") %>%
      head(30),
    aes(label = gene),
    size = 3,
    max.overlaps = 20
  ) +
  theme_classic(base_size = 14) +
  labs(
    title = "Differential Methylation: Flight vs Ground Control",
    x = "Mean Methylation Difference",
    y = "-log10(p-value)"
  ) +
  theme(legend.position = "bottom")

ggsave(
  file.path(OUTPUT_DIR, "methylation_volcano.pdf"),
  plot = p_volcano,
  width = 10, height = 10
)

# --- GSEA Barplot ---
if (nrow(gsea_results) > 0) {
  gsea_plot_data <- gsea_results %>%
    mutate(pathway = reorder(pathway, NES))

  p_gsea <- ggplot(gsea_plot_data, aes(x = NES, y = pathway, fill = NES)) +
    geom_col() +
    scale_fill_gradient2(
      low = "navy",
      mid = "white",
      high = "firebrick3",
      midpoint = 0
    ) +
    theme_classic(base_size = 12) +
    labs(
      title = "Mitochondrial Pathway Methylation Enrichment",
      subtitle = "Flight vs Ground Control",
      x = "Normalized Enrichment Score (NES)",
      y = NULL
    )

  ggsave(
    file.path(OUTPUT_DIR, "GSEA_mito_pathways_barplot.pdf"),
    plot = p_gsea,
    width = 10, height = 8
  )
}

# --- Heatmap of Mitochondrial Genes ---
# Get all mitochondrial genes
all_mito_genes <- unique(unlist(mito_pathways))
mito_genes_present <- intersect(all_mito_genes, rownames(methylation_matrix))

if (length(mito_genes_present) > 5) {
  mito_meth <- methylation_matrix[mito_genes_present, ]

  # Create annotation
  col_annotation <- data.frame(
    Condition = sample_metadata$condition,
    row.names = colnames(mito_meth)
  )

  annotation_colors <- list(
    Condition = c("Flight" = "firebrick3", "Ground_Control" = "navy")
  )

  # Generate heatmap
  pdf(file.path(OUTPUT_DIR, "mito_genes_methylation_heatmap.pdf"), width = 12, height = 15)
  pheatmap(
    mito_meth,
    color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
    annotation_col = col_annotation,
    annotation_colors = annotation_colors,
    show_rownames = nrow(mito_meth) < 50,
    show_colnames = TRUE,
    cluster_cols = TRUE,
    cluster_rows = TRUE,
    scale = "row",
    main = "Mitochondrial Gene Methylation"
  )
  dev.off()
}

# -----------------------------------------------------------------------------
# 8. Session Information
# -----------------------------------------------------------------------------

cat("\n=== WGBS Analysis Complete ===\n")
cat(sprintf("Results saved to: %s\n", OUTPUT_DIR))

cat("\n=== Session Info ===\n")
sessionInfo()
