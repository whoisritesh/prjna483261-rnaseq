suppressPackageStartupMessages({
  library(tximport)
  library(DESeq2)
  library(ggplot2)
  library(pheatmap)
  library(ggrepel)
  library(readr)
})

dir.create("results", showWarnings = FALSE, recursive = TRUE)

# 1. Load metadata and tx2gene mapping
samples <- read.delim("metadata/samples.tsv", stringsAsFactors = FALSE)
rownames(samples) <- samples$sample
samples$condition <- factor(
  samples$condition,
  levels = c("acute_control", "acute_infected", "chronic_control", "chronic_infected")
)

tx2gene <- read.delim("refs/tx2gene.tsv", header = FALSE, col.names = c("TXNAME", "GENEID"))

# 2. Point to kallisto abundance.tsv files
files <- file.path("kallisto_quant", samples$sample, "abundance.tsv")
names(files) <- samples$sample
stopifnot(all(file.exists(files)))

# 3. Import transcript-level counts and summarize to gene level
cat("Importing kallisto quantifications with tximport...\n")
txi <- tximport(files, type = "kallisto", tx2gene = tx2gene, ignoreTxVersion = FALSE, dropInfReps = TRUE)

# Save raw gene-level count matrix & TPM matrix
write.csv(round(txi$counts, 2), "results/gene_counts_raw.csv")
write.csv(round(txi$abundance, 4), "results/gene_tpm.csv")

# 4. Build DESeqDataSet and filter very low-count genes
dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ condition)
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]
cat("Genes retained after filtering:", nrow(dds), "\n")

# Run DESeq2
dds <- DESeq(dds)

# Save normalized counts
norm_counts <- counts(dds, normalized = TRUE)
write.csv(round(norm_counts, 4), "results/gene_counts_normalized.csv")

# 5. Variance-stabilizing transformation (VST) for QC plots
vsd <- vst(dds, blind = FALSE)

# PCA plot
pca_data <- plotPCA(vsd, intgroup = c("condition", "timepoint"), returnData = TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition, shape = timepoint, label = name)) +
  geom_point(size = 4, alpha = 0.9) +
  geom_text_repel(size = 3, max.overlaps = 20, show.legend = FALSE) +
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  ggtitle("PCA - PRJNA483261 (VST-normalized counts)") +
  theme_bw(base_size = 12) +
  theme(legend.position = "right")

ggsave("results/PCA_plot.png", p_pca, width = 8, height = 6, dpi = 300)

# Sample-to-sample correlation heatmap
cor_mat <- cor(assay(vsd), method = "pearson")
ann_col <- samples[, c("condition", "timepoint"), drop = FALSE]
png("results/sample_correlation_heatmap.png", width = 2200, height = 1900, res = 300)
pheatmap(
  cor_mat,
  annotation_col = ann_col,
  annotation_row = ann_col,
  main = "Sample-to-Sample Pearson Correlation (VST)",
  display_numbers = TRUE,
  number_format = "%.2f",
  fontsize_number = 7
)
dev.off()

# 6. Helper function for pairwise contrasts & volcano plots
run_contrast <- function(dds, num, den, label, padj_cut = 0.05, lfc_cut = 1.0) {
  res <- results(dds, contrast = c("condition", num, den), alpha = padj_cut)
  res_df <- as.data.frame(res)
  res_df$gene_id <- rownames(res_df)
  res_df <- res_df[order(res_df$padj, -abs(res_df$log2FoldChange)), ]

  # Classify significance
  res_df$status <- "NS"
  res_df$status[!is.na(res_df$padj) & res_df$padj < padj_cut & res_df$log2FoldChange >= lfc_cut] <- "Up"
  res_df$status[!is.na(res_df$padj) & res_df$padj < padj_cut & res_df$log2FoldChange <= -lfc_cut] <- "Down"

  # Save full and significant tables
  out_all <- file.path("results", paste0("DESeq2_", label, "_all.csv"))
  out_sig <- file.path("results", paste0("DESeq2_", label, "_sig.csv"))
  write.csv(res_df, out_all, row.names = FALSE)
  write.csv(res_df[res_df$status != "NS", ], out_sig, row.names = FALSE)

  n_up <- sum(res_df$status == "Up", na.rm = TRUE)
  n_dn <- sum(res_df$status == "Down", na.rm = TRUE)
  cat(sprintf("[%s] Up: %d | Down: %d | Total DEGs: %d\n", label, n_up, n_dn, n_up + n_dn))

  # Volcano plot
  plot_df <- res_df[!is.na(res_df$padj) & !is.na(res_df$log2FoldChange), ]
  plot_df$neglog10padj <- -log10(pmax(plot_df$padj, 1e-300))

  top_genes <- head(plot_df[plot_df$status != "NS", ], 15)

  p_vol <- ggplot(plot_df, aes(x = log2FoldChange, y = neglog10padj, color = status)) +
    geom_point(alpha = 0.65, size = 1.6) +
    scale_color_manual(values = c("Down" = "#2b6cb0", "NS" = "grey70", "Up" = "#c53030")) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", color = "grey40") +
    geom_text_repel(
      data = top_genes,
      aes(label = gene_id),
      size = 2.8,
      max.overlaps = 15,
      show.legend = FALSE
    ) +
    labs(
      title = paste0("Volcano: ", gsub("_", " ", label)),
      subtitle = sprintf("padj < %.2f, |log2FC| >= %.1f  (Up: %d, Down: %d)", padj_cut, lfc_cut, n_up, n_dn),
      x = "log2 Fold Change",
      y = "-log10(adjusted p-value)"
    ) +
    theme_bw(base_size = 12)

  ggsave(file.path("results", paste0("Volcano_", label, ".png")), p_vol, width = 8, height = 6, dpi = 300)
}

run_contrast(dds, "acute_infected",   "acute_control",   "acute_infected_vs_control")
run_contrast(dds, "chronic_infected", "chronic_control", "chronic_infected_vs_control")
run_contrast(dds, "chronic_infected", "acute_infected",  "chronic_vs_acute_infected")

# 7. Save DESeq2 object for downstream GO/KEGG or custom plotting
saveRDS(dds, "results/dds_PRJNA483261.rds")
cat("All DESeq2 results saved in results/!\n")
