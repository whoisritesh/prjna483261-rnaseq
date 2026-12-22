library(clusterProfiler)
library(org.Mm.eg.db)
library(ggplot2)

df <- read.csv("results/DESeq2_acute_infected_vs_control_all.csv")
df$ensembl_clean <- sub("\\..*$", "", df$gene_id)

sig_genes <- unique(df$ensembl_clean[df$status != "NS"])
bg_genes  <- unique(df$ensembl_clean)

# GO Biological Process
ego <- enrichGO(
  gene = sig_genes, universe = bg_genes,
  OrgDb = org.Mm.eg.db, keyType = "ENSEMBL",
  ont = "BP", pAdjustMethod = "BH",
  pvalueCutoff = 0.05, readable = TRUE
)
p_go <- dotplot(ego, showCategory = 15) + ggtitle("GO BP: Acute Infected vs Control")
ggsave("results_enrichment/clusterProfiler_GO_BP_acute.png", plot = p_go, width = 9, height = 6, dpi = 300)
write.csv(as.data.frame(ego), "results_enrichment/clusterProfiler_GO_BP_acute.csv", row.names = FALSE)

# KEGG (requires Entrez IDs)
entrez_map <- bitr(sig_genes, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Mm.eg.db)
ekegg <- enrichKEGG(gene = entrez_map$ENTREZID, organism = "mmu", pvalueCutoff = 0.05)
p_kegg <- dotplot(ekegg, showCategory = 15) + ggtitle("KEGG: Acute Infected vs Control")
ggsave("results_enrichment/clusterProfiler_KEGG_acute.png", plot = p_kegg, width = 9, height = 6, dpi = 300)
write.csv(as.data.frame(ekegg), "results_enrichment/clusterProfiler_KEGG_acute.csv", row.names = FALSE)

cat("Done! Saved clusterProfiler outputs in results_enrichment/\n")
