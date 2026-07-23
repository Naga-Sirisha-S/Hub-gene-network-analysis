# =============================================================================
# FINAL DGE + Pathway Pipeline - GSE229671(Treated vs Control)
# Exactly matches your expected 11 files/plots
# =============================================================================

setwd("C:/Users/vivek.kumar/Desktop/ALL_DGE_analysis")
getwd()
list.files()

# Load packages
library(readr)
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(EnhancedVolcano)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(dplyr)

# 1. Load & clean metadata
coldata <- read_csv("metadata.csv", col_names = FALSE, show_col_types = FALSE)
colnames(coldata) <- c("GSM_ID", "Condition")
coldata <- coldata[!is.na(coldata$GSM_ID) & coldata$GSM_ID != "GSM_ID", ]
coldata$GSM_ID <- trimws(coldata$GSM_ID)
coldata$Condition <- factor(coldata$Condition, levels = c("Control", "Treated"))

# 2. Load counts
counts <- read_csv("GSE229671_counts_ENSEMBL.csv", show_col_types = FALSE)
counts <- as.data.frame(counts)
rownames(counts) <- counts[[1]]
counts <- counts[, -1]

# 3. Match samples
common <- intersect(coldata$GSM_ID, colnames(counts))
coldata <- coldata[coldata$GSM_ID %in% common, ]
counts <- counts[, common]

# 4. Filter genes
keep <- rowSums(counts >= 10) >= 3
counts_filt <- counts[keep, ]

# 5. DESeq2 + Normalization
dds <- DESeqDataSetFromMatrix(countData = counts_filt, colData = coldata, design = ~ Condition)
dds <- DESeq(dds)

# Normalized counts (VST)
vsd <- vst(dds, blind = FALSE)
norm_counts <- assay(vsd)
write.csv(as.data.frame(norm_counts), "GSE229671_normalized_counts.csv", row.names = TRUE)

# Results
res <- results(dds, contrast = c("Condition", "Treated", "Control"))
res_ordered <- res[order(res$padj), ]
write.csv(as.data.frame(res_ordered), "GSE229671_DESeq_all_results.csv", row.names = TRUE)

# Significant
sig <- subset(res_ordered, padj < 0.05 & abs(log2FoldChange) > 1 & !is.na(padj))

# Up & Down
up_adj <- subset(sig, log2FoldChange > 1)
down_adj <- subset(sig, log2FoldChange < -1)

write.csv(as.data.frame(up_adj),   "GSE229671_Up_adj.csv",   row.names = TRUE)
write.csv(as.data.frame(down_adj), "GSE229671_Down_adj.csv", row.names = TRUE)

cat("\nDEG summary:\n")
cat("Up-regulated:", nrow(up_adj), "\n")
cat("Down-regulated:", nrow(down_adj), "\n")

# 6. Plots
# PCA
plotPCA(vsd, intgroup = "Condition") + ggtitle("PCA - GSE229671")
ggsave("PCA_GSE229671.png", width = 8, height = 6, dpi = 300)

# Volcano
EnhancedVolcano(res, lab = rownames(res), x = 'log2FoldChange', y = 'padj',
                pCutoff = 0.05, FCcutoff = 1, title = "GSE229671: Treated vs Control")
ggsave("Volcano_GSE229671.png", width = 10, height = 8, dpi = 300)

# Heatmap
top30 <- head(rownames(sig), 30)
anno_df <- data.frame(Condition = colData(dds)$Condition)
rownames(anno_df) <- rownames(colData(dds))
anno_colors <- list(Condition = c("Control" = "#1f77b4", "Treated" = "#ff7f0e"))

pheatmap(assay(vsd)[top30, ], scale = "row", cluster_rows = TRUE, cluster_cols = FALSE,
         annotation_col = anno_df, annotation_colors = anno_colors,
         main = "Top 30 DE Genes - GSE229671",
         filename = "Heatmap_GSE229671.png")

# 7. GO (BP + MF + CC) & KEGG – Up & Down separately
run_enrich <- function(genes, suffix) {
  if (length(genes) < 5) {
    cat("Skipping", suffix, "- too few genes (", length(genes), ")\n")
    return(NULL)
  }
  
  # GO BP
  go_bp <- enrichGO(gene = genes, OrgDb = org.Hs.eg.db, keyType = "ENSEMBL",
                    ont = "BP", pvalueCutoff = 0.05, readable = TRUE)
  write.csv(as.data.frame(go_bp), paste0("GO_BP_", suffix, "_GSE229671.csv"), row.names = FALSE)
  if (nrow(as.data.frame(go_bp)) > 0) {
    dotplot(go_bp, showCategory = 15, title = paste("GO BP -", suffix))
    ggsave(paste0("GO_BP_dotplot_", suffix, "_GSE229671.png"), width = 10, height = 8, dpi = 300)
  }
  
  # GO MF
  go_mf <- enrichGO(gene = genes, OrgDb = org.Hs.eg.db, keyType = "ENSEMBL",
                    ont = "MF", pvalueCutoff = 0.05, readable = TRUE)
  write.csv(as.data.frame(go_mf), paste0("GO_MF_", suffix, "_GSE229671.csv"), row.names = FALSE)
  if (nrow(as.data.frame(go_mf)) > 0) {
    dotplot(go_mf, showCategory = 15, title = paste("GO MF -", suffix))
    ggsave(paste0("GO_MF_dotplot_", suffix, "_GSE229671.png"), width = 10, height = 8, dpi = 300)
  }
  
  # GO CC
  go_cc <- enrichGO(gene = genes, OrgDb = org.Hs.eg.db, keyType = "ENSEMBL",
                    ont = "CC", pvalueCutoff = 0.05, readable = TRUE)
  write.csv(as.data.frame(go_cc), paste0("GO_CC_", suffix, "_GSE229671.csv"), row.names = FALSE)
  if (nrow(as.data.frame(go_cc)) > 0) {
    dotplot(go_cc, showCategory = 15, title = paste("GO CC -", suffix))
    ggsave(paste0("GO_CC_dotplot_", suffix, "_GSE229671.png"), width = 10, height = 8, dpi = 300)
  }
  
  # KEGG
  entrez_map <- bitr(genes, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
  entrez_ids <- unique(entrez_map$ENTREZID[!is.na(entrez_map$ENTREZID)])
  
  if (length(entrez_ids) < 5) {
    cat("Skipping KEGG for", suffix, "- too few ENTREZ IDs\n")
  } else {
    kegg_res <- enrichKEGG(gene = entrez_ids, organism = "hsa", pvalueCutoff = 0.05)
    write.csv(as.data.frame(kegg_res), paste0("KEGG_", suffix, "_GSE229671.csv"), row.names = FALSE)
    if (nrow(as.data.frame(kegg_res)) > 0) {
      dotplot(kegg_res, showCategory = 15, title = paste("KEGG -", suffix))
      ggsave(paste0("KEGG_dotplot_", suffix, "_GSE229671.png"), width = 10, height = 8, dpi = 300)
    }
  }
  
  cat("Completed:", suffix, "\n")
}

# Run enrichment only for Up & Down
run_enrich(rownames(up_adj), "Up")
run_enrich(rownames(down_adj), "Down")

cat("\nPipeline finished!\n")
cat("All expected files/plots created in folder.\n")
cat("DEG files: GSE229671_DESeq_all_results.csv, GSE229671_Up_adj.csv, GSE229671_Down_adj.csv, GSE229671_normalized_counts.csv\n")
cat("Plots: PCA_GSE229671.png, Volcano_GSE186207.png, Heatmap_GSE229671.png\n")
cat("Enrichment: GO_BP_Up_GSE229671.csv, GO_BP_Down_GSE229671.csv, GO_MF_Up_GSE229671.csv, GO_MF_Down_GSE229671.csv, GO_CC_Up_GSE229671.csv, GO_CC_Down_GSE229671.csv, KEGG_Up_GSE229671.csv, KEGG_Down_GSE229671.csv\n")

cat("Up-regulated genes:", nrow(up_adj), "\n")
cat("Down-regulated genes:", nrow(down_adj), "\n")