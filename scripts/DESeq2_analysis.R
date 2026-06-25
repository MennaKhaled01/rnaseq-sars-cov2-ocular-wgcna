library(DESeq2)
library(ggplot2)
library(pheatmap)

# Read count matrix

counts <- read.csv(
  "data/raw/count_matrix.csv",
  row.names = 1,
  check.names = FALSE
)

# Read metadata

metadata <- read.csv(
  "data/raw/metadata.csv",
  row.names = 1
)

# Check sample matching

stopifnot(
  all(colnames(counts) == rownames(metadata))
)

# Convert metadata to factors

metadata$tissue <- factor(
  metadata$tissue
)

metadata$treatment <- factor(
  metadata$treatment,
  levels = c("Mock", "CoV2")
)

# Create DESeq2 object

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData = metadata,
  design = ~ tissue + treatment
)

# Filter low count genes

dds <- dds[
  rowSums(counts(dds)) >= 10,
]

# Run DESeq2

dds <- DESeq(dds)

# Save DESeq2 object

saveRDS(
  dds,
  "results/DESeq2/dds.rds"
)

# Extract results

res <- results(
  dds,
  contrast = c(
    "treatment",
    "CoV2",
    "Mock"
  )
)

# Save all results

write.csv(
  as.data.frame(res),
  "results/DESeq2/DEG_tables/DESeq2_results_all.csv"
)

# Remove NA values

res_filtered <- as.data.frame(res)

res_filtered <- res_filtered[
  !is.na(res_filtered$padj),
]

# Sort by adjusted p-value

res_filtered <- res_filtered[
  order(res_filtered$padj),
]

# Add gene symbols

res_filtered$SYMBOL <- rownames(res_filtered)

# Save annotated results

write.csv(
  res_filtered,
  "results/DESeq2/DEG_tables/DESeq2_results_with_symbols.csv",
  row.names = FALSE
)

# Filter significant DEGs

sig_deg <- res_filtered[
  res_filtered$padj < 0.05 &
    abs(res_filtered$log2FoldChange) >= 1,
]

# Save significant DEGs

write.csv(
  sig_deg,
  "results/DESeq2/DEG_tables/significant_DEGs.csv",
  row.names = FALSE
)

# Generate VST matrix

vsd <- vst(
  dds,
  blind = FALSE
)

vst_matrix <- assay(vsd)

write.csv(
  vst_matrix,
  "results/DESeq2/normalized_data/VST_matrix.csv"
)

# PCA plot

pca_data <- plotPCA(
  vsd,
  intgroup = c(
    "tissue",
    "treatment"
  ),
  returnData = TRUE
)

percentVar <- round(
  100 * attr(
    pca_data,
    "percentVar"
  )
)

pca_plot <- ggplot(
  pca_data,
  aes(
    PC1,
    PC2,
    color = treatment,
    shape = tissue
  )
) +
  geom_point(size = 4) +
  xlab(
    paste0(
      "PC1: ",
      percentVar[1],
      "%"
    )
  ) +
  ylab(
    paste0(
      "PC2: ",
      percentVar[2],
      "%"
    )
  ) +
  theme_classic()

ggsave(
  "results/figures/DESeq2/PCA.png",
  pca_plot,
  width = 7,
  height = 5
)

# MA plot

png(
  "results/figures/DESeq2/MA_plot.png",
  width = 800,
  height = 600
)

plotMA(
  res,
  ylim = c(-5, 5)
)

dev.off()

# Sample distance heatmap

sample_dist <- dist(
  t(assay(vsd))
)

pheatmap(
  as.matrix(sample_dist),
  filename =
    "results/figures/DESeq2/sample_distance_heatmap.png"
)

# Top DEG heatmap

top_genes <- head(
  order(
    res$padj,
    na.last = NA
  ),
  50
)

pheatmap(
  assay(vsd)[top_genes, ],
  scale = "row",
  filename =
    "results/figures/DESeq2/DEG_heatmap.png"
)

# Volcano plot

png(
  "results/figures/DESeq2/Volcano_plot.png",
  width = 1200,
  height = 1000,
  res = 150
)

# Volcano plot

volcano_data <- read.csv(
  "results/DESeq2/DEG_tables/deseq2_results_with_symbols.csv"
)

volcano_data <- volcano_data[
  !is.na(volcano_data$padj),
]

png(
  "results/figures/DESeq2/volcano_plot.png",
  width = 1400,
  height = 1000,
  res = 150
)

EnhancedVolcano(
  volcano_data,
  lab = volcano_data$SYMBOL,
  x = "log2FoldChange",
  y = "padj",
  pCutoff = 0.05,
  FCcutoff = 1,
  title = "CoV2 vs Mock",
  subtitle = NULL,
  caption = NULL,
  pointSize = 2,
  labSize = 4,
  drawConnectors = TRUE,
  max.overlaps = 20
)

dev.off()

# Summary

summary(res)
