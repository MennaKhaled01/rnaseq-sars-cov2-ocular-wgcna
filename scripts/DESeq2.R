library(DESeq2)
library(clusterProfiler)
library(org.Hs.eg.db)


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


# Check sample names

stopifnot(
  all(colnames(counts) == rownames(metadata))
)


# Convert metadata variables to factors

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
# CoV2 compared to Mock while accounting for tissue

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
  "results/DESeq2/DESeq2_results_all.csv"
)


# Remove NA adjusted p-values

res_filtered <- as.data.frame(res)

res_filtered <- res_filtered[
  !is.na(res_filtered$padj),
]


# Sort by adjusted p-value

res_filtered <- res_filtered[
  order(res_filtered$padj),
]


res_filtered$SYMBOL <- rownames(res_filtered)


# Save annotated results

write.csv(
  res_filtered,
  "results/DESeq2/DESeq2_results_with_symbols.csv",
  row.names = FALSE

)


# VST transformation for WGCNA

vsd <- vst(
  dds,
  blind = FALSE
)


vst_matrix <- assay(vsd)


write.csv(
  vst_matrix,
  "results/DESeq2/normalized_data/VST_matrix.csv"
)


# Summary of DESeq2 results

summary(res)