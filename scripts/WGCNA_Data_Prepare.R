library(WGCNA)

options(stringsAsFactors = FALSE)

# Read VST matrix

vst_matrix <- read.csv(
  "results/DESeq2/normalized_data/VST_matrix.csv",
  row.names = 1,
  check.names = FALSE
)

# Calculate gene variance

gene_variance <- apply(
  vst_matrix,
  1,
  var
)

# Save variance table

variance_table <- data.frame(
  Gene = rownames(vst_matrix),
  Variance = gene_variance
)

write.csv(
  variance_table,
  "results/WGCNA/gene_variance.csv",
  row.names = FALSE
)

# Select most variable genes

top_genes <- names(
  sort(
    gene_variance,
    decreasing = TRUE
  )
)[1:5000]

vst_filtered <- vst_matrix[
  top_genes,
]

# Transpose matrix

datExpr <- t(
  vst_filtered
)

# Check for missing values

gsg <- goodSamplesGenes(
  datExpr,
  verbose = 3
)

if (!gsg$allOK) {
  
  datExpr <- datExpr[
    gsg$goodSamples,
    gsg$goodGenes
  ]
  
}

# Save expression matrix

write.csv(
  datExpr,
  "results/WGCNA/datExpr.csv"
)

# Sample clustering

sampleTree <- hclust(
  dist(datExpr),
  method = "average"
)

png(
  "results/figures/WGCNA/sample_clustering.png",
  width = 1200,
  height = 900
)

plot(
  sampleTree,
  main = "Sample clustering",
  xlab = "",
  sub = ""
)

dev.off()