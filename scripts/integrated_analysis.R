# Read DEGs

deg <- read.csv(
  "results/DESeq2/DEG_tables/significant_DEGs.csv"
)

# Read hub genes

hub_genes <- read.csv(
  "results/WGCNA/hub_genes/hub_genes.csv"
)

# Overlap DEGs and hub genes

candidate_genes <- merge(
  deg,
  hub_genes,
  by.x = "SYMBOL",
  by.y = "Gene"
)

# Save candidates

write.csv(
  candidate_genes,
  "results/tables/candidate_biomarkers.csv",
  row.names = FALSE
)

# Summary_ranked

cat(
  "Candidate genes:",
  nrow(candidate_genes),
  "\n"
)
candidate_genes <- candidate_genes[
  order(candidate_genes$padj),
]

write.csv(
  candidate_genes,
  "results/tables/candidate_biomarkers_ranked.csv",
  row.names = FALSE
)