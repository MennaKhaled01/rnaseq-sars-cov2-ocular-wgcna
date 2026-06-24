library(clusterProfiler)
library(org.Hs.eg.db)

# Read hub genes

hub_genes <- read.csv(
  "results/WGCNA/hub_genes/hub_genes.csv"
)

# Convert symbols to Entrez IDs

gene_ids <- bitr(
  unique(hub_genes$Gene),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# GO enrichment

go_results <- enrichGO(
  gene = gene_ids$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH"
)

# Save GO results

write.csv(
  as.data.frame(go_results),
  "results/WGCNA/GO_hub_genes.csv"
)

# GO plot

png(
  "results/figures/WGCNA/GO_hub_genes.png",
  width = 1400,
  height = 1000,
  res = 150
)

dotplot(go_results)

dev.off()

# KEGG enrichment

kegg_results <- enrichKEGG(
  gene = gene_ids$ENTREZID,
  organism = "hsa"
)

# Save KEGG results

write.csv(
  as.data.frame(kegg_results),
  "results/WGCNA/KEGG_hub_genes.csv"
)

# KEGG plot

png(
  "results/figures/WGCNA/KEGG_hub_genes.png",
  width = 1400,
  height = 1000,
  res = 150
)

dotplot(kegg_results)

dev.off()