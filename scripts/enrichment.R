library(clusterProfiler)
library(org.Hs.eg.db)

# Read significant DEGs

res <- read.csv(
  "results/DESeq2/DEG_tables/significant_DEGs.csv"
)

# Convert symbols to Entrez IDs

entrez <- bitr(
  unique(res$SYMBOL),
  fromType = "SYMBOL",
  toType = "ENTREZID",
  OrgDb = org.Hs.eg.db
)

# GO enrichment

go_results <- enrichGO(
  gene = entrez$ENTREZID,
  OrgDb = org.Hs.eg.db,
  keyType = "ENTREZID",
  ont = "BP",
  pAdjustMethod = "BH"
)

# Save GO results

write.csv(
  as.data.frame(go_results),
  "results/enrichment/GO_BP_results.csv"
)

# GO dotplot

png(
  "results/figures/enrichment/GO_dotplot.png",
  width = 1500,
  height = 1200,
  res = 150
)

dotplot(go_results)

dev.off()

# KEGG enrichment

kegg_results <- enrichKEGG(
  gene = entrez$ENTREZID,
  organism = "hsa"
)

# Save KEGG results

write.csv(
  as.data.frame(kegg_results),
  "results/enrichment/KEGG_results.csv"
)

# KEGG dotplot

png(
  "results/figures/enrichment/KEGG_dotplot.png",
  width = 1500,
  height = 1200,
  res = 150
)

dotplot(kegg_results)

dev.off()
