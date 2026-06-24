library(WGCNA)

# Read expression matrix

datExpr <- read.csv(
  "results/WGCNA/datExpr.csv",
  row.names = 1,
  check.names = FALSE
)

# Read metadata

metadata <- read.csv(
  "data/raw/metadata.csv",
  row.names = 1
)

# Read module assignments

module_colors <- read.csv(
  "results/WGCNA/module_colors.csv"
)

# Read module eigengenes

MEs <- read.csv(
  "results/WGCNA/module_eigengenes.csv",
  row.names = 1
)

# Create infection trait

trait <- ifelse(
  metadata$treatment == "CoV2",
  1,
  0
)

# Gene significance

GS <- as.data.frame(
  cor(
    datExpr,
    trait,
    use = "p"
  )
)

colnames(GS) <- "GS"

# Module membership

MM <- as.data.frame(
  cor(
    datExpr,
    MEs,
    use = "p"
  )
)

# Build results table

hub_data <- data.frame(
  Gene = colnames(datExpr),
  Module = module_colors$Module,
  GS = GS$GS,
  MM_magenta = MM$MEmagenta,
  MM_purple = MM$MEpurple
)

# Save all genes

write.csv(
  hub_data,
  "results/WGCNA/hub_genes/all_genes.csv",
  row.names = FALSE
)

# Magenta hub genes

magenta_hubs <- hub_data[
  hub_data$Module == "magenta" &
    abs(hub_data$MM_magenta) > 0.8 &
    abs(hub_data$GS) > 0.5,
]

# Purple hub genes

purple_hubs <- hub_data[
  hub_data$Module == "purple" &
    abs(hub_data$MM_purple) > 0.8 &
    abs(hub_data$GS) > 0.5,
]

# Save hub genes

write.csv(
  magenta_hubs,
  "results/WGCNA/hub_genes/magenta_hub_genes.csv",
  row.names = FALSE
)

write.csv(
  purple_hubs,
  "results/WGCNA/hub_genes/purple_hub_genes.csv",
  row.names = FALSE
)

# Combined hub genes

hub_genes <- rbind(
  magenta_hubs,
  purple_hubs
)

write.csv(
  hub_genes,
  "results/WGCNA/hub_genes/hub_genes.csv",
  row.names = FALSE
)