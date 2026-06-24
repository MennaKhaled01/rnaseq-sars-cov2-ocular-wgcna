library(WGCNA)

options(stringsAsFactors = FALSE)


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

# Choose soft threshold

powers <- c(
  1:20
)

sft <- pickSoftThreshold(
  datExpr,
  powerVector = powers,
  verbose = 5
)

# Soft threshold plot

png(
  "results/figures/WGCNA/soft_threshold.png",
  width = 1400,
  height = 700
)

par(
  mfrow = c(1,2)
)

plot(
  sft$fitIndices[,1],
  -sign(sft$fitIndices[,3]) *
    sft$fitIndices[,2],
  xlab = "Soft Power",
  ylab = "Scale Free Topology Model Fit",
  type = "n"
)

text(
  sft$fitIndices[,1],
  -sign(sft$fitIndices[,3]) *
    sft$fitIndices[,2],
  labels = powers
)

plot(
  sft$fitIndices[,1],
  sft$fitIndices[,5],
  xlab = "Soft Power",
  ylab = "Mean Connectivity",
  type = "n"
)

text(
  sft$fitIndices[,1],
  sft$fitIndices[,5],
  labels = powers
)

dev.off()

# Select power

softPower <- 12

# Build network

net <- blockwiseModules(
  datExpr,
  power = softPower,
  TOMType = "unsigned",
  minModuleSize = 30,
  reassignThreshold = 0,
  mergeCutHeight = 0.25,
  numericLabels = FALSE,
  pamRespectsDendro = FALSE,
  saveTOMs = FALSE,
  verbose = 3
)

# Save module colors

module_colors <- data.frame(
  Gene = colnames(datExpr),
  Module = net$colors
)

write.csv(
  module_colors,
  "results/WGCNA/module_colors.csv",
  row.names = FALSE
)

pdf(
  "results/figures/WGCNA/module_dendrogram.pdf",
  width = 14,
  height = 8
)

plotDendroAndColors(
  net$dendrograms[[1]],
  labels2colors(net$colors),
  "Modules",
  dendroLabels = FALSE,
  hang = 0.03
)

dev.off()

# Module eigengenes

MEs <- moduleEigengenes(
  datExpr,
  net$colors
)$eigengenes

write.csv(
  MEs,
  "results/WGCNA/module_eigengenes.csv"
)

# Create infection trait

trait <- ifelse(
  metadata$treatment == "CoV2",
  1,
  0
)

trait <- data.frame(
  Infection = trait
)

# Module trait correlation

moduleTraitCor <- cor(
  MEs,
  trait,
  use = "p"
)

png(
  "results/figures/WGCNA/module_trait_heatmap.png",
  width = 1200,
  height = 900
)

labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = colnames(trait),
  yLabels = names(MEs),
  ySymbols = names(MEs),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = round(
    moduleTraitCor,
    2
  ),
  setStdMargins = FALSE,
  cex.text = 0.8,
  zlim = c(-1,1)
)

dev.off()