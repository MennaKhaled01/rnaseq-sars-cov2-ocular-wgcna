# SARS-CoV-2 Infection Response in Human Ocular Tissues: Integrated DESeq2 and WGCNA Analysis

A bulk RNA-seq analysis workflow investigating the transcriptional response to SARS-CoV-2 infection across three human ocular tissue types: cornea, limbus, and sclera. Using publicly available data from GEO accession GSE164073, this project combines differential expression analysis with Weighted Gene Co-expression Network Analysis (WGCNA) to move beyond individual gene-level findings toward a network-level understanding of the host immune response in infected ocular tissues. All analyses were performed in RStudio.

---

## Biological Background

ACE2 and TMPRSS2, the receptor and priming protease required for SARS-CoV-2 entry, are co-expressed in the superficial epithelium of the cornea, limbus, and conjunctiva, establishing the anatomical basis for ocular susceptibility (Collin et al., 2021). The original study generating GSE164073 directly confirmed productive infection of cornea, limbus, and sclera cells from human donor tissue, with limbal cells showing the highest viral load (Sharma et al., 2021). Transcriptional profiling identified a host response dominated by NF-kB-mediated inflammatory signaling, with chemokines, TNF-alpha-induced genes, and complement components among the most strongly upregulated features across all three tissue types.

This project re-analyzes that dataset using DESeq2 and WGCNA to characterize not only which genes are differentially expressed but how they organize into co-regulated modules, and which hub genes within infection-associated modules represent the most central nodes of the host response.

**References**

1. Collin, J., Queen, R., Zerti, D., Dorgau, B., et al. (2021). Co-expression of SARS-CoV-2 entry genes in the superficial adult human conjunctival, limbal and corneal epithelium suggests an additional route of entry via the ocular surface. *Ocular Surface*, 19, 190–200.
2. Sharma, A., Brezgin, B., Shilova, O., Ioannidis, C., et al. (2021). SARS-CoV-2 infects human adult donor eyes and hESC-derived ocular epithelium. *Cell Stem Cell*, 28(7), 1205–1220. PMID: 34004152

---

## Objectives

- Identify differentially expressed genes associated with SARS-CoV-2 infection across cornea, limbus, and sclera while controlling for tissue-specific variation
- Characterize the biological pathways altered by infection using GO and KEGG enrichment analysis
- Construct a weighted gene co-expression network from VST-transformed expression data
- Identify infection-correlated gene modules and their functional themes
- Extract hub genes from significant modules using module membership and gene significance criteria
- Integrate DESeq2 and WGCNA results to reduce thousands of dysregulated genes to a shortlist of high-confidence candidate biomarkers

---

## Dataset

**Publication:**
Sharma A, Brezgin B, Shilova O, Ioannidis C et al.
*SARS-CoV-2 infects human adult donor eyes and hESC-derived ocular epithelium.*
Cell Stem Cell (2021). PMID: 34004152

| Field | Details |
|---|---|
| GEO Accession | [GSE164073](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE164073) |
| Organism | *Homo sapiens* |
| Tissues | Cornea, Limbus, Sclera |
| Conditions | Mock-treated, SARS-CoV-2 infected |
| Total samples | 18 |

**Sample distribution:**

| Tissue | Mock | SARS-CoV-2 |
|---|---|---|
| Cornea | 3 | 3 |
| Limbus | 3 | 3 |
| Sclera | 3 | 3 |

---

## Project Structure

```
wgcna/
├── scripts/
│   ├── DESeq2_analysis.R           # DESeq2 differential expression analysis and visualization
│   ├── enrichment.R                # GO and KEGG enrichment on DEGs (clusterProfiler)
│   ├── WGCNA_Data_Prepare.R        # VST transformation and gene variance filtering
│   ├── WGCNA_Analysis.R            # Network construction and module detection
│   ├── WGCNA_hub.R                 # Hub gene identification (MM and GS filtering)
│   ├── WGCNA_Enrichment.R          # Functional enrichment of WGCNA modules
│   └── integrated_analysis.R       # DEG and hub gene intersection, biomarker shortlisting
├── data/
│   ├── raw/
│   │   ├── count_matrix.csv        # Raw gene-level count matrix
│   │   └── metadata.csv            # Sample condition and tissue annotations

└── results/
    ├── DESeq2/
    │   ├── DEG_tables/
    │   │   ├── DESeq2_results_all.csv          # Full DESeq2 results for all genes
    │   │   ├── DESeq2_results_with_symbols.csv # Results with gene symbols appended
    │   │   └── significant_DEGs.csv            # Filtered significant DEGs (padj < 0.05)
    │   ├── normalized_data/
    │   │   └── VST_matrix.csv                  # Variance-stabilized expression matrix
    │   └── dds.rds                             # Saved DESeqDataSet object
    ├── WGCNA/
    │   ├── datExpr.csv                         # Expression matrix used for network construction
    │   ├── gene_variance.csv                   # Per-gene variance values used for filtering
    │   ├── module_colors.csv                   # Gene-to-module color assignments
    │   ├── module_eigengenes.csv               # Module eigengene values per sample
    │   ├── hub_genes/
    │   │   ├── all_genes.csv                   # MM and GS values for all genes
    │   │   ├── hub_genes.csv                   # All hub genes passing MM and GS thresholds
    │   │   ├── magenta_hub_genes.csv           # Hub genes from the Magenta module (r = 0.96)
    │   │   └── purple_hub_genes.csv            # Hub genes from the Purple module (r = 0.60)
    │   ├── modules/                            # Per-module gene lists
    │   ├── networks/                           # Network adjacency and TOM files
    │   ├── GO_hub_genes.csv                    # GO enrichment results for hub gene modules
    │   └── KEGG_hub_genes.csv                  # KEGG enrichment results for hub gene modules
    ├── enrichment/
    │   ├── GO_BP_results.csv                   # GO biological process enrichment (all DEGs)
    │   └── KEGG_results.csv                    # KEGG pathway enrichment (all DEGs)
    ├── figures/
    │   ├── DESeq2/
    │   │   ├── PCA.png
    │   │   ├── MA_plot.png
    │   │   ├── Volcano_plot.png
    │   │   ├── sample_distance_heatmap.png
    │   │   └── DEG_heatmap.png
    │   ├── WGCNA/
    │   │   ├── soft_threshold.png
    │   │   ├── sample_clustering.png
    │   │   ├── module_dendrogram.png
    │   │   ├── module_dendrogram.pdf
    │   │   ├── module_trait_heatmap.png
    │   │   ├── GO_hub_genes.png
    │   │   └── KEGG_hub_genes.png
    │   └── enrichment/
    │       ├── GO_dotplot.png
    │       └── KEGG_dotplot.png
    └── tables/
        ├── candidate_biomarkers.csv            # 18 candidate biomarkers (DEG ∩ hub gene)
        └── candidate_biomarkers_ranked.csv     # Ranked by combined evidence score
```

---

## Workflow

```
Count Matrix
│
├── DESeq2
│   ├── Differential Expression Analysis (~ tissue + treatment)
│   ├── PCA
│   ├── MA Plot
│   ├── Volcano Plot
│   ├── Sample Distance Heatmap
│   └── DEG Heatmap
│
├── Functional Enrichment (clusterProfiler)
│   ├── GO Biological Process, Molecular Function, Cellular Component
│   └── KEGG Pathway Enrichment
│
├── Variance Stabilizing Transformation (VST)
│
├── WGCNA
│   ├── Soft Threshold Selection
│   ├── Network Construction (top 5,000 most variable genes)
│   ├── Module Detection (hierarchical clustering + dynamic tree cutting)
│   ├── Module-Trait Correlation (infection status)
│   └── Hub Gene Identification (|MM| > 0.8, |GS| > 0.5)
│
└── Integrated Analysis
    └── DEGs ∩ Hub Genes = High-confidence candidate biomarkers
```

---

## Analysis Details

### Differential Expression Analysis

Differential expression was modeled using **DESeq2** with the following design, which estimates the effect of SARS-CoV-2 infection while controlling for tissue-specific baseline differences:

```r
design = ~ tissue + treatment
```

The multi-tissue design is important here: cornea, limbus, and sclera have distinct transcriptional identities, and failure to account for tissue as a covariate would confound the infection signal with tissue-level variation.

### WGCNA Network Construction

Expression data were variance-stabilizing transformed before network construction. The top **5,000 most variable genes** were selected to reduce noise while retaining the genes most likely to carry biologically meaningful co-expression signal. A weighted co-expression network was then built using WGCNA, with the soft-thresholding power chosen to approximate scale-free topology.

### Hub Gene Criteria

Hub genes were defined within infection-associated modules using two simultaneous thresholds:

| Criterion | Threshold |
|---|---|
| Module Membership (MM) | > 0.8 |
| Gene Significance (GS) | > 0.5 |

MM measures how correlated a gene is with its module eigengene, reflecting how central it is to the network. GS measures how strongly the gene correlates with the trait of interest, in this case infection status. Genes passing both thresholds are both highly connected within the module and directly associated with the biological condition being studied.

---

## Usage

Scripts are designed to be run sequentially in RStudio:

```r
source("scripts/DESeq2_analysis.R")
source("scripts/enrichment.R")
source("scripts/WGCNA_Data_Prepare.R")
source("scripts/WGCNA_Analysis.R")
source("scripts/WGCNA_hub.R")
source("scripts/WGCNA_Enrichment.R")
source("scripts/integrated_analysis.R")
```

---

## Key Results

### Differential Expression

| Metric | Value |
|---|---|
| Samples analyzed | 18 |
| DESeq2 design | ~ tissue + treatment |
| Significant DEGs (padj < 0.05) | Available in results/DESeq2/ |

PCA demonstrated clear separation between infected and mock-treated samples, with tissue type also accounting for a portion of the variance, consistent with the multi-tissue experimental design.

### WGCNA Modules

| Module | Correlation with Infection |
|---|---|
| Magenta | 0.96 |
| Purple | 0.60 |

The Magenta module showed a particularly strong positive correlation with infection status, making it the primary target for hub gene extraction and functional interpretation.

### Integrated Analysis

Intersection of DESeq2 results with WGCNA hub genes produced **18 high-confidence candidate biomarkers** that are both significantly differentially expressed and central to infection-associated co-expression networks.

---

## Biological Interpretation

SARS-CoV-2 infection of human ocular tissues induces a coordinated immune-inflammatory transcriptional program, consistent with what the original study observed: strong NF-kB-mediated signaling, chemokine induction, and upregulation of TNF-alpha response genes across all three tissue types (Sharma et al., 2021). GO enrichment identified non-canonical NF-kB signal transduction, cell chemotaxis, and regulation of inflammatory responses as dominant biological process terms. KEGG analysis confirmed this with enrichment of NF-kB signaling, TNF signaling, and the coronavirus disease pathway. WGCNA further showed that these changes are not isolated but organized into structured co-expression modules, with the Magenta module (r = 0.96 with infection status) representing the most tightly coordinated response.

The 18 candidate biomarkers produced by intersecting DEGs with hub genes fall into four functionally coherent groups. NF-kB regulators (TNFAIP3, RELB, IRAK2, ZC3H12A) reflect both activation and counter-regulation of the central inflammatory pathway, with TNFAIP3 (A20) acting as a negative feedback node. Complement components (C3, CFB) point to innate immune amplification as a defining feature of the ocular antiviral response. Chemokines and cytokines (CXCL6, TNFSF14, TNFAIP6) mediate immune cell recruitment, consistent with the chemotaxis GO terms. SOD2 reflects the oxidative stress burden accompanying immune activation.

Together, the results describe a self-consistent transcriptional state in which NF-kB-driven inflammation, complement activation, chemokine signaling, and oxidative stress responses are simultaneously engaged in SARS-CoV-2-infected ocular tissues, with the 18 candidate biomarkers representing the genes most central to this coordinated network-level response.

---

## Tools and Packages

| Tool | Purpose |
|---|---|
| DESeq2 | Differential expression modeling |
| WGCNA | Weighted gene co-expression network analysis |
| clusterProfiler | GO and KEGG enrichment analysis |
| org.Hs.eg.db | Human gene annotation database |
| EnhancedVolcano | Volcano plot visualization |
| pheatmap | Heatmap generation |
| ggplot2 | Data visualization |

---

## Reproducibility

All analyses were implemented as modular, numbered R scripts and run in RStudio. Scripts are designed to be executed sequentially, with intermediate outputs saved to `results/` at each step. The workflow can be adapted to other multi-tissue or multi-condition RNA-seq datasets by replacing the count matrix and metadata files.

---

## Author

**Menna Khaled**


Research focus: RNA-seq analysis, whole-genome sequencing, functional genomics, network biology, and bioinformatics pipeline development in microbial and human disease contexts.
