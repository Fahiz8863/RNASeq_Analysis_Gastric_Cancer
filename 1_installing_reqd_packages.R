# Install Bioconductor manager
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

# Core RNA-Seq analysis packages
BiocManager::install(c("DESeq2", "apeglm", "EnhancedVolcano", "pheatmap",
                       "org.Hs.eg.db", "AnnotationDbi", "clusterProfiler",
                       "enrichplot", "ggplot2", "dplyr"))

# For downloading datasets (we’ll use one of these later)
BiocManager::install(c("GEOquery", "recount3", "TCGAbiolinks"))

library(DESeq2)
library(ggplot2)
library(pheatmap)
library(EnhancedVolcano)

