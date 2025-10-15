# Load necessary libraries
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(ggplot2)

# Read your significant gene list
sig_genes <- read.csv("C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Results/top_var_genes.csv")

# Check column names
head(sig_genes)

# Extract the Entrez ID vector
gene_list <- as.character(sig_genes$entrez)

#GO Enrichment
ego <- enrichGO(
  gene          = gene_list,
  OrgDb         = org.Hs.eg.db,
  keyType       = "ENTREZID",
  ont           = "BP",            # BP: Biological Process
  pAdjustMethod = "BH",
  pvalueCutoff  = 0.05,
  qvalueCutoff  = 0.2
)

# View top enriched terms
head(ego)

# Barplot of top GO terms
barplot(ego, showCategory = 10, title = "GO Biological Process Enrichment")

