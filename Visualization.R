#Load required libraries
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(EnhancedVolcano)
library(dplyr)

#load the required data
dds <- readRDS("C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Results/dds_gse19826.rds")
res <- readRDS("C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Results/res_gse19826.rds")
meta_filtered <- read.csv("C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Data/gse19826_filtered_metadata.csv", row.names = 1)

#Volcano plot
EnhancedVolcano(res,
                lab = rep('', nrow(res)),  # no labels
                x = 'log2FoldChange',
                y = 'padj',
                pCutoff = 0.05,
                FCcutoff = 1.0,
                xlim = c(-5, 5),    # balanced x-axis
                ylim = c(0, 50),    # better y-axis fit
                pointSize = 1.0,    # smaller points
                title = 'Gastric Cancer vs Normal',
                subtitle = 'DESeq2 Differential Expression',
                caption = 'Cutoff: padj < 0.05, |log2FC| > 1',
                legendPosition = 'right'
)

#PCA Plot
rld <- rlog(dds, blind = TRUE)
plotPCA(rld, intgroup = "condition")

#Heat map
sig_res <- subset(res, padj < 0.05 & abs(log2FoldChange) > 1)
top_genes <- head(rownames(sig_res), 50)
mat <- assay(rld)[top_genes, ]
pheatmap(mat, scale = "row", annotation_col = meta_filtered)

