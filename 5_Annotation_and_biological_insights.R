#Load required libraries
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(EnhancedVolcano)
library(dplyr)

# Load the data
res <- readRDS("C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Results/res_gse19826.rds")

#Extract Significant genes
sig_res <- subset(res, padj < 0.05 & abs(log2FoldChange) > 1)
sig_res <- na.omit(sig_res)
dim(sig_res)
head(sig_res)


# Install if needed
if (!requireNamespace("hgu133plus2.db", quietly = TRUE)) {
  BiocManager::install("hgu133plus2.db")
}
library(hgu133plus2.db)
library(AnnotationDbi)

# Adding gene symbol column
sig_res$symbol <- mapIds(hgu133plus2.db,
                         keys = rownames(sig_res),
                         column = "SYMBOL",
                         keytype = "PROBEID",
                         multiVals = "first")

# Adding Entrez ID
sig_res$entrez <- mapIds(hgu133plus2.db,
                         keys = rownames(sig_res),
                         column = "ENTREZID",
                         keytype = "PROBEID",
                         multiVals = "first")

# Adding full gene names / descriptions
sig_res$gene_title <- mapIds(hgu133plus2.db,
                             keys = rownames(sig_res),
                             column = "GENENAME",
                             keytype = "PROBEID",
                             multiVals = "first")

# Remove ambiguous or NA ones
sig_res <- sig_res[!is.na(sig_res$symbol), ]

# View annotated table
head(sig_res)
dim(sig_res)

write.csv(sig_res,"C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Results/with_gene_symbol.csv")
