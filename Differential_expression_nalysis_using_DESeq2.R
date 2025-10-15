library(DESeq2)
library(ggplot2)
library(pheatmap)
library(EnhancedVolcano)
library(dplyr)

#Load the data 
exprs_filtered <- read.csv("C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Data/gse19826_filtered_counts.csv", row.names = 1)
meta_filtered <- read.csv("C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Data/gse19826_filtered_metadata.csv", row.names = 1)

# Check the data
dim(exprs_filtered)
head(exprs_filtered[, 1:5])

head(meta_filtered)
table(meta_filtered$condition)

#Create DESeq2 Dataset
dds <- DESeqDataSetFromMatrix(countData = round(exprs_filtered),
                              colData = meta_filtered,
                              design = ~ condition)

# Run DESeq2 analysis
dds <- DESeq(dds)

# Check the summary
resultsNames(dds)

# Extract the results
res <- results(dds, contrast = c("condition", "Cancer", "Normal"))
summary(res)

# sort the most significant genes
resOrdered <- res[order(res$padj), ]
head(resOrdered)

# Filter significant genes
sig_res <- subset(resOrdered, padj < 0.05 & abs(log2FoldChange) > 1)
nrow(sig_res)  # number of significant DEGs

# Save this to csv
write.csv(as.data.frame(sig_res), "C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Results/DEG_results_GSE19826.csv")

# Save DESeq2 objects for future use
saveRDS(dds, "C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Results/dds_gse19826.rds")
saveRDS(res, "C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Results/res_gse19826.rds")
