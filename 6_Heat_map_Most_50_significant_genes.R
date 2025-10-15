#Load required libraries
library(DESeq2)
library(ggplot2)
library(pheatmap)
library(EnhancedVolcano)
library(dplyr)

# Read your annotated mapping
annot <- read.csv("C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Results/with_gene_symbol.csv", stringsAsFactors = FALSE)
head(annot)
dim(annot)

# Read your expression matrix (replace file name as needed)
exprSet <- read.csv("C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Data/gse19826_filtered_counts.csv")
head(exprSet)

# Keep only the significant genes present in annotation
expr_sig <- merge(exprSet, annot, by = "probeid")
dim(expr_sig)
head(expr_sig)


# Check how many duplicates exist
dup_genes <- expr_sig$symbol[duplicated(expr_sig$symbol)]
length(dup_genes)
head(dup_genes)  # see some duplicated gene symbols

# Identify numeric columns (expression values)
numeric_cols <- sapply(expr_sig, is.numeric)

# Calculate variance across samples for each probe
expr_sig$var <- apply(expr_sig[, numeric_cols], 1, var)

library(dplyr)

expr_sig_unique <- expr_sig %>%
  group_by(symbol) %>%         # group by gene symbol
  slice_max(var) %>%               # keep the probe with highest variance
  ungroup()

head(expr_sig_unique)
write.csv(expr_sig_unique, "C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Results/expr_sig_unique.csv")

# Set gene symbols as row names
rownames(expr_sig_unique) <- expr_sig_unique$symbol

# Extract only expression columns
numeric_cols <- sapply(expr_sig_unique, is.numeric)
expr_sig_mat <- expr_sig_unique[, numeric_cols]

# Convert to matrix
expr_sig_mat <- as.matrix(expr_sig_mat)

# Scale the data for better visualization (Z score Normalization)
# Scale each row (gene)
expr_sig_scaled <- t(scale(t(expr_sig_mat)))

# Heatmap of Top 50 genes
top_var_genes <- expr_sig_unique %>% 
  arrange(desc(var)) %>% 
  head(50)   # top 50 most variable genes

top_mat <- as.matrix(top_var_genes[, numeric_cols])
top_mat <- t(scale(t(top_mat)))

rownames(top_mat) <- top_var_genes$symbol

pheatmap(top_mat,
         show_rownames = TRUE,
         show_colnames = TRUE,
         color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
         main = "Top 50 Most Variable Genes")

# PCA plot to see sample clustering
# Install if not already
install.packages("ggfortify")

# Load it
library(ggfortify)

# Then run your PCA plot again
pca <- prcomp(t(expr_sig_mat), scale. = TRUE)

autoplot(pca,
         data = data.frame(Sample = colnames(expr_sig_mat)),
         x = 1, y = 2,
         main = "PCA of Samples")

#save the results
write.csv(top_var_genes, "C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Results/top_var_genes.csv", row.names = FALSE)

