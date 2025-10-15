library(GEOquery)

# Download GEO dataset
gset <- getGEO("GSE19826", GSEMatrix = TRUE)
length(gset)   # Check how many expression sets

# Extract the first one
gset <- gset[[1]]

# View the expression data
exprs_data <- exprs(gset)
head(exprs_data[, 1:5])

# View sample information (metadata)
meta_data <- pData(gset)
head(meta_data[, 1:6])

unique(meta_data$source_name_ch1)

# Create condition column
meta_data$condition <- NA

meta_data$condition[grep("gastric cancer tissue", meta_data$source_name_ch1, ignore.case = TRUE)] <- "Cancer"
meta_data$condition[grep("normal gastric tissue", meta_data$source_name_ch1, ignore.case = TRUE)] <- "Normal"

# Filter only Cancer and Normal samples
meta_filtered <- meta_data[meta_data$condition %in% c("Cancer", "Normal"), ]

# Subset expression data to match filtered metadata
exprs_filtered <- exprs_data[, rownames(meta_filtered)]

# Check
table(meta_filtered$condition)

# Simplify metadata file
# Keep only relevant columns
meta_filtered <- meta_filtered[, c("title", "condition")]
rownames(meta_filtered) <- colnames(exprs_filtered)
head(meta_filtered)

# Save the data into csv files
write.csv(exprs_filtered, "C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Data/gse19826_filtered_counts.csv")
write.csv(meta_filtered, "C:/Users/HP/Desktop/Fahiz/RNAseq_cancer_project/Data/gse19826_filtered_metadata.csv")


