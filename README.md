# RNASeq_Analysis_Gastric_Cancer
Comprehensive RNA-Seq differential expression and functional enrichment analysis of gastric cancer samples using R (DESeq2, clusterProfiler, and visualization tools).

---

### 🧫 Overview  
This project demonstrates a complete **RNA-Seq data analysis pipeline** for gastric cancer (GSE19826).  
It includes dataset retrieval, preprocessing, differential expression analysis, annotation, visualization, and enrichment (GO and KEGG) — all using **R** and **Bioconductor** packages.

---

### 📂 Project Structure  
RNASeq_Analysis_Gastric_Cancer
>> Data
  - gse19826_filtered_counts.csv
  - gse19826_filtered_metadata.csv
>> Results
  - DEG_results_GSE19826.csv
  - with_gene_symbol.csv
  - expr_sig_unique.csv
  - top_var_genes.csv
  - enrichment_results
>> Scripts
  - Installing required packages
  - Dataset selection and preparation
  - Differential expression analysis using DESeq2 tool
  - Visualization
  - Annotation and biological insights
  - Heat map of most 50 significant genes
  - Gene Enrichment
  - RNASeq_Analysis_GC.rmd
>> README.md

---

### ⚙️ Steps Performed  
1. **Dataset Download (GEOquery)** – Downloaded and filtered gastric cancer and normal tissue samples.  
2. **Differential Expression (DESeq2)** – Identified significantly up/downregulated genes.  
3. **Annotation (hgu133plus2.db)** – Mapped probe IDs to gene symbols, Entrez IDs, and full gene names.  
4. **Visualization** – Created PCA plots, heatmaps, and volcano plots for DEGs.  
5. **Enrichment Analysis (clusterProfiler)** – Conducted GO Biological Process and KEGG Pathway enrichment.

---

### 📊 Tools and Packages Used  
- **R & Bioconductor**  
  - `DESeq2`, `GEOquery`, `clusterProfiler`, `org.Hs.eg.db`, `enrichplot`,  
    `EnhancedVolcano`, `pheatmap`, `ggplot2`, `dplyr`, `AnnotationDbi`
- **Dataset:** [GSE19826 - Gastric Cancer (GEO)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE19826)

---

### 📈 Key Outcomes  
- Identified significantly **dysregulated genes** between gastric cancer and normal samples.  
- Annotated DEGs with **gene symbols** and **biological descriptions**.  
- Visualized differential patterns through **volcano plots**, **PCA**, and **heatmaps**.  
- Found enriched **GO terms** and **KEGG pathways** associated with gastric cancer progression.

---

### 🧩 Future Work  
- Validate DEGs in **independent gastric cancer datasets** (e.g., TCGA-STAD).  
- Integrate **lncRNA** and **mRNA** data for biomarker discovery.  
- Develop **survival and prognostic models** using top candidate genes.

---

### 👨‍🔬 Author  
**Fahiz Mohammed**  
*MSc Bioinformatics | Cancer Transcriptomics & Biomarker Discovery*  
📧 fzpanthappilakkal@gmail.com  
🔗 www.linkedin.com/in/fahiz-mohammed-68130421b

---

⭐ *If you find this project useful, please consider giving it a star on GitHub!*
