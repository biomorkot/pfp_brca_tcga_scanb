library("TCGAbiolinks")         
library("SummarizedExperiment") 


query <- TCGAbiolinks::GDCquery(
  project = "TCGA-BRCA",
  data.category = "Transcriptome Profiling",
  data.type = "Gene Expression Quantification",
  workflow.type = "STAR - Counts",
  experimental.strategy = "RNA-Seq",
  sample.type = c("Primary Tumor")
)

# The next line downloads TCGA data 
TCGAbiolinks::GDCdownload(query = query, method = "api") 


dat <- TCGAbiolinks::GDCprepare(query = query)

# CONVERTATION to log2TMP
# Extract TPM values (already normalized by TCGA)
tpm <- SummarizedExperiment::assays(dat)$tpm_unstrand

# Convert to log2(TPM + 1)
log2tpm <- log2(tpm + 1)

# Check the result
log2tpm[1:5, 1:5]

# Extract Ensembl IDs and corresponding gene names
gene_info <- as.data.frame(SummarizedExperiment::rowData(dat))

# Check what columns are available
colnames(gene_info)

# Create a mapping table
gene_info$gene_id <- sub("\\..*$", "", gene_info$gene_id)  # remove version suffix
rownames(log2tpm) <- sub("\\..*$", "", rownames(log2tpm)) # same for expression matrix

# Merge gene names
gene_info <- gene_info[, c("gene_id", "gene_name")]
gene_info <- gene_info[!duplicated(gene_info$gene_id), ]

# Keep only genes that exist in both log2TPM and annotation
gene_info <- gene_info[gene_info$gene_id %in% rownames(log2tpm), ]

# Match order
gene_info <- gene_info[match(rownames(log2tpm), gene_info$gene_id), ]

# Rename rows of log2tpm to gene symbols
rownames(log2tpm) <- gene_info$gene_name

# Remove duplicates (some genes appear multiple times in Ensembl)
log2tpm <- log2tpm[!duplicated(rownames(log2tpm)), ]

# Write to save to for you
write.csv(log2tpm, file = "log2tpm_tcga.csv")

library(xCell)


log2tpm <- as.matrix(log2tpm)

dim(log2tpm)          # гены x пациенты
head(rownames(log2tpm))
summary(log2tpm[,1])

log2tpm <- log2tpm[complete.cases(log2tpm), ]

xcell_tcga <- xCellAnalysis(log2tpm)

write.csv(
  xcell_tcga,
  file = "xcell_TCGA_BRCA_results.csv"
)



