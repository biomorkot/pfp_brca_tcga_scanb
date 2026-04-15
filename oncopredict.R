library(ComplexHeatmap)
library(readxl)
library(openxlsx)
library(dplyr)
library(circlize)
library(tibble)
library(dplyr)
library(stringr)
library(oncoPredict)
library(pls)

meta <- readxl::read_excel("scanb_with_risks_tcga_median.xlsx") 

# Specify the file path
file_path_expr_tcga <- "expr_tpmlog2.txt"

# Read the CSV with gene expression values, rows = genes, columns = patients
log2tpm_filtered <- read.table(file_path_expr_tcga)

head(log2tpm_filtered[,1:5])


common_patients <- meta$GEX.assay

log2tpm_filtered <- log2tpm_filtered[, colnames(log2tpm_filtered) %in% common_patients]


all(colnames(log2tpm_filtered) == meta$GEX.assay)



# Z-score per gene (row-wise)
expr_z <- t(scale(t(log2tpm_filtered)))

# Replace NA (genes with zero variance, если есть)
expr_z[is.na(expr_z)] <- 0

# Final test expression matrix
#testExprData <- log2tpm_filtered
testExprData <- expr_z
testExprData <- as.matrix(testExprData)
mode(testExprData) <- "numeric"

#  training data (from oncoPredict repository) 
trainingExprData <- readRDS("GDSC2_Expr (RMA Normalized and Log Transformed).rds")
trainingPtype    <- readRDS("GDSC2_Res.rds")

# Keep only drugs of interest
drug_list <- c("Docetaxel_1007", "5-Fluorouracil_1073", "Paclitaxel_1080",
               "Gemcitabine_1190", "Tamoxifen_1199", "Fulvestrant_1200",
               "Epirubicin_1511", "Cyclophosphamide_1512", "Fulvestrant_1816",
               "Vincristine_1818", "Docetaxel_1819", "Zoledronate_1802",
               "Cisplatin_1005")

trainingPtype_sub <- trainingPtype[, colnames(trainingPtype) %in% drug_list, drop=FALSE]
na_ratio <- colMeans(is.na(trainingPtype_sub))
trainingPtype_sub <- trainingPtype_sub[, na_ratio < 0.5, drop=FALSE]
trainingPtype_sub <- trainingPtype_sub[complete.cases(trainingPtype_sub), , drop=FALSE]
trainingExprData_sub <- trainingExprData[, rownames(trainingPtype_sub), drop=FALSE]

trainingPtype_sub <- as.matrix(trainingPtype_sub)
mode(trainingPtype_sub) <- "numeric"

# --- Step 5: Match genes between training and test ---
common_genes <- intersect(rownames(trainingExprData_sub), rownames(testExprData))
trainingExprData_final <- trainingExprData_sub[common_genes, , drop=FALSE]
testExprData_final     <- testExprData[common_genes, , drop=FALSE]

cat("Expr samples:", ncol(trainingExprData_final), "\n")
cat("Phenotype samples:", nrow(trainingPtype_sub), "\n")

# --- Step 6: Run oncoPredict ---
result <- calcPhenotype(
  trainingExprData = trainingExprData_final,
  trainingPtype    = trainingPtype_sub,
  testExprData     = testExprData_final,
  batchCorrect     = "none",
  powerTransformPhenotype = TRUE,
  removeLowVaryingGenes = 0.2,
  minNumSamples = 10,
  selection = 1,
  printOutput = TRUE,
  pcr = TRUE,
  removeLowVaringGenesFrom = "rawData",
  report_pc = TRUE,
  cc = FALSE,
  percent = 80,
  rsq = TRUE,
  folder = FALSE
)


write.table(result, "oncopredict_SCANB.txt",
            sep = "\t", 
            row.names = TRUE, 
            col.names = TRUE,
            quote = FALSE)

