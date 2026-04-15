# if (!require("BiocManager", quietly = TRUE))
# install.packages("BiocManager")
# BiocManager::install("ConsensusClusterPlus")
library(ConsensusClusterPlus)
library(readxl)
library(openxlsx)
library(dplyr)


genes <- c(
  "RAB27B", "FNIP2", "RAB27A", "GSDMB", "TSG101", "CHMP2B", "CHMP5",
  "TYRO3", "CHMP4B", "RAB11A", "GSDMD", "GSDME",
  "CHMP3", "RRAGC", "ALG2", "VPS4B", "RIPK3",
  "CHMP2A", "CHMP1A", "NINJ1", "FLOT2", "VPS4A", "FLOT1", "SDCBP",
  "CHMP7", "LAMTOR1", "FLCN", "RRAGA", "VPS37A",
  "ZDHHC5", "VPS28", "CHMP4C", "SMPD1", "MLKL",
  "PDCD6IP", "CHMP6", "IST1", "RAB11B", "LAMTOR4",
  "ZDHHC9", "LITAF", "MVB12B",
  "CHMP1B", "DFNB59", "DFNA5", "USP21", "USP24", "ITCH", "ZDHHC7", "OTUD4", "PRKAA1",
  "LYPLA2", "CASP1", "CASP4", "CHMP4A", "PJVK"
)

### SCANB

file_path <- "Supplementary Data Table 1.xlsx"
meta <- read_excel(file_path)

meta <- subset(meta, meta$Follow.up.cohort == TRUE) # Followup
meta <- subset(meta, NCN.Subtype != "unclassified")

rnaseq <- read.table("expr_tpmlog2.txt")
rnaseq <- rnaseq[rownames(rnaseq) %in% genes, , drop = FALSE]

# Synchronize metadata and expression data
common_patients <- intersect(colnames(rnaseq), meta$GEX.assay)

rnaseq_filtered_common <- as.matrix(rnaseq[, common_patients])
dim(rnaseq_filtered_common)

# Now filter by gene list
rnaseq_numeric <- data.frame(rnaseq_filtered_common, check.names = FALSE)

d <- sweep(rnaseq_numeric, 1, apply(rnaseq_numeric, 1, median, na.rm = T))
d <- as.matrix(d)

dim(d)
# Should be: [number of genes] × [number of patients]

# Check a few names
head(rownames(d)) # Should be gene IDs
head(colnames(d)) # Should be patient IDs

sum(is.na(d))

#  d is now ready for ConsensusClusterPlus analysis
title <- "SCAN_B"
results <- ConsensusClusterPlus(d,
  maxK = 5, reps = 25, pItem = 0.7, pFeature = 1, 
  title = title, clusterAlg = "pam", distance = "pearson",
  seed = 126, plot = "png"
)

results[[2]][["consensusMatrix"]][1:5, 1:5]

results[[2]][["consensusTree"]]

results[[2]][["consensusClass"]][1:5]

icl <- calcICL(results, title = title, plot = "png")

icl[["clusterConsensus"]]

icl$itemConsensus

write.table(icl$itemConsensus,
  "consensus_SCANB.txt",
  sep = "\t", quote = FALSE, row.names = F
)


### TCGA

file_path_expr_tcga <- "log2tpm_tcga.csv"

log2tpm_filtered <- read.csv(file_path_expr_tcga, row.names = 1, check.names = FALSE)
log2tpm_filtered <- log2tpm_filtered[rownames(log2tpm_filtered) %in% genes, , drop = FALSE]

dim(log2tpm_filtered)
head(log2tpm_filtered[, 1:5])

file_path_meta_tcga <- "meta_tcga.xlsx"
meta_tcga <- read_excel(file_path_meta_tcga)

colnames(meta_tcga)

table(meta_tcga$PATH_N_STAGE_duplicate)

# Remove X
meta_tcga_filtered <- meta_tcga %>%
  filter(PATH_N_STAGE_duplicate != "X")

# Convert column to factor
meta_tcga_filtered$PATH_N_STAGE_duplicate <- factor(meta_tcga_filtered$PATH_N_STAGE_duplicate,
  levels = c("0", "1")
)

unique(meta_tcga_filtered$PATH_N_STAGE_duplicate)

meta_tcga <- meta_tcga_filtered

#  Extract patient IDs (first 12 characters)
tcga_sample_ids <- substr(colnames(log2tpm_filtered), 1, 12)

# Remove duplicate patients (keep first occurrence)
dup_idx <- !duplicated(tcga_sample_ids)
log2tpm_filtered_unique <- log2tpm_filtered[, dup_idx]
tcga_sample_ids_unique <- tcga_sample_ids[dup_idx]

# Update column names to patient-level IDs
colnames(log2tpm_filtered_unique) <- tcga_sample_ids_unique

# Match with metadata
common_patients <- intersect(tcga_sample_ids_unique, meta_tcga$PATIENT_ID)

# 4 Subset both datasets to common patients
log2tpm_matched <- log2tpm_filtered_unique[, common_patients]
meta_matched <- meta_tcga[meta_tcga$PATIENT_ID %in% common_patients, ]

rnaseq_tcga <- t(log2tpm_matched) 

# Prepare TCGA data for training
meta_tcga_train <- meta_matched[match(rownames(rnaseq_tcga), meta_matched$PATIENT_ID), ]
all(rownames(rnaseq_tcga) == meta_tcga_train$PATIENT_ID) # should be TRUE

dim(rnaseq_tcga)

rnaseq_tcga <- t(rnaseq_tcga)

rnaseq_numeric <- data.frame(rnaseq_tcga, check.names = FALSE)

d <- sweep(rnaseq_numeric, 1, apply(rnaseq_numeric, 1, median, na.rm = T))
d <- as.matrix(d)

# Should be: [number of genes] × [number of patients]
dim(d)
# Should be: [number of genes] × [number of patients]

# Check a few names
head(rownames(d)) # Should be gene IDs
head(colnames(d)) # Should be patient IDs

sum(is.na(d))

#  d is now ready for ConsensusClusterPlus analysis
title <- "consensus_clusters_TCGA"
results <- ConsensusClusterPlus(d,
  maxK = 8, reps = 50, pItem = 0.8, pFeature = 1,
  title = title, clusterAlg = "hc", distance = "pearson",
  seed = 126, plot = "png"
)

results[[2]][["consensusMatrix"]][1:5, 1:5]

results[[2]][["consensusTree"]]

results[[2]][["consensusClass"]][1:5]

icl <- calcICL(results, title = title, plot = "png")

icl[["clusterConsensus"]]

icl$itemConsensus

write.table(icl$itemConsensus,
  "consensus_for_1_to_8_l_tcga.txt",
  sep = "\t", quote = FALSE, row.names = F
)
