library(survival)
library(readxl)
library(tibble)
library(dplyr)
library(openxlsx)


genes <- c(
  "RAB27B","FNIP2","RAB27A","GSDMB","TSG101","CHMP2B","CHMP5",
  "TYRO3","CHMP4B","RAB11A","GSDMD","GSDME",
  "CHMP3","RRAGC","ALG2","VPS4B","RIPK3",
  "CHMP2A","CHMP1A","NINJ1","FLOT2","VPS4A","FLOT1","SDCBP",
  "CHMP7", "LAMTOR1","FLCN","RRAGA","VPS37A",
  "ZDHHC5","VPS28", "CHMP4C","SMPD1","MLKL",
  "PDCD6IP","CHMP6", "IST1","RAB11B","LAMTOR4",
  "ZDHHC9","LITAF","MVB12B",
  "CHMP1B", "DFNB59", "DFNA5", "USP21", "USP24", "ITCH", "ZDHHC7", "OTUD4", "PRKAA1", 
  "LYPLA2", "CASP1", "CASP4", "CHMP4A", "PJVK"
)

# Prep meta from SCANB

file_path <- "Supplementary Data Table 1.xlsx"
meta <- read_excel(file_path)

meta <- subset(meta, meta$Follow.up.cohort == TRUE) # Followup
meta <- subset(meta, NCN.Subtype != "unclassified") 

meta$pT[meta$pT %in% c("T1a", "T1b", "T1c", "T1mi")] <- "T1_merged"


rnaseq <- read.table("expr_tpmlog2.txt") 
rnaseq <- rnaseq[rownames(rnaseq) %in% genes, , drop = FALSE]

missed_genes <- setdiff(genes, rownames(rnaseq))

# Synchronize metadata and expression data
common_patients <- intersect(colnames(rnaseq), meta$GEX.assay)

rnaseq_filtered_common <- as.matrix(rnaseq[, common_patients])
meta_common <- meta[match(common_patients, meta$GEX.assay), ]

meta_common <- meta_common[meta_common$GEX.assay %in% common_patients, ]
meta_common <- meta_common[match(common_patients, meta_common$GEX.assay), ]

meta_common$OS_days <- as.numeric(meta_common$OS_days)
meta_common$OS_event <- as.numeric(meta_common$OS_event)

# Check OS_days in what are calculated
meta_common$OS_days  

# Check AGE in what was measured in 5years gaps
meta_common$`Age (5-year range, e.g., 35(31-35), 40(36-40), 45(41-45) etc.)`

# prep rnaseq for testing (original dataset will be used for testing only)
rnaseq_filtered_common <- t(rnaseq_filtered_common)
all(rownames(rnaseq_filtered_common) == meta_common$GEX.assay)

meta_test_original <- meta_common
rnaseq_test_original <- rnaseq_filtered_common

# =============================================================================
# TCGA AS TRAINING SET 
# =============================================================================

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

# Convert 2 and 3 → 1
meta_tcga_filtered <- meta_tcga_filtered %>%
  mutate(PATH_N_STAGE_duplicate = case_when(
    PATH_N_STAGE_duplicate %in% c("2", "3") ~ "1",
    TRUE ~ PATH_N_STAGE_duplicate
  ))

# Convert column to factor
meta_tcga_filtered$PATH_N_STAGE_duplicate <- factor(meta_tcga_filtered$PATH_N_STAGE_duplicate,
                                                    levels = c("0","1"))

unique(meta_tcga_filtered$PATH_N_STAGE_duplicate)

# five year intervals
meta_tcga_filtered <- meta_tcga_filtered %>%
  dplyr::mutate(
    AGE_5Y_INTERVAL = cut(
      AGE,
      breaks = seq(0, 100, by = 5),
      right = TRUE,
      labels = paste(seq(5, 100, by = 5),
                     "(", seq(1, 96, by = 5), "-", seq(5, 100, by = 5), ")", sep = "")
    )
  )

meta_tcga_filtered$AGE_5Y_INTERVAL_VALUE <- as.numeric(sub("\\(.*", "", meta_tcga_filtered$AGE_5Y_INTERVAL))

meta_tcga_filtered$AGE_5Y_INTERVAL_VALUE

meta_tcga <- meta_tcga_filtered

#  Extract patient IDs (first 12 characters)
tcga_sample_ids <- substr(colnames(log2tpm_filtered), 1, 12)

# Remove duplicate patients (keep first occurrence)
dup_idx <- !duplicated(tcga_sample_ids)
log2tpm_filtered_unique <- log2tpm_filtered[, dup_idx]
tcga_sample_ids_unique <- tcga_sample_ids[dup_idx]

# Update column names to patient-level IDs
colnames(log2tpm_filtered_unique) <- tcga_sample_ids_unique

# 3 Match with your metadata
common_patients <- intersect(tcga_sample_ids_unique, meta_tcga$PATIENT_ID)

# 4 Subset both datasets to common patients
log2tpm_matched <- log2tpm_filtered_unique[, common_patients]
meta_matched <- meta_tcga[meta_tcga$PATIENT_ID %in% common_patients, ]

# Transpose TCGA matrix to patients x genes
rnaseq_tcga <- t(log2tpm_matched)  # now rows = patients, columns = genes

# Prepare TCGA data for training
meta_tcga_train <- meta_matched[match(rownames(rnaseq_tcga), meta_matched$PATIENT_ID), ]
all(rownames(rnaseq_tcga) == meta_tcga_train$PATIENT_ID)  # should be TRUE

# Prepare survival object for TCGA training
meta_tcga_train$OS_event <- as.numeric(meta_tcga_train$OS_STATUS_duplicate)
meta_tcga_train$OS_days <- meta_tcga_train$OS_MONTHS

# Filter out NA survival data
meta_tcga_train <- meta_tcga_train[!is.na(meta_tcga_train$OS_days) & !is.na(meta_tcga_train$OS_event), ]
rnaseq_tcga_train <- rnaseq_tcga[rownames(rnaseq_tcga) %in% meta_tcga_train$PATIENT_ID, ]

surv_time_tcga <- as.numeric(meta_tcga_train$OS_days)
surv_time_tcga[surv_time_tcga == 0] <- 0.1
status_tcga <- as.numeric(meta_tcga_train$OS_event)
y_tcga_train <- Surv(surv_time_tcga, status_tcga)

# =============================================================================
# Lasso Cox only on TCGA 
# =============================================================================

set.seed(123)
cvfit_tcga <- glmnet::cv.glmnet(rnaseq_tcga_train, y_tcga_train, family = "cox", nfolds = 10) 
mod_tcga <- cvfit_tcga$glmnet.fit
lambda_optimal_tcga <- cvfit_tcga$lambda.min 
lambda_optimal_tcga <- 0.015 # Set lambda value chosen according to data analysis 


betas_tcga <- as.vector(coef(mod_tcga, s = lambda_optimal_tcga))
beta.positive_tcga <- colnames(rnaseq_tcga_train)[betas_tcga > 0]
beta.negative_tcga <- colnames(rnaseq_tcga_train)[betas_tcga < 0]

allnames_tcga <- names(coef(mod_tcga)[, ncol(coef(mod_tcga))]
                       [order(coef(mod_tcga)[, ncol(coef(mod_tcga))], decreasing = TRUE)])
cols_tcga <- rep("darkgrey", length(allnames_tcga))
cols_tcga[allnames_tcga %in% beta.positive_tcga] <- "seagreen3"
cols_tcga[allnames_tcga %in% beta.negative_tcga] <- "hotpink"

par(mar = c(3, 4, 4, 5))
plotmo::plot_glmnet(mod_tcga,
                    label = FALSE, s = lambda_optimal_tcga, col = cols_tcga,
                    xlab = expression(log ~ ~lambda), ylab = expression(beta)
)
title("Lasso Cox on TCGA    \n\n")



# Concordance on TCGA train for Cox Lasso
predictions_tcga_train <- predict(mod_tcga, newx = rnaseq_tcga_train, s = lambda_optimal_tcga)
cindex_tcga_train <- suppressWarnings(survConcordance(y_tcga_train ~ predictions_tcga_train)$concordance)
cat("C-index on TCGA (train):", cindex_tcga_train, "\n")

coef_mat_tcga <- as.matrix(coef(cvfit_tcga, s = lambda_optimal_tcga))
nz_tcga <- which(coef_mat_tcga != 0)
res_tcga <- data.frame(
  features = rownames(coef_mat_tcga)[nz_tcga],
  coeffs = coef_mat_tcga[nz_tcga, 1],
  stringsAsFactors = FALSE
)
res_tcga <- res_tcga[res_tcga$features != "(Intercept)", ]
print("Lasso Cox coefficients from TCGA:")
print(res_tcga)

# =============================================================================
# Apply Lasso Cox to original dataset 
# =============================================================================


# Keep only common genes between TCGA and original dataset
common_genes_lasso <- intersect(colnames(rnaseq_test_original), colnames(rnaseq_tcga_train))
rnaseq_test_filtered <- rnaseq_test_original[, common_genes_lasso, drop = FALSE]

# Add gene score to original test set using TCGA-trained model
predictions_test_original <- predict(mod_tcga, newx = rnaseq_test_filtered, s = lambda_optimal_tcga)
meta_test_original$Gene_score <- as.numeric(predictions_test_original)

# Check Lasso Cox performance on original dataset
pred_test_original <- as.numeric(predict(mod_tcga, newx = rnaseq_test_filtered, s = lambda_optimal_tcga))
y_test_original <- with(meta_test_original, Surv(as.numeric(pmax(OS_days, 0.1)), as.numeric(OS_event)))
cindex_test_lasso <- survConcordance(y_test_original ~ pred_test_original)$concordance
cat("C-index on original dataset (Lasso Cox from TCGA):", cindex_test_lasso, "\n")

# =============================================================================
# Final formula on TCGA 
# =============================================================================

library(survival)
library(dplyr)
library(rms)

# Prepare TCGA data for final model
meta_tcga_train$pT <- as.character(meta_tcga_train$PATH_T_STAGE_duplicate)
meta_tcga_train$pT[meta_tcga_train$pT == "1"] <- "T1_merged"
meta_tcga_train$pT[meta_tcga_train$pT == "2"] <- "T2" 
meta_tcga_train$pT[meta_tcga_train$pT == "3"] <- "T3"
meta_tcga_train$pT[meta_tcga_train$pT == "4"] <- "T4"
meta_tcga_train$pT <- factor(meta_tcga_train$pT)

# Remove rows with NA in pT
meta_tcga_train <- meta_tcga_train[!is.na(meta_tcga_train$pT), ]

final_df_tcga <- meta_tcga_train %>%
  mutate(
    Gene_score = as.numeric(predictions_tcga_train),
    AGE = AGE_5Y_INTERVAL_VALUE,
    Subtype = SUBTYPE, # Not used in final model
    OS_DAYS = as.numeric(OS_days),
    OS_STATUS = as.numeric(OS_event),
    pT = pT,
    LN = PATH_N_STAGE_duplicate # Not used in final model
  )



cox_formula_tcga <- Surv(OS_DAYS, OS_STATUS) ~ Gene_score + pT + AGE + LN

final_model_tcga_clean <- coxph(cox_formula_tcga, data = final_df_tcga_clean)
summary(final_model_tcga_clean)

# Missing summary
vars_in_model_tcga <- all.vars(cox_formula_tcga)
missing_summary_tcga <- sapply(final_df_tcga[vars_in_model_tcga], function(x) sum(is.na(x)))
missing_summary_tcga

# =============================================================================
# Apply final model to original dataset (TESTING)
# =============================================================================

# And check it on original test set 
meta_test_final <- meta_test_original %>%
  mutate(
    AGE = `Age (5-year range, e.g., 35(31-35), 40(36-40), 45(41-45) etc.)`,
    Subtype = factor(NCN.Subtype), # Use original levels
    pT = factor(pT, levels = levels(meta_tcga_train$pT)), # Use TCGA factor levels
    OS_DAYS = OS_days / 30,
    OS_STATUS = OS_event, 
    LN = as.factor(LN)
  )

# Remove rows with NA in pT to match training
meta_test_final <- meta_test_final[!is.na(meta_test_final$pT), ]

meta_test_final$General_risk_score <- predict(final_model_tcga_clean, newdata = meta_test_final, type = "lp")

y_test_final <- with(meta_test_final, Surv(OS_DAYS, OS_STATUS))

cindex_test_final <- survConcordance(y_test_final ~ meta_test_final$General_risk_score)$concordance
cat("C-index on original dataset (Final model from TCGA):", cindex_test_final, "\n")

summary(final_model_tcga)$coefficients


# =============================================================================
# Summary
# =============================================================================

cat("\n=== SUMMARY ===\n")
cat("TCGA dataset (training):", nrow(meta_tcga_train), "patients\n")
cat("Original dataset (testing):", nrow(meta_test_final), "patients\n")
cat("Lasso Cox C-index - TCGA:", round(cindex_tcga_train, 3), "\n")
cat("Lasso Cox C-index - Original:", round(cindex_test_lasso, 3), "\n")
cat("Final Cox C-index - Original:", round(cindex_test_final, 3), "\n")



# -------------------------------
# 1. LASSO RISK SCORES (TCGA TRAIN)
# -------------------------------
predictions_tcga_train <- predict(mod_tcga, newx = rnaseq_tcga_train, s = lambda_optimal_tcga)
meta_tcga_train$Lasso_risk_score <- as.numeric(predictions_tcga_train)


median_lasso_train <- median(meta_tcga_train$Lasso_risk_score, na.rm = TRUE)
meta_tcga_train$Lasso_risk_group <- ifelse(meta_tcga_train$Lasso_risk_score >= median_lasso_train, "High", "Low")

# -------------------------------
# 2. FINAL FORMULA RISK SCORES (TCGA TRAIN)
# -------------------------------
meta_tcga_train$Final_risk_score <- predict(final_model_tcga, newdata = final_df_tcga, type = "lp")


median_final_train <- median(meta_tcga_train$Final_risk_score, na.rm = TRUE)
meta_tcga_train$Final_risk_group <- ifelse(meta_tcga_train$Final_risk_score >= median_final_train, "High", "Low")

# -------------------------------
# 3. LASSO RISK SCORES (TEST ORIGINAL)
# -------------------------------

meta_test_final$Lasso_risk_score <- NA


patients_meta <- meta_test_final$GEX.assay
patients_rnaseq <- rownames(rnaseq_test_filtered)


common_patients <- intersect(patients_meta, patients_rnaseq)


pred_common <- predict(mod_tcga, newx = rnaseq_test_filtered[common_patients, , drop=FALSE], s = lambda_optimal_tcga)

meta_test_final$Lasso_risk_score[match(common_patients, patients_meta)] <- as.numeric(pred_common)


median_lasso_test <- median(meta_test_final$Lasso_risk_score, na.rm = TRUE)
meta_test_final$Lasso_risk_group <- ifelse(meta_test_final$Lasso_risk_score >= median_lasso_test, "High", "Low")


# -------------------------------
# 4. FINAL FORMULA RISK SCORES (TEST ORIGINAL)
# -------------------------------
meta_test_final$Final_risk_score <- predict(final_model_tcga, newdata = meta_test_final, type = "lp")

median_final_test <- median(meta_test_final$Final_risk_score, na.rm = TRUE)
meta_test_final$Final_risk_group <- ifelse(meta_test_final$Final_risk_score >= median_final_test, "High", "Low")


write.xlsx(meta_tcga_train, file = "tcga_with_risks.xlsx")
write.xlsx(meta_test_final, file = "scanb_with_risks.xlsx")









