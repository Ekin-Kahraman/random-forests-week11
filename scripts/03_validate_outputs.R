#!/usr/bin/env Rscript
# Validate generated workshop outputs.

library(readr)

required_files <- c(
  "data/cleft_lip_clean.csv",
  "outputs/auc_comparison.csv",
  "outputs/rf_tuning_metrics.csv",
  "outputs/permutation_importance.csv",
  "outputs/logistic_coefficients.csv",
  "outputs/roc_comparison.png",
  "outputs/permutation_importance.png",
  "outputs/logistic_fit.rds",
  "outputs/rf_final.rds"
)

missing <- required_files[!file.exists(required_files)]
if (length(missing) > 0) {
  stop("Missing required output files: ", paste(missing, collapse = ", "))
}

empty <- required_files[file.info(required_files)$size == 0]
if (length(empty) > 0) {
  stop("Empty output files: ", paste(empty, collapse = ", "))
}

clean <- read_csv("data/cleft_lip_clean.csv", show_col_types = FALSE)
if (nrow(clean) != 280) {
  stop("Expected 280 dogs, found ", nrow(clean))
}
if (!"phenotype" %in% names(clean)) {
  stop("Clean data missing phenotype column")
}
if (!all(c("affected", "unaffected") %in% unique(clean$phenotype))) {
  stop("Clean data does not contain both phenotype classes")
}

auc <- read_csv("outputs/auc_comparison.csv", show_col_types = FALSE)
if (!all(c("model", ".estimate") %in% names(auc))) {
  stop("AUC table missing expected columns")
}
if (nrow(auc) != 2 || any(auc$.estimate < 0 | auc$.estimate > 1)) {
  stop("AUC table has invalid estimates")
}

tuning <- read_csv("outputs/rf_tuning_metrics.csv", show_col_types = FALSE)
if (!all(c("mtry", "mean", "std_err") %in% names(tuning))) {
  stop("Tuning table missing expected columns")
}
if (nrow(tuning) < 10 || any(tuning$mean < 0 | tuning$mean > 1)) {
  stop("Tuning table has invalid ROC-AUC values")
}

importance <- read_csv("outputs/permutation_importance.csv", show_col_types = FALSE)
if (!all(c("Variable", "Importance") %in% names(importance))) {
  stop("Permutation-importance table missing expected columns")
}
if (nrow(importance) < 20) {
  stop("Permutation-importance table has too few predictors")
}

message("Validated random forest workshop outputs")
