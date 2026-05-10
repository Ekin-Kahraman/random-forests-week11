# 02_model: logistic regression baseline (Workshop 2) + random forest
# (Workshop 3) on the same cleft lip dataset. Both models are evaluated
# on the identical held-out test set so the comparison is direct.
#
# Run 01_explore.R first (writes data/cleft_lip_clean.csv).

library(tidymodels)
library(tidyverse)
library(ranger)
library(vip)
library(here)
library(janitor)

# ── Data ─────────────────────────────────────────────────────────────────
# Re-read from the raw file with clean_names(), matching the workshop.
dogs <- read_table(
  here("data", "dogs_imputed_reduced.tsv"),
  show_col_types = FALSE
) |>
  clean_names()

dogs_model <- dogs |>
  select(-fid, -iid, -pat, -mat, -sex) |>
  mutate(phenotype = factor(
    if_else(phenotype == 2, "affected", "unaffected"),
    levels = c("affected", "unaffected")
  ))

dogs_model |> count(phenotype)

# ── Train/test split ────────────────────────────────────────────────────
# 80/20 stratified by phenotype, seed 42. Same split is reused for both
# models so any difference in performance is the model, not the split.
set.seed(42)
dog_split <- initial_split(dogs_model, prop = 0.8, strata = phenotype)
dog_train <- training(dog_split)
dog_test  <- testing(dog_split)

# ── Logistic regression ─────────────────────────────────────────────────
# Recipe normalises so coefficients are on a comparable scale across SNPs.
logistic_recipe <- recipe(phenotype ~ ., data = dog_train) |>
  step_naomit(all_predictors(), all_outcomes()) |>
  step_normalize(all_numeric_predictors())

logistic_fit <- workflow() |>
  add_recipe(logistic_recipe) |>
  add_model(logistic_reg() |> set_engine("glm") |> set_mode("classification")) |>
  fit(data = dog_train)

logistic_preds <- logistic_fit |>
  predict(dog_test, type = "prob") |>
  bind_cols(logistic_fit |> predict(dog_test, type = "class")) |>
  bind_cols(dog_test |> select(phenotype))

logistic_preds |> roc_auc(truth = phenotype, .pred_affected)

metric_set(sensitivity, specificity, accuracy)(
  logistic_preds, truth = phenotype, estimate = .pred_class
)

conf_mat(logistic_preds, truth = phenotype, estimate = .pred_class)

# Top SNPs by absolute coefficient (log-odds scale).
logistic_coefficients <- logistic_fit |>
  extract_fit_parsnip() |>
  tidy() |>
  filter(term != "(Intercept)") |>
  arrange(desc(abs(estimate)))

logistic_coefficients |> slice_head(n = 10)

# ── Random forest ───────────────────────────────────────────────────────
# Random forests are scale-invariant so no normalisation step.
rf_recipe <- recipe(phenotype ~ ., data = dog_train) |>
  step_naomit(all_predictors(), all_outcomes())

rf_spec <- rand_forest(
  mtry  = tune(),
  trees = 500,
  min_n = 5
) |>
  set_engine("ranger", importance = "permutation") |>
  set_mode("classification")

rf_workflow <- workflow() |>
  add_recipe(rf_recipe) |>
  add_model(rf_spec)

# 5-fold CV stratified by phenotype.
set.seed(42)
dog_folds <- vfold_cv(dog_train, v = 5, strata = phenotype)

# 15 mtry values from 2 up to 40.
rf_grid <- grid_regular(
  mtry(range = c(2, 40)),
  levels = 15
)

rf_tuned <- rf_workflow |>
  tune_grid(
    resamples = dog_folds,
    grid      = rf_grid,
    metrics   = metric_set(roc_auc)
  )

autoplot(rf_tuned)

# Means and standard errors across the 5 folds at every mtry. Used to
# check whether the curve has a sharp peak or is flat within noise.
rf_tuning_metrics <- rf_tuned |>
  collect_metrics() |>
  filter(.metric == "roc_auc") |>
  arrange(mtry) |>
  select(mtry, mean, std_err)
rf_tuning_metrics

best_mtry <- rf_tuned |> select_best(metric = "roc_auc")
best_mtry

# Seed before the final fit. ranger uses internal RNG when sampling
# predictors at each split; without a seed here, permutation importance
# values shift slightly across runs.
set.seed(42)
rf_final <- rf_workflow |>
  finalize_workflow(best_mtry) |>
  fit(data = dog_train)

rf_preds <- rf_final |>
  predict(dog_test, type = "prob") |>
  bind_cols(rf_final |> predict(dog_test, type = "class")) |>
  bind_cols(dog_test |> select(phenotype))

# ── Evaluation ──────────────────────────────────────────────────────────
conf_mat(rf_preds, truth = phenotype, estimate = .pred_class)

metric_set(sensitivity, specificity, accuracy)(
  rf_preds, truth = phenotype, estimate = .pred_class
)

rf_preds |>
  roc_curve(truth = phenotype, .pred_affected) |>
  autoplot() +
  labs(title = "ROC curve, random forest")

# Youden index: threshold that maximises sensitivity + specificity − 1.
roc_points <- rf_preds |>
  roc_curve(truth = phenotype, .pred_affected)

best_threshold <- roc_points |>
  mutate(j_index = sensitivity + specificity - 1) |>
  slice_max(j_index, n = 1)

best_threshold

chosen_threshold <- best_threshold$.threshold[1]

rf_preds <- rf_preds |>
  mutate(.pred_class_custom = factor(
    if_else(.pred_affected > chosen_threshold,
            "affected", "unaffected"),
    levels = c("affected", "unaffected")
  ))

conf_mat(rf_preds, truth = phenotype, estimate = .pred_class_custom)

# ── Feature importance ──────────────────────────────────────────────────
rf_importance <- rf_final |>
  extract_fit_parsnip() |>
  vi(method = "model")

rf_importance |> arrange(desc(Importance)) |> slice_head(n = 10)

importance_plot <- rf_final |>
  extract_fit_parsnip() |>
  vip(num_features = 20, aesthetics = list(fill = "steelblue")) +
  labs(title = "Random forest, top 20 SNPs by permutation importance") +
  theme_minimal()

ggsave(here("outputs", "permutation_importance.png"),
       importance_plot, width = 7, height = 6)

# ── Model comparison ────────────────────────────────────────────────────
# Both models on identical test set, threshold-independent comparison.
auc_compare <- bind_rows(
  rf_preds       |> roc_auc(truth = phenotype, .pred_affected) |> mutate(model = "Random forest"),
  logistic_preds |> roc_auc(truth = phenotype, .pred_affected) |> mutate(model = "Logistic regression")
) |>
  select(model, .estimate) |>
  arrange(desc(.estimate))

auc_compare

roc_compare_plot <- bind_rows(
  rf_preds       |> roc_curve(truth = phenotype, .pred_affected) |> mutate(model = "Random forest"),
  logistic_preds |> roc_curve(truth = phenotype, .pred_affected) |> mutate(model = "Logistic regression")
) |>
  ggplot(aes(x = 1 - specificity, y = sensitivity, colour = model)) +
  geom_line(linewidth = 1) +
  geom_abline(linetype = "dashed", colour = "grey50") +
  scale_colour_manual(values = c(
    "Random forest"       = "#E63946",
    "Logistic regression" = "#457B9D"
  )) +
  labs(x = "1 - Specificity", y = "Sensitivity", colour = NULL,
       title = "ROC curves, random forest vs logistic regression",
       subtitle = "Both evaluated on the same held-out test set") +
  theme_minimal() +
  theme(legend.position = "bottom")

ggsave(here("outputs", "roc_comparison.png"),
       roc_compare_plot, width = 7, height = 5)

# ── Save artefacts ──────────────────────────────────────────────────────
dir.create(here("outputs"), showWarnings = FALSE)
saveRDS(logistic_fit,            here("outputs", "logistic_fit.rds"))
saveRDS(logistic_preds,          here("outputs", "logistic_preds.rds"))
saveRDS(rf_tuned,                here("outputs", "rf_tuned.rds"))
saveRDS(rf_final,                here("outputs", "rf_final.rds"))
saveRDS(rf_preds,                here("outputs", "rf_preds.rds"))
write_csv(logistic_coefficients,  here("outputs", "logistic_coefficients.csv"))
write_csv(rf_importance,          here("outputs", "permutation_importance.csv"))
write_csv(auc_compare,            here("outputs", "auc_comparison.csv"))
write_csv(rf_tuning_metrics,      here("outputs", "rf_tuning_metrics.csv"))
