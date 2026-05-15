# Week 11: Machine Learning, Random Forests

5023B Workshop 3. Predicting cleft lip in dogs from SNP genotypes (Greer et al. 2015 PLOS Genetics, 280 dogs, 45 SNPs after dropping pedigree and ID columns).

## Submission note

Submitted late. The IT lab session was missed; the work here is a clean catch-up run against `data/dogs_imputed_reduced.tsv` from `UEABIO/5023B@2026:files/`, following the workshop chapter exactly.

## Structure

```
data/dogs_imputed_reduced.tsv   raw input (PLINK format)
data/cleft_lip_clean.csv        written by 01_explore.R
scripts/01_explore.R            data exploration + cleaned csv
scripts/02_model.R              logistic regression + random forest + comparison
outputs/                        plots, model objects, metrics tables
```

## Run

```r
install.packages(c("tidyverse", "tidymodels", "ranger", "vip",
                   "here", "janitor", "skimr"))

source("scripts/01_explore.R")
source("scripts/02_model.R")
source("scripts/03_validate_outputs.R")
```

GitHub Actions rebuilds the analysis and validates the generated outputs on every push.

## Results

Both models on the same 80/20 stratified test set (seed 42):

| Metric | Logistic regression | Random forest |
| --- | --- | --- |
| AUC | 0.792 | 0.673 |
| Sensitivity (default threshold) | 0.56 | 0.06 |
| Specificity (default threshold) | 0.83 | 1.00 |
| Accuracy (default threshold) | 0.75 | 0.73 |

Best mtry from 5-fold cross-validation in this run: 7 (mean CV-AUC 0.776, std_err 0.040). The workshop chapter prints 12 in its worked example (mean CV-AUC 0.748, std_err 0.040 in this run). The intervals overlap heavily; the curve is genuinely flat across mtry from 4 upward. Full table in `outputs/rf_tuning_metrics.csv`.

Top SNP by random forest permutation importance: `chr26_3008718_t` (importance 0.018, more than twice the runner-up `chr27_20762397_c` at 0.007). 15 of the 45 SNPs have negative permutation importance, meaning shuffling them slightly improved test accuracy. That is what permutation importance looks like for noise predictors in a small dataset and is not a bug.

Logistic regression's largest absolute coefficients put `chr29_39749180_c`, `chr26_3008718_t`, and `chr27_22451184_c` at the top. Both models agree that `chr26_3008718` matters.

## Reflection on model choice

Logistic regression wins by 12 percentage points of AUC on this dataset. The signal is additive across SNPs, and 280 dogs against 45 predictors is small enough that the random forest cannot recover its variance-reduction advantage. Logistic regression also gives a coefficient per SNP that a breeder can read directly.

Random forest would have an advantage if the genetics of cleft lip involved strong non-linear effects or SNP-SNP interactions. The 12-point AUC gap is direct evidence against that here: if epistasis were doing real work, the forest should have caught it.

## Q4: explaining a single dog's prediction to a breeder

Logistic regression is more useful here. For any one dog, you can take its genotype at each SNP, multiply by the coefficient for that SNP, and add up the contributions. The result is a per-dog explanation: "this dog carries the risk allele at chr26 position 3008718, which adds X to the predicted log-odds of cleft lip." A breeder can use that to make decisions about pairing.

Random forest feature importance does not give you that. Importance scores tell you which SNPs were important across the whole training population, not which SNPs mattered for this specific dog. Two dogs flagged at-risk by the same forest could be flagged for completely different reasons, and the importance plot averages over both.

The key limitation of random forest feature importance is that it is a global summary, not a per-dog breakdown. Getting per-dog explanations from a random forest needs a separate technique like SHAP or LIME, which the workshop does not cover.
