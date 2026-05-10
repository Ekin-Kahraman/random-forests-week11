# 01_explore: load the cleft lip dog SNP dataset, run basic checks, and
# save a cleaned copy for the modelling script.

library(tidyverse)
library(here)
library(janitor)
library(skimr)

# Load PLINK-format SNP data (space-separated). clean_names() turns
# "chr25.11293074_A" into "chr25_11293074_a".
dogs <- read_table(
  here("data", "dogs_imputed_reduced.tsv"),
  show_col_types = FALSE
) |>
  clean_names()

# Dimensions and column types
dim(dogs)
glimpse(dogs)

# Missing values per column. Workshop expects this check.
dogs |>
  summarise(across(everything(), ~ sum(is.na(.)))) |>
  pivot_longer(everything(), names_to = "column", values_to = "n_missing") |>
  filter(n_missing > 0)

# Duplicate row check
sum(duplicated(dogs))

# Phenotype balance: PLINK uses 1 = unaffected, 2 = affected.
dogs |> count(phenotype)

# Phenotype counts plot
dir.create(here("outputs"), showWarnings = FALSE)

phenotype_plot <- dogs |>
  mutate(phenotype = factor(
    if_else(phenotype == 2, "affected", "unaffected"),
    levels = c("affected", "unaffected")
  )) |>
  ggplot(aes(x = phenotype, fill = phenotype)) +
  geom_bar() +
  scale_fill_manual(values = c("affected" = "#E63946",
                               "unaffected" = "#457B9D")) +
  labs(x = NULL, y = "Count", title = "Phenotype distribution") +
  theme_minimal() +
  theme(legend.position = "none")

ggsave(here("outputs", "phenotype_counts.png"),
       phenotype_plot, width = 5, height = 4)

# Genotype frequency for the first six SNPs (sample, not all 45)
genotype_plot <- dogs |>
  select(starts_with("chr")) |>
  select(1:6) |>
  pivot_longer(everything(), names_to = "snp", values_to = "genotype") |>
  ggplot(aes(x = factor(genotype))) +
  geom_bar(fill = "steelblue") +
  facet_wrap(~ snp, scales = "free_y") +
  labs(x = "Genotype (0/1/2)", y = "Count",
       title = "Genotype distribution, sample of six SNPs") +
  theme_minimal()

ggsave(here("outputs", "genotype_distributions.png"),
       genotype_plot, width = 8, height = 5)

# Save cleaned dataset so the modelling script doesn't have to redo
# the parsing every time.
dogs |>
  select(-fid, -iid, -pat, -mat, -sex) |>
  mutate(phenotype = factor(
    if_else(phenotype == 2, "affected", "unaffected"),
    levels = c("affected", "unaffected")
  )) |>
  write_csv(here("data", "cleft_lip_clean.csv"))
