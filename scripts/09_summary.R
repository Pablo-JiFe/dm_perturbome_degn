suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
})

source("scripts/_config.R")

pca <- read_tsv("results/perturbome_pca_variance.tsv", show_col_types = FALSE)
parallel <- read_tsv("results/perturbome_parallel_analysis.tsv", show_col_types = FALSE)
breadth_test <- read_tsv("results/breadth_superclass_test.tsv", show_col_types = FALSE)
deg <- read_tsv("results/degeneracy_structural_summary.tsv", show_col_types = FALSE)
deg_null <- read_tsv("results/degeneracy_null_summary_9999.tsv", show_col_types = FALSE)
sens <- read_tsv("results/sensitivity/model_sensitivity.tsv", show_col_types = FALSE)
metrics <- read_tsv("results/perturbome_metrics.tsv", show_col_types = FALSE)
pairwise_breadth <- readr::read_tsv("results/breadth_superclass_pairwise.tsv")
effector_comp_summ <- readRDS("results/effector_comp_summ.RDS")
sources_to_del_data <- readRDS("results/source_to_del_data.RDS")
summary_deaffer <- readr::read_tsv("results/summary_deaffer.tsv")


pc_at <- function(fraction) {
  pca$pc[which(pca$cumulative >= fraction)[[1L]]]
}

rho_sens <- sens |>
  filter(
    min_synapses == PRIMARY_MIN_SYNAPSES,
    effector_grouping == PRIMARY_EFFECTOR_GROUP,
    scenario %in% c("primary", "rho")
  )

threshold_sens <- sens |>
  filter(
    rho == PRIMARY_RHO,
    effector_grouping == PRIMARY_EFFECTOR_GROUP,
    scenario %in% c("primary", "synapse_threshold")
  )

taxonomy_sens <- sens |>
  filter(
    rho == PRIMARY_RHO,
    min_synapses == PRIMARY_MIN_SYNAPSES,
    scenario %in% c("primary", "effector_taxonomy")
  )





paper_evidence <- bind_rows(
  tibble(
    section = "specialist_generalist",
    statistic = c(
      "breadth_1q",
      "median_breadth",
      "breadth_3q",
      "kruskal_p",
      "epsilon_squared",
      "superclass_median_breadth_range",
      "n_nonSig_wilcox",
      "n_significant_wilcox"
    ),
    value = c(
      summary((metrics$breadth[metrics$active]))[2],
      summary((metrics$breadth[metrics$active]))[3],
      summary((metrics$breadth[metrics$active]))[5],

      breadth_test$p_value[[1L]],
      breadth_test$epsilon_squared[[1L]],
      breadth_test$median_range[[1L]],
      sum(pairwise_breadth$p_adj>0.05),
      sum(!pairwise_breadth$p_adj>0.05)
    )
  ),
  tibble(
    section = "degeneracy",
    statistic = c(
      "median_nearest_distinct_type_cosine",
      "median_out_neighbor_jaccard",
      "median_in_neighbor_jaccard",
      "fraction_direct_edge",
      "fraction_same_superclass",
      "fraction_same_dominantEffector",
      "null_median_nearest_distinct_type_cosine",
      "null_median_out_neighbor_jaccard",
      "null_median_in_neighbor_jaccard",
      "null_fraction_direct_edge",
      "null_fraction_same_superclass",
      "null_fraction_same_dominantEffector",
      "pval_median_nearest_distinct_type_cosine",
      "pval_median_out_neighbor_jaccard",
      "pval_median_in_neighbor_jaccard",
      "pval_fraction_direct_edge",
      "pval_fraction_same_superclass",
      "pval_fraction_same_dominantEffector"
    ),
    value = c(
      deg$median_cosine[[1L]],
      deg$median_out_neighbor_jaccard[[1L]],
      deg$median_in_neighbor_jaccard[[1L]],
      1 - deg$fraction_no_direct_edge[[1L]],
      deg$fraction_same_superclass[[1L]],
      deg$fraction_same_domEff[[1L]],
      deg_null$null_median_mean[[1L]],
      deg_null$null_jacc_out_median[[1L]],
      deg_null$null_jacc_in_median[[1L]],
      deg_null$null_prop_dir_con[[1L]],
      deg_null$null_prop_super[[1L]],
      deg_null$null_prop_domeff[[1L]],
      deg_null$permutation_p_one_sided[[1L]],
      deg_null$permutation_p_one_sided_jacc_out[[1L]],
      deg_null$permutation_p_one_sided_jacc_in[[1L]],
      deg_null$permutation_p_one_sided_con[[1L]],
      deg_null$p_value_chi_same_super[[1L]],
      deg_null$p_value_chi_same_dom[[1L]]
    )
  ),
  tibble(
    section = "deafferentation",
    statistic = c(
      paste0(summary_deaffer$join, "_wil_padj"),
      paste0(summary_deaffer$join, "_rank_bis")
    ),
    value = c(
      summary_deaffer$p_adj,
      summary_deaffer$rank_bis
    )
  ),
  tibble(
    section = "H1_low_dimensionality",
    statistic = c(
      "sequential_pcs_above_parallel_null",
      "pcs_for_50pct_variance",
      "pcs_for_75pct_variance",
      "pcs_for_90pct_variance"
    ),
    value = c(
      sum(parallel$retained_sequential),
      pc_at(0.50),
      pc_at(0.75),
      pc_at(0.90)
    )
  ),
  tibble(
    section = "rho_sensitivity",
    statistic = c(
      "median_breadth_min",
      "median_breadth_max",
      "nearest_distinct_cosine_min",
      "nearest_distinct_cosine_max",
      "pc50_min",
      "pc50_max"
    ),
    value = c(
      min(rho_sens$median_breadth, na.rm = TRUE),
      max(rho_sens$median_breadth, na.rm = TRUE),
      min(rho_sens$median_nearest_distinct_type_cosine, na.rm = TRUE),
      max(rho_sens$median_nearest_distinct_type_cosine, na.rm = TRUE),
      min(rho_sens$pc50, na.rm = TRUE),
      max(rho_sens$pc50, na.rm = TRUE)
    )
  ),
  tibble(
    section = "synapse_threshold_sensitivity",
    statistic = c(
      "median_breadth_min",
      "median_breadth_max",
      "nearest_distinct_cosine_min",
      "nearest_distinct_cosine_max",
      "pc50_min",
      "pc50_max"
    ),
    value = c(
      min(threshold_sens$median_breadth, na.rm = TRUE),
      max(threshold_sens$median_breadth, na.rm = TRUE),
      min(threshold_sens$median_nearest_distinct_type_cosine, na.rm = TRUE),
      max(threshold_sens$median_nearest_distinct_type_cosine, na.rm = TRUE),
      min(threshold_sens$pc50, na.rm = TRUE),
      max(threshold_sens$pc50, na.rm = TRUE)
    )
  ),
  tibble(
    section = "effector_taxonomy_sensitivity",
    statistic = c(
      "n_effector_groups_min",
      "n_effector_groups_max",
      "nearest_distinct_cosine_min",
      "nearest_distinct_cosine_max",
      "pc50_min",
      "pc50_max"
    ),
    value = c(
      min(taxonomy_sens$n_effector_groups, na.rm = TRUE),
      max(taxonomy_sens$n_effector_groups, na.rm = TRUE),
      min(taxonomy_sens$median_nearest_distinct_type_cosine, na.rm = TRUE),
      max(taxonomy_sens$median_nearest_distinct_type_cosine, na.rm = TRUE),
      min(taxonomy_sens$pc50, na.rm = TRUE),
      max(taxonomy_sens$pc50, na.rm = TRUE)
    )
  )
)

write_tsv(paper_evidence, "results/paper_evidence.tsv")
print(paper_evidence)
