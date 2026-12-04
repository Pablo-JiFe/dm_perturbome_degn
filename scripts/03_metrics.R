suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(FNN)
  library(irlba)
  library(purrr)
  library(readr)
  library(tibble)
  library(tidyr)
  library(uwot)
})

source("scripts/_config.R")
source("scripts/_lib.R")

set.seed(RNG_SEED)

p <- read_parquet("results/perturbome_indirect.parquet")
meta <- read_parquet("data/derived/unit_meta.parquet")

stopifnot(
  all(c("source", "effector_group", "influence") %in% names(p)),
  !anyDuplicated(meta$unit),
  setequal(unique(p$source), meta$unit),
  all(is.finite(p$influence)),
  all(p$influence >= 0)
)

n_groups <- n_distinct(p$effector_group)
stopifnot(nrow(p) == nrow(meta) * n_groups)

sig <- signature_matrix_from_long(p, source_order = meta$unit)
X <- sig$X
sources <- sig$sources
normed <- normalize_signatures(X, ZERO_TOL)

row_total <- normed$total
active <- normed$active
prob <- normed$prob

k <- ncol(prob)
entropy <- rep(NA_real_, nrow(prob))
hill_q2 <- rep(NA_real_, nrow(prob))

entropy[active] <- -rowSums(
  ifelse(
    prob[active, , drop = FALSE] > 0,
    prob[active, , drop = FALSE] * log(prob[active, , drop = FALSE]),
    0
  )
)

breadth <- rep(NA_real_, nrow(prob))
breadth[active] <- if (k > 1L) entropy[active] / log(k) else 0
hill_q2[active] <- 1 / rowSums(prob[active, , drop = FALSE]^2)

# max.col() is undefined biologically for a zero-response row, so calculate
# dominant outputs only for active perturbations.
dominant_effector <- rep(NA_character_, nrow(X))
dominant_influence <- rep(NA_real_, nrow(X))
dominant_fraction <- rep(NA_real_, nrow(X))

active_idx <- which(active)
dominant_idx_active <- max.col(X[active, , drop = FALSE], ties.method = "first")
dominant_effector[active] <- colnames(X)[dominant_idx_active]
dominant_influence[active] <- X[
  cbind(active_idx, dominant_idx_active)
]
dominant_fraction[active] <- dominant_influence[active] / row_total[active]

metrics <- tibble(
  source = sources,
  active = active,
  total_indirect_influence = row_total,
  breadth = breadth,
  specificity = if_else(active, 1 - breadth, NA_real_),
  effective_effector_channels = hill_q2,
  dominant_effector = dominant_effector,
  dominant_influence = dominant_influence,
  dominant_fraction = dominant_fraction
) |>
  left_join(meta, by = c("source" = "unit"))

stopifnot(
  !anyNA(metrics$type),
  all(metrics$breadth[metrics$active] >= -1e-12),
  all(metrics$breadth[metrics$active] <= 1 + 1e-12),
  all(is.na(metrics$breadth[!metrics$active])),
  all(is.na(metrics$effective_effector_channels[!metrics$active]))
)

# H3: exact nearest neighbour in L2-normalized signature space, excluding all
# units with the same annotated type. For unit vectors, Euclidean distance d
# maps to cosine similarity as cos = 1 - d^2/2.
prob_active <- prob[active, , drop = FALSE]
sources_active <- sources[active]
nearest <- nearest_distinct_type(prob_active, sources_active, meta) |>
  rename(
    nearest_distinct_type_source = nearest_source,
    nearest_distinct_type_cosine = nearest_cosine
  )

metrics <- metrics |>
  left_join(nearest, by = "source")

write_tsv(metrics, "results/perturbome_metrics.tsv")

# One non-redundant nearest-distinct-type pair per discovered pair.
degeneracy_pairs <- metrics |>
  filter(active, !is.na(nearest_distinct_type_source)) |>
  transmute(
    source_a = source,
    source_b = nearest_distinct_type_source,
    cosine_similarity = nearest_distinct_type_cosine,
    pair_lo = pmin(source, nearest_distinct_type_source),
    pair_hi = pmax(source, nearest_distinct_type_source)
  ) |>
  arrange(desc(cosine_similarity)) |>
  distinct(pair_lo, pair_hi, .keep_all = TRUE) |>
  select(-pair_lo, -pair_hi) |>
  left_join(
    meta |>
      transmute(
        source_a = unit,
        type_a = type,
        superclass_a = superclass,
        class_a = class,
        n_neurons_a = n_neurons
      ),
    by = "source_a"
  ) |>
  left_join(
    meta |>
      transmute(
        source_b = unit,
        type_b = type,
        superclass_b = superclass,
        class_b = class,
        n_neurons_b = n_neurons
      ),
    by = "source_b"
  ) |>
  mutate(
    same_superclass = !is.na(superclass_a) & superclass_a == superclass_b,
    same_class = !is.na(class_a) & class_a == class_b
  )

stopifnot(all(degeneracy_pairs$type_a != degeneracy_pairs$type_b))



# Keep active

metrics_active <- metrics[metrics$active,]

# Join t o observe which dominant effector belongs to each source

degeneracy_pairs_fus <-
  degeneracy_pairs %>%
  left_join(
    metrics_active %>%
      select(source, dominant_effector) %>%
      dplyr::rename("source_a" = "source",
                    "dominant_effector_a" = "dominant_effector"),
    by = "source_a"
  ) %>%
  left_join(
    metrics_active %>%
      select(source, dominant_effector) %>%
      dplyr::rename("source_b" = "source",
                    "dominant_effector_b" = "dominant_effector"),
    by = "source_b"
  ) %>%
  mutate(same_dom_eff = ifelse(
    dominant_effector_a == dominant_effector_b,
    TRUE,
    FALSE
  ))




degeneracy_summary <- tibble(
  quantity = c(
    "n_active_perturbations",
    "n_unique_nearest_distinct_type_pairs",
    "median_nearest_distinct_type_cosine",
    "q90_nearest_distinct_type_cosine",
    "q99_nearest_distinct_type_cosine",
    "fraction_cosine_ge_0.99",
    "fraction_cosine_ge_0.999",
    "fraction_cosine_ge_0.9999",
    "prop_same_dom_eff",
    "prop_same_superclass"
  ),
  value = c(
    sum(active),
    nrow(degeneracy_pairs_fus),
    median(metrics$nearest_distinct_type_cosine, na.rm = TRUE),
    quantile(metrics$nearest_distinct_type_cosine, 0.90, na.rm = TRUE),
    quantile(metrics$nearest_distinct_type_cosine, 0.99, na.rm = TRUE),
    mean(metrics$nearest_distinct_type_cosine >= 0.99, na.rm = TRUE),
    mean(metrics$nearest_distinct_type_cosine >= 0.999, na.rm = TRUE),
    mean(metrics$nearest_distinct_type_cosine >= 0.9999, na.rm = TRUE),
    sum(degeneracy_pairs_fus$same_dom_eff)/length(degeneracy_pairs_fus$same_dom_eff),
    sum(degeneracy_pairs_fus$same_superclass)/length(degeneracy_pairs_fus$same_superclass)


  )
)


write_tsv(degeneracy_pairs_fus, "results/degeneracy_pairs.tsv")
write_tsv(degeneracy_summary, "results/degeneracy_summary.tsv")




# H1: PCA on L1-normalized active signatures. Magnitude is deliberately
# separated from pattern; total influence remains a separate metric.
max_rank <- min(
  PCA_MAX_RANK,
  nrow(prob_active) - 1L,
  ncol(prob_active) - 1L
)
stopifnot(max_rank >= 2L)

pca <- prcomp_irlba(
  prob_active,
  n = max_rank,
  center = TRUE,
  scale. = FALSE
)

pca_coords <- as_tibble(pca$x) |>
  mutate(source = sources_active, .before = 1)
write_tsv(pca_coords, "results/perturbome_pca.tsv")

pca_loadings <- as_tibble(pca$rotation, rownames = "effector_group")
write_tsv(pca_loadings, "results/perturbome_pca_loadings.tsv")

observed_eigen <- pca_eigenvalues(prob_active)
total_variance <- sum(observed_eigen)

pca_variance <- tibble(
  pc = seq_along(observed_eigen),
  variance = observed_eigen,
  fraction = observed_eigen / total_variance,
  cumulative = cumsum(fraction)
)
write_tsv(pca_variance, "results/perturbome_pca_variance.tsv")

# Parallel-analysis null: independently permute each output channel across
# perturbations, then renormalize every row to the simplex. This destroys
# coordinated effector programs while retaining non-Gaussian channel marginals
# approximately and respecting the compositional nature of the signatures.
null_eigen <- matrix(
  NA_real_,
  nrow = length(observed_eigen),
  ncol = HORN_PERMUTATIONS
)

for (b in seq_len(HORN_PERMUTATIONS)) {
  permuted <- vapply(
    seq_len(ncol(prob_active)),
    \(j) sample(prob_active[, j], replace = FALSE),
    numeric(nrow(prob_active))
  )

  permuted <- permuted / pmax(rowSums(permuted), .Machine$double.eps)
  null_eigen[, b] <- pca_eigenvalues(permuted)
}

null_q95 <- apply(null_eigen, 1L, quantile, probs = 0.95, na.rm = TRUE)
null_mean <- rowMeans(null_eigen)
above_q95 <- observed_eigen > null_q95
retained_sequential <- cumprod(as.integer(above_q95)) == 1L

parallel_analysis <- tibble(
  pc = seq_along(observed_eigen),
  observed_eigenvalue = observed_eigen,
  null_mean = null_mean,
  null_q95 = null_q95,
  above_null_q95 = above_q95,
  retained_sequential = retained_sequential
)
write_tsv(parallel_analysis, "results/perturbome_parallel_analysis.tsv")

# H2: biological-group summaries and an omnibus test of breadth differences.
class_data <- metrics |>
  filter(active, !is.na(superclass), superclass != "") |>
  add_count(superclass, name = "group_n") |>
  filter(group_n >= MIN_GROUP_N)

breadth_by_superclass <- class_data |>
  group_by(superclass) |>
  summarise(
    n = n(),
    median_breadth = median(breadth),
    q25_breadth = quantile(breadth, 0.25),
    q75_breadth = quantile(breadth, 0.75),
    median_effective_channels = median(effective_effector_channels),
    median_total_influence = median(total_indirect_influence),
    .groups = "drop"
  ) |>
  arrange(median_breadth)
write_tsv(breadth_by_superclass, "results/breadth_by_superclass.tsv")

stopifnot(n_distinct(class_data$superclass) >= 2L)
kw <- kruskal.test(breadth ~ superclass, data = class_data)
kw_H <- unname(kw$statistic)
kw_k <- n_distinct(class_data$superclass)
kw_n <- nrow(class_data)
kw_epsilon2 <- max(0, (kw_H - kw_k + 1) / (kw_n - kw_k))

breadth_test <- tibble(
  n = kw_n,
  n_superclasses = kw_k,
  kruskal_H = kw_H,
  df = unname(kw$parameter),
  p_value = kw$p.value,
  epsilon_squared = kw_epsilon2,
  median_range = max(breadth_by_superclass$median_breadth) -
    min(breadth_by_superclass$median_breadth)
)
write_tsv(breadth_test, "results/breadth_superclass_test.tsv")

pw <- pairwise.wilcox.test(
  x = class_data$breadth,
  g = class_data$superclass,
  p.adjust.method = "BH",
  exact = FALSE
)

pairwise_breadth <- as.data.frame(as.table(pw$p.value), stringsAsFactors = FALSE) |>
  as_tibble() |>
  rename(superclass_a = Var1, superclass_b = Var2, p_adj = Freq) |>
  filter(!is.na(p_adj)) |>
  arrange(p_adj)
write_tsv(pairwise_breadth, "results/breadth_superclass_pairwise.tsv")

# UMAP is visualization only; inferential claims use the metrics/tests above.
umap_coords <- umap(
  prob_active,
  n_neighbors = UMAP_N_NEIGHBORS,
  min_dist = UMAP_MIN_DIST,
  metric = "cosine",
  n_threads = N_THREADS,
  verbose = TRUE,
  ret_model = FALSE
) |>
  as_tibble(.name_repair = "minimal") |>
  setNames(c("UMAP1", "UMAP2")) |>
  mutate(source = sources_active, .before = 1)

write_tsv(umap_coords, "results/perturbome_umap.tsv")

message(
  "metrics ready: ",
  sum(active), "/", length(active), " active perturbations; ",
  sum(retained_sequential), " sequential PCs above parallel-analysis null"
)
