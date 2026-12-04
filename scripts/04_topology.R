suppressPackageStartupMessages({
  library(arrow)
  library(dplyr)
  library(glmnet)
  library(igraph)
  library(purrr)
  library(readr)
  library(tibble)
})

source("scripts/_config.R")

set.seed(RNG_SEED)

edges <- read_parquet("data/derived/type_edges.parquet")
meta <- read_parquet("data/derived/unit_meta.parquet")
metrics <- read_tsv("results/perturbome_metrics.tsv", show_col_types = FALSE)
pairs <- read_tsv("results/degeneracy_pairs.tsv", show_col_types = FALSE)

stopifnot(
  nrow(edges) > 0L,
  !anyDuplicated(meta$unit),
  setequal(metrics$source, meta$unit),
  all(edges$pre %in% meta$unit),
  all(edges$post %in% meta$unit)
)

g <- graph_from_data_frame(
  edges |>
    transmute(from = pre, to = post, weight = count),
  directed = TRUE,
  vertices = meta |> transmute(name = unit)
)

stopifnot(vcount(g) == nrow(meta), ecount(g) == nrow(edges))

# Structural communities are used only to define participation coefficients.
# Louvain is run on a symmetrized weighted graph; all source->target metrics
# remain directed.
gu <- as_undirected(g, mode = "collapse", edge.attr.comb = list(weight = "sum"))
community <- cluster_louvain(gu, weights = E(gu)$weight)
community_id <- membership(community)
names(community_id) <- V(gu)$name

edge_comm_out <- edges |>
  mutate(target_community = unname(community_id[post])) |>
  group_by(pre, target_community) |>
  summarise(w = sum(count), .groups = "drop") |>
  group_by(pre) |>
  summarise(
    participation_out = 1 - sum((w / sum(w))^2),
    .groups = "drop"
  )

edge_comm_in <- edges |>
  mutate(source_community = unname(community_id[pre])) |>
  group_by(post, source_community) |>
  summarise(w = sum(count), .groups = "drop") |>
  group_by(post) |>
  summarise(
    participation_in = 1 - sum((w / sum(w))^2),
    .groups = "drop"
  )

vertex_names <- V(g)$name

topology <- tibble(
  source = vertex_names,
  in_degree = degree(g, mode = "in", loops = TRUE),
  out_degree = degree(g, mode = "out", loops = TRUE),
  total_degree = degree(g, mode = "all", loops = TRUE),
  in_strength = strength(g, mode = "in", weights = E(g)$weight, loops = TRUE),
  out_strength = strength(g, mode = "out", weights = E(g)$weight, loops = TRUE),
  total_strength = strength(g, mode = "all", weights = E(g)$weight, loops = TRUE),
  pagerank = page_rank(g, directed = TRUE, weights = E(g)$weight)$vector,
  hub_score = hub_score(g, weights = E(g)$weight, scale = TRUE)$vector,
  coreness = coreness(gu, mode = "all"),
  structural_community = unname(community_id[vertex_names])
) |>
  left_join(edge_comm_out, by = c("source" = "pre")) |>
  left_join(edge_comm_in, by = c("source" = "post")) |>
  mutate(
    participation_out = coalesce(participation_out, 0),
    participation_in = coalesce(participation_in, 0)
  )

write_tsv(topology, "results/topology_metrics.tsv")

# H3 structural divergence: functionally nearest distinct-type pairs should not
# be interpreted as degeneracy if they are simply duplicate local wiring.
out_adj <- as_adj_list(g, mode = "out")
in_adj <- as_adj_list(g, mode = "in")
vertex_index <- setNames(seq_along(vertex_names), vertex_names)

jaccard_for <- function(a, b, adjacency) {
  ia <- unname(vertex_index[[a]])
  ib <- unname(vertex_index[[b]])
  na <- as.integer(adjacency[[ia]])
  nb <- as.integer(adjacency[[ib]])

  union_n <- length(union(na, nb))
  if (union_n == 0L) return(0)
  length(intersect(na, nb)) / union_n
}

edge_keys <- paste(edges$pre, edges$post, sep = "\r")
edge_key_set <- unique(edge_keys)

pairs_structural <- pairs |>
  mutate(
    out_neighbor_jaccard = map2_dbl(
      source_a, source_b,
      \(a, b) jaccard_for(a, b, out_adj)
    ),
    in_neighbor_jaccard = map2_dbl(
      source_a, source_b,
      \(a, b) jaccard_for(a, b, in_adj)
    ),
    direct_edge_a_to_b = paste(source_a, source_b, sep = "\r") %in% edge_key_set,
    direct_edge_b_to_a = paste(source_b, source_a, sep = "\r") %in% edge_key_set
  ) |>
  arrange(desc(cosine_similarity))

write_tsv(pairs_structural, "results/degeneracy_structural.tsv")

structural_summary <- tibble(
  n_pairs = nrow(pairs_structural),
  median_cosine = median(pairs_structural$cosine_similarity),
  median_out_neighbor_jaccard = median(pairs_structural$out_neighbor_jaccard),
  median_in_neighbor_jaccard = median(pairs_structural$in_neighbor_jaccard),
  fraction_no_direct_edge = mean(
    !pairs_structural$direct_edge_a_to_b & !pairs_structural$direct_edge_b_to_a
  ),
  fraction_same_superclass = mean(pairs_structural$same_superclass, na.rm = TRUE),
  fraction_same_domEff = mean(pairs_structural$same_dom_eff, na.rm = TRUE)
)
write_tsv(structural_summary, "results/degeneracy_structural_summary.tsv")

