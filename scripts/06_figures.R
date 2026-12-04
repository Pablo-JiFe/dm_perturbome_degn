library(ggplot2)
library(dplyr)
library(patchwork)
library(ggnewscale)
library(readr)
library(ggsci)
library(cowplot)
library(gridExtra)
library(grid)
library(ggalluvial)
library(forcats) 
library(stringr)
library(scales)
library(ggpubr)
library(circlize)

dir.create("plots", showWarnings = FALSE)


pca_var <- read_tsv("results/perturbome_pca_variance.tsv", show_col_types = FALSE)
parallel <- read_tsv("results/perturbome_parallel_analysis.tsv", show_col_types = FALSE)
metrics <- read_tsv("results/perturbome_metrics.tsv")
umap <- read_tsv("results/perturbome_umap.tsv", show_col_types = FALSE) |>
  left_join(metrics, by = "source")
deg <- read_tsv("results/degeneracy_structural.tsv", show_col_types = FALSE) |>
  mutate(neighbor_jaccard = pmax(out_neighbor_jaccard, in_neighbor_jaccard))
effector_comp_summ <- readRDS("results/effector_comp_summ.RDS")
eff_metr <- readRDS("results/dom_source.RDS")
sources_to_del_data <- readRDS("results/source_to_del_data.RDS")
sensitivity <- readr::read_tsv("results/sensitivity/model_sensitivity.tsv")
effector_comp <- readRDS("./results/effector_loss_dom_40.RDS")
degeneracy_null <- readr::read_tsv("results/degeneracy_null_9999.tsv")
degeneracy_null_summary <- readr::read_tsv("results/degeneracy_null_summary_9999.tsv")
degeneracy_pairs_fus <- readr::read_tsv("results/degeneracy_pairs.tsv")

source("./scripts/_img_config.R")

umap1 <- 
  umap %>%
  ggplot(aes(
    x = UMAP1,
    y = UMAP2,
    fill = breadth
  )) +
  paletteer::scale_fill_paletteer_c("ggthemes::Purple") + 
  geom_point(shape = 21,
             size = 5,
             color = "black",
             stroke = 0.4,
             alpha = 0.8) +
  labs(
    x = "UMAP1",
    y = "UMAP2",
    fill = "Breadth"
  ) +
  theme_cowplot(font_size = base_size) +
  theme(
    legend.position = "right",
    legend.key.height = unit(1.6, "cm"),
    legend.key.width = unit(0.8, "cm"),
    legend.text = element_text(size = 18),
    legend.title = element_text(size = 24, face = "bold"),
    legend.spacing.y = unit(0.05, "cm")
  )


umap2 <- 
  umap %>%
  mutate(superclass = factor(superclass, levels = superclass_order)) %>%
  ggplot(aes(
    x = UMAP1,
    y = UMAP2,
    fill = superclass,
  )) +
  geom_point(
    shape = 21,
    size = 5,
    color = "black",
    stroke = 0.4,
    alpha = 0.8
  ) +
  fill_manual_pal +
  labs(
    x = "UMAP1",
    y = "UMAP2"
  ) +
  theme_cowplot(font_size = base_size) +
  theme(
    legend.position = "right",
    legend.key.size = unit(0.45, "cm"),
    legend.text = element_text(size = 20),
    legend.title = element_text(size = 24, face = "bold"),
    legend.spacing.y = unit(0.05, "cm")
  ) +
  guides(
    fill = guide_legend(
      ncol = 1,
      byrow = TRUE,
      override.aes = list(
        size = 10,
        alpha = 1,
        color = "black",
        stroke = 0.5
      )
    ),
    size = guide_legend(
      order = 2,
      override.aes = list(
        alpha = 1,
        color = "black"
      )
    )
  )


umap_no_legend <- umap2 + theme(legend.position = "none")


umap_legend <- get_legend(umap2)



plot1_3 <- umap %>% 
  mutate(superclass = factor(superclass, levels = superclass_order)) %>%
  ggplot(aes(y = breadth, x = superclass, fill = superclass)) + 
  geom_violin(scale = "width", linewidth = 0.4) + 
  stat_summary(fun = median, geom = "point", size = 3, colour = "black") + 
  theme_cowplot(font_size = 25) +
  fill_manual_pal +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "none"
  ) + 
  labs(
    x = NULL,
    y = "Breadth"
  ) 

umap1_tag <- umap1 +
  labs(tag = "A") +
  tag_theme

umap2_tag <- umap_no_legend +
  labs(tag = "B") +
  tag_theme

plot1_3_tag <- plot1_3 +
  labs(tag = "C") +
  tag_theme


# wrap_elements(): keep 1A's y-axis title next to its axis instead of aligning it with 1C
left_plots <- ((wrap_elements(full = umap1_tag) + umap2_tag) / plot1_3_tag)


final_layout <- (left_plots | wrap_elements(umap_legend)) +
  plot_layout(widths = c(4, 1))

neighbor_plot_1 <- deg |>
  ggplot() +
  aes(y = neighbor_jaccard, x = cosine_similarity, colour = factor(ifelse(direct_edge_a_to_b | direct_edge_b_to_a, 1, 0))) +
  geom_point(size = 2, alpha = 0.3) +
  scale_color_manual(values = c("#4477AA", "#333333"), labels = c("No direct connection", "Direct connection")) + 
  labs(
    y = "Max(in/out neighbor Jaccard)",
    x = "Perturbation cosine similarity",
    colour = "Direct connection"
  ) +
  theme_classic(base_size = base_size) + 
  guides(color = guide_legend(override.aes = list(size = 8, alpha = 1)))



neighbor_plot_2 <- deg %>% 
  ggplot(aes(x = cosine_similarity)) + 
  geom_histogram(binwidth = 0.005, fill = "#4477AA", colour = "white") +
  geom_vline(xintercept = median(deg$cosine_similarity), linetype = "dashed", colour = "#982222", linewidth = 1.5) + 
  annotate(
    geom = "text",
    x = median(deg$cosine_similarity),              
    y = 2500,              
    label = "Median pair cosine\n= 0.994",
    hjust = 1.05,
    size = 6
  ) + 
  geom_vline(xintercept = degeneracy_null_summary$null_median_mean, linetype = "dashed", colour = "#333333", linewidth = 1.5) + 
  annotate(
    geom = "text",
    x = degeneracy_null_summary$null_median_mean,              
    y = 3000,              
    label = "Median pair cosine null = 0.8354",
    hjust = 1.05,
    size = 6
  ) + 
  theme_classic(base_size = base_size) +
  labs(x = "Cosine similarity between nearest neighbor pairs from different neuronal types", y = "Number of unique pairs")





# Observed proportion vs null (mean and 95% interval over permutation replicates)
deg_sim_metrics <- c("Same dominant\neffector", "Same\nsuperclass")

deg_sim_data <- tibble(
  metric = factor(deg_sim_metrics, levels = deg_sim_metrics),
  observed = c(mean(degeneracy_pairs_fus$same_dom_eff), mean(degeneracy_pairs_fus$same_superclass)),
  null_values = list(degeneracy_null$prop_same_dom, degeneracy_null$prop_sup_dom)
) %>%
  rowwise() %>%
  mutate(
    null_mean = mean(null_values),
    null_lo = quantile(null_values, 0.025),
    null_hi = quantile(null_values, 0.975),
    p_perm = (1 + sum(null_values >= observed)) / (1 + length(null_values))
  ) %>%
  ungroup()

deg_sim_plot <- deg_sim_data %>%
  ggplot(aes(x = metric)) +
  geom_segment(aes(xend = metric, y = null_mean, yend = observed), colour = "grey60", linewidth = 2) +
  geom_errorbar(aes(ymin = null_lo, ymax = null_hi), width = 0.15, colour = "#EE6677", linewidth = 1) +
  geom_point(aes(y = null_mean, colour = "Null"), size = 7) +
  geom_point(aes(y = observed, colour = "Observed"), size = 7) +
  geom_text(aes(y = observed + 0.06, label = paste0("p = ", signif(p_perm, 2))), size = 6) +
  scale_colour_manual(
    values = c("Observed" = "#4477AA", "Null" = "#EE6677"),
    labels = c("Observed" = "Observed", "Null" = paste0("Null (", nrow(degeneracy_null), " perm.)")),
    name = NULL
  ) +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  labs(x = NULL, y = "Nearest-neighbour pairs") +
  theme_cowplot(font_size = base_size) +
  theme(legend.position = "bottom") +
  guides(colour = guide_legend(ncol = 1))


# Larger axis, strip and legend text for panels D–F
degeneracy_text <- theme(
  axis.text = element_text(size = 20),
  axis.title = element_text(size = 24),
  strip.text = element_text(size = 20),
  legend.text = element_text(size = 20),
  legend.title = element_text(size = 22),
  plot.tag = element_text(size = 26, face = "bold")
)

degeneracy_layout <- (
  (neighbor_plot_2 + labs(tag = "D") + degeneracy_text) /
    (neighbor_plot_1 + labs(tag = "E") + degeneracy_text) |
    (deg_sim_plot + labs(tag = "F") + degeneracy_text)
) +
  patchwork::plot_layout(widths = c(5, 2))

# Figure 1: perturbome structure (A–C) and degeneracy (D–F)
figure_1 <- wrap_elements(final_layout) / wrap_elements(degeneracy_layout)

figure_1

save_figure(figure_1, "figure_1", width = 20, height = 28)


#Boxplot




bxplt_comp <- effector_comp_summ %>%
  tidyr::pivot_longer(
    cols = c(median_loss, max_loss, min_loss),
    names_to = "loss",
    values_to = "values"
  ) %>%
  mutate(values = pmax(values, 0) + 1e-14) %>%
  ggplot(aes(x = condition, y = values, fill = condition)) +
  geom_boxplot() +
  facet_grid(~ loss, labeller = labeller(
    loss = c(
      "max_loss" = "Max Loss",
      "min_loss" = "Min loss",
      "median_loss" = "Median loss"
    )
  )) +
  # extra headroom on top for the p-values
  scale_y_log10(expand = expansion(mult = c(0.05, 0.1))) +
  scale_fill_manual(
    values = c("#334499", "#994433"),
    labels = c(
      "numb" = "High impact",
      "rand" = "Randomly selected"
    )
  ) +
  labs(x = "Condition", y = "Loss (log10)", fill = "Condition") +
  scale_x_discrete(labels = c(
    "numb" = "High impact",
    "rand" = "Randomly selected"
  )
  ) +
  theme_cowplot(font_size = base_size) +
  theme(legend.position = "none",
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()
  ) + 
  ggpubr::stat_compare_means(
    method = "wilcox.test",
    label = "p.format.signif",
    label.x = 1.5,
    label.y = 3,          # log10 units: drawn at 1e3, above every box (max loss is 10)
    hjust = 0.5,
    size = 4.5
  )


boxplot_elb <- sources_to_del_data %>%
  mutate(over_elb = relevel(factor(over_elb), ref = 1)) %>%
  tidyr::pivot_longer(
    cols = c(median_loss, max_loss, min_loss),
    names_to = "loss",
    values_to = "values"
  ) %>%
  mutate(values = pmax(values, 0) + 1e-14) %>%
  ggplot(aes( x = over_elb, y = values, fill = over_elb)) +
  geom_boxplot() +
  scale_x_discrete(labels = c(
    "1" = "Over threshold",
    "0" = "Under threshold"
  )) +
  scale_y_log10(expand = expansion(mult = c(0.05, 0.1))) +
  labs(x = "Sources divided by maximum distance", y = "Loss (log10)", fill = "Elbow threshold") +
  scale_fill_manual(values = c("#004488", "slateblue1"), labels = c(
    "1" = "Over threshold",
    "0" = "Under threshold"
  )) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format.signif",
    label.x = 1.5,
    label.y = 3,          # log10 units: drawn at 1e3, above every box (max loss is 10)
    hjust = 0.5,
    size = 4.5
  ) +
  facet_grid(~ loss, labeller = labeller(
    loss = c(
      "max_loss" = "Max Loss",
      "min_loss" = "Min loss",
      "median_loss" = "Median loss"
    )))  +
  theme_cowplot(font_size = base_size) +
  theme(legend.position = "right",
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()
  )

# Horizontal jitter on breadth only (loss values untouched), computed once so labels follow their points
set.seed(1)
effector_comp_jit <- effector_comp_summ %>%
  mutate(breadth_jit = breadth + runif(n(), -0.008, 0.008))
top_sources_jit <- subset(effector_comp_jit, rank_median_l <= 18 & condition == "numb")

condition_colours <- scale_color_manual(values = c("#334499", "#994433"), labels = c(
  "numb" = "High impact",
  "rand" = "Randomly selected"
))

condition_legend <- guides(colour = guide_legend(override.aes = list(size = 6)))

breadth_plt_median <- effector_comp_jit %>% 
  ggplot(aes(x = breadth_jit, y = median_loss, colour = condition)) + 
  geom_point(size = 2.5) +
  theme_cowplot(font_size = base_size) + 
  labs(x = "Breadth", y = "Median loss", colour = "Condition") + 
  condition_colours +
  condition_legend +
  ggrepel::geom_text_repel(
    data = top_sources_jit,
    aes(label = source, x = breadth_jit, y = median_loss),
    size = 5,
    max.overlaps = Inf,
    seed = 1,
    vjust = -4.2,
    hjust = 0.5,
    segment.color = "gray",     
    segment.size = 1.1,           
    segment.alpha = 0.7,          
    min.segment.length = 0,
    show.legend = FALSE
  )

breadth_plt_max <- effector_comp_jit %>% 
  ggplot(aes(x = breadth_jit, y = max_loss, colour = condition)) + 
  geom_point(size = 2.5) +
  theme_cowplot(font_size = base_size) + 
  labs(x = "Breadth", y = "Maximum loss", colour = "Condition") + 
  condition_colours +
  condition_legend +
  ggrepel::geom_text_repel(
    data = top_sources_jit,
    aes(label = source, x = breadth_jit, y = max_loss),
    size = 5,
    max.overlaps = Inf,
    seed = 1,
    vjust = -4.2,
    hjust = 0.5,
    segment.color = "gray",     
    segment.size = 1.1,           
    segment.alpha = 0.7,          
    min.segment.length = 0,
    show.legend = FALSE
  ) 


breadth_plt_min <- effector_comp_jit %>% 
  ggplot(aes(x = breadth_jit, y = min_loss, colour = condition)) + 
  geom_point(size = 2.5) +
  theme_cowplot(font_size = base_size) + 
  labs(x = "Breadth", y = "Min loss", colour = "Condition") + 
  condition_colours +
  condition_legend +
  ggrepel::geom_text_repel(
    data = top_sources_jit,
    aes(label = source, x = breadth_jit, y = min_loss),
    size = 5,
    max.overlaps = Inf,
    seed = 1,
    vjust = -4.2,
    hjust = 0.5,
    segment.color = "gray",     
    segment.size = 1.1,           
    segment.alpha = 0.7,          
    min.segment.length = 0,
    show.legend = FALSE
  ) 




median_eff <- (sources_to_del_data %>% arrange(desc(median_loss)))$dominant_source[1:3]
max_eff <- (sources_to_del_data %>% arrange(desc(max_loss)))$dominant_source[1:3]
source_eff <- eff_metr$dominant_source

links_df <- 
  effector_comp %>%
  mutate(
    is_dominant = paste(source, effector_group) %in%
      paste(eff_metr$dominant_source, eff_metr$effector)
  )  %>%
  filter(is_dominant) %>% 
  select(from = source, to = effector_group, value = absolute_loss) %>% 
  filter(from %in% c(median_eff, max_eff)) %>% 
  mutate(to = gsub("(.*)_(.*)", "\\1 \\2", str_to_title(to)))


p_chord <- wrap_elements(full = ~ {
  circos.clear()
  circos.par(
    start.degree = 90,
    gap.after = 1.5,
    track.margin = c(0.01, 0.01),
    cell.padding = c(0.02, 0, 0.02, 0)
  )
  
  chordDiagram(
    x = links_df,
    directional = 1,
    direction.type = c("diffHeight", "arrows"),
    link.arr.type = "big.arrow",
    link.sort = TRUE,
    link.decreasing = TRUE,
    annotationTrack = "grid",
    preAllocateTracks = list(track.height = 0.22)
  )
  
  circos.trackPlotRegion(
    track.index = 1,
    panel.fun = function(x, y) {
      sector.name <- get.cell.meta.data("sector.index")
      xlim <- get.cell.meta.data("xlim")
      ylim <- get.cell.meta.data("ylim")
      circos.text(
        x = mean(xlim),
        y = ylim[1],
        labels = sector.name,
        facing = "clockwise",
        niceFacing = TRUE,
        adj = c(0, 0.5),
        cex = 0.6
      )
    },
    bg.border = NA
  )
  
  circos.clear()
})





# Panels are listed C, D, E first so the collected Condition legend sits above
# the Elbow threshold legend; design keeps A–B on the left and C–E on the right
figure_2_design <- c(
  area(1, 2, 2, 2),  # C
  area(3, 2, 4, 2),  # D
  area(5, 2, 6, 2),  # E
  area(1, 1, 3, 1),  # A
  area(4, 1, 6, 1)   # B
)

figure_2 <- wrap_plots(
  breadth_plt_median + labs(tag = "C"),
  breadth_plt_max + labs(tag = "D"),
  breadth_plt_min + labs(tag = "E"),
  bxplt_comp + labs(tag = "A"),
  boxplot_elb + labs(tag = "B"),
  design = figure_2_design
) +
  patchwork::plot_layout(widths = c(2, 2.5), guides = "collect") & 
  tag_theme

figure_2

save_figure(figure_2, "figure_2", width = 17, height = 14)




#Supplementary


pca_var_p <- pca_var %>% 
  ggplot(aes(x = pc, y = cumulative)) +
  geom_point() +
  geom_vline(xintercept = 53, colour = "red") +
  theme_cowplot(font_size = 25) +
  labs(x = "PC", y = "Cumulative variance\nexplained") +
  scale_x_continuous(breaks = c(1, seq(10, 90, by = 10), 99)) + 
  coord_fixed(50)


null_pca <- 
  parallel %>% 
  ggplot(aes(x = pc)) + 
  geom_line(
    aes(y = observed_eigenvalue, colour = "Observed", linetype = "Observed"),
    linewidth = 1
  ) +
  geom_line(
    aes(y = null_mean, colour = "Null mean", linetype = "Null mean"),
    linewidth = 1
  ) +
  labs(
    x = "PC",
    y = "Eigenvalue",
    colour = "Distribution",
    linetype = "Distribution"
  ) +
  scale_colour_manual(
    values = c("Observed" = "red", "Null mean" = "blue")
  ) +
  scale_linetype_manual(
    values = c("Observed" = "dashed", "Null mean" = "solid")
  ) +
  theme_cowplot(font_size = 25) +
  scale_x_continuous(breaks = c(1, seq(10, 90, by = 10), 99)) +
  geom_vline(xintercept = 53, colour = "black") + 
  coord_fixed(15000)



supplementary_1 <- (pca_var_p | null_pca) + 
  patchwork::plot_annotation(tag_levels = "A") &
  tag_theme &
  # tag in its own margin so it doesn't sit on the y-axis title
  theme(plot.tag.location = "margin", plot.tag.position = "topleft")

supplementary_1

save_figure(supplementary_1, "supplementary_1", width = 20, height = 5)

sensitivity_pl <- sensitivity %>%  
  mutate(
    effector_grouping = gsub("(.*)_(.*)_(.*)", "\\1 \\2 \\3", effector_grouping),
    scenario = factor(scenario, levels = c("primary", "rho", "synapse_threshold", "effector_taxonomy")),
    
    "type" = case_when(
      scenario == "primary" ~ "primary",
      scenario == "rho" ~ paste0("Rho: ", rho),
      scenario == "synapse_threshold" ~ as.character(min_synapses),
      scenario == "effector_taxonomy" ~ paste0("E", substr(start = 2, stop = stringr::str_length(effector_grouping), x = effector_grouping))
    ),
    
    type = factor(
      type,
      levels = c(
        "primary",
        paste0("Rho: ", sort(unique(rho[scenario == "rho"]))),
        as.character(sort(unique(min_synapses[scenario == "synapse_threshold"]))),
        unique(type[scenario == "effector_taxonomy"])
      )
    )
  ) %>%  
  tidyr::pivot_longer(
    cols = c(median_breadth, median_nearest_distinct_type_cosine, pc50),
    names_to = "test",
    values_to = "values"
  ) %>%  
  ggplot(aes(x = type, y = values, colour = scenario)) +  
  geom_point(size = 5) +
  geom_line(aes(x = type, y = values, group = scenario)) + 
  facet_grid(
    test ~ scenario, 
    scales = "free", 
    space = "free_x",
    labeller = labeller(
      scenario = c(
        "primary" = "Primary",
        "rho" = "Rho Sensitivity",
        "synapse_threshold" = "Synapse Threshold",
        "effector_taxonomy" = "Effector Grouping"
      ),
      test = c(
        "median_breadth" = "Median Breadth",
        "median_nearest_distinct_type_cosine" = "Nearest Distinct Cosine",
        "pc50" = "PC50"
      )
    )
  ) +  
  scale_colour_manual(values = c("#df1a1a", "#0077af", "#5a32cc", "#1a02cc")) + 
  theme_minimal(base_size = 25) +  
  scale_x_discrete(guide = guide_axis(angle = 45)) + 
  labs(x = NULL, y = NULL) +
  theme(legend.position = "none",
        panel.spacing = unit(2, "lines"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
        
  )

sensitivity_pl

save_figure(sensitivity_pl, "supplementary_2", width = 20, height = 14)
