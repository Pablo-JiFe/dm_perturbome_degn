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
library(ggcirclize)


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
  theme_minimal(base_size = base_size) +
  theme(
    legend.position = "right",
    legend.key.size = unit(0.45, "cm"),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 9, face = "bold"),
    legend.spacing.y = unit(0.05, "cm")
  )


umap2 <- 
  umap %>%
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
  theme_minimal(base_size = base_size) +
  theme(
    legend.position = "right",
    legend.key.size = unit(0.45, "cm"),
    legend.text = element_text(size = 20),
    legend.title = element_text(size = 9, face = "bold"),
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
  mutate(superclass = fct_reorder(superclass, breadth, .fun = mean, .desc = TRUE)) %>%
  ggplot(aes(y = breadth, x = superclass, fill = superclass)) + 
  geom_boxplot(size = 0.5) + 
  theme_minimal(base_size = 25) +
  theme(panel.grid.major = element_line(color = "grey80", linewidth = 0.5)) + 
  fill_manual_pal +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "none"
  ) + 
  labs(
    x = "Breadth",
    y = "Superclass",
    fill = "Superclass"
  ) 

tag_theme <- theme(
  plot.tag = element_text(size = 16, face = "bold"),
  plot.tag.position = c(0, 1)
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


left_plots <- ((umap1_tag + umap2_tag) / plot1_3_tag)


final_layout <- (left_plots | wrap_elements(umap_legend)) +
  plot_layout(widths = c(4, 1))


final_layout

neighbor_plot_1 <- deg |>
  ggplot() +
  aes(y = neighbor_jaccard, x = cosine_similarity, colour = factor(ifelse(direct_edge_a_to_b | direct_edge_b_to_a, 1, 0))) +
  geom_point(size = 2, alpha = 0.3) +
  scale_color_manual(values = c("#53a4fc", "#333333"), labels = c("No direct connection", "Direct connection")) + 
  labs(
    y = "Max(in/out neighbor Jaccard)",
    x = "Perturbation cosine similarity",
    colour = "Direct connection"
  ) +
  theme_classic(base_size = base_size) + 
  guides(color = guide_legend(override.aes = list(size = 8, alpha = 1)))



neighbor_plot_2 <- deg %>% 
  ggplot(aes(x = cosine_similarity)) + 
  geom_histogram(binwidth = 0.005, fill = "#53a4fc", colour = "white") +
  geom_vline(xintercept = median(deg$cosine_similarity), linetype = "dashed", colour = "#982222", linewidth = 1.5) + 
  annotate(
    geom = "text",
    x = median(deg$cosine_similarity),              
    y = 3000,              
    label = "Median pair cosine = 0.994",
    hjust = 1.05
  ) + 
  geom_vline(xintercept = degeneracy_null_summary$null_median_mean, linetype = "dashed", colour = "#333333", linewidth = 1.5) + 
  annotate(
    geom = "text",
    x = degeneracy_null_summary$null_median_mean,              
    y = 3000,              
    label = "Median pair cosine null = 0.8354",
    hjust = 1.05
  ) + 
  theme_classic(base_size = base_size) +
  labs(x = "Cosine similarity between nearest neighbor pairs from different neuronal types", y = "Number of unique pairs")





deg_sim_plot <- degeneracy_pairs_fus %>% 
  summarise(prop_same_dom = sum(same_dom_eff) / length(same_dom_eff), prop_same_sup = sum(same_superclass) / length(same_superclass)) %>% 
  bind_rows(degeneracy_null_summary %>% 
              select(null_prop_super, null_prop_domeff) %>% 
              rename("prop_same_sup" = "null_prop_super",
                     "prop_same_dom" = "null_prop_domeff")) %>% 
  bind_cols(tibble(test = c("model", "null"))) %>% 
  tidyr::pivot_longer(cols = c(prop_same_dom, prop_same_sup),
                      names_to = "same",
                      values_to = "value") %>% 
  ggplot(aes(x = test, y = value, fill = test)) +
  facet_wrap(~ same, 
             ncol = 1,
             labeller = labeller(
    same = c("prop_same_dom" = "Same dominant effector proportion",
             "prop_same_sup" = "Same superclass proportion"
             )
  )) + 
  labs(x = "Test", y = "Proportion") + 
  geom_col(position = "identity") +
  fill_manual_alluvial + 
  theme_minimal(base_size = base_size) + 
  theme(legend.position = "none") + 
  scale_x_discrete(labels = c(
      "model" = "Degeneracy model",
      "null" = "Degeneracy null"
    )
    )


((neighbor_plot_2 / neighbor_plot_1)) + 
  patchwork::plot_layout(widths = c(5,2)) +
  patchwork::plot_annotation(tag_levels = "A")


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
  scale_y_log10() +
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
  theme_minimal(base_size = base_size) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
  ) + 
  ggpubr::stat_compare_means(
    method = "wilcox.test",
    label = "p.format.signif",
    vjust = 10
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
  scale_y_log10() +
  theme_minimal(base_size = base_size) +
  labs(x = "Sources divided by maximum distance", y = "Loss (log10)", fill = "Elbow threshold") +
  scale_fill_manual(values = c("#004488", "slateblue1"), labels = c(
    "1" = "Over threshold",
    "0" = "Under threshold"
  )) +
  stat_compare_means(
    method = "wilcox.test",
    label = "p.format.signif",
    vjust = 10
  ) +
  facet_grid(~ loss, labeller = labeller(
    loss = c(
      "max_loss" = "Max Loss",
      "min_loss" = "Min loss",
      "median_loss" = "Median loss"
    )))  +
  theme_minimal(base_size = base_size) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
  )

table_subset <- effector_comp_summ %>%
  filter(rank_median_l <= 18 & condition == "numb") %>%
  select(source, breadth, median_loss) %>% 
  mutate(breadth = round(breadth, 3),
         median_loss = round(median_loss, 3)) %>% 
  rename(
    "Source" = "source",
    "Breadth" = "breadth",
    "Median loss" = "median_loss"
  )



my_table <- tableGrob(
  table_subset, 
  rows = NULL, 
  theme = ttheme_minimal(base_size = 12, base_colour = "black", base_family = "",
                         parse = FALSE, padding = unit(c(1, 1), "mm"))
  
)

breadth_plt_median <- effector_comp_summ %>% 
  ggplot(aes(x = breadth, y = median_loss, colour = condition)) + 
  geom_point() +
  theme_minimal(base_size = base_size) + 
  labs(x = "Breadth", y = "Median loss", colour = "Condition") + 
  scale_color_manual(values = c("#334499", "#994433"), labels = c(
    "numb" = "High impact",
    "rand" = "Randomly High impact"
  )) +
  ggrepel::geom_text_repel(
    data = subset(effector_comp_summ, rank_median_l <= 18 & condition == "numb"),
    aes(label = source, x = breadth, y = median_loss),
    size = 3,
    vjust = -4.2,
    hjust = 0.5,
    segment.color = "gray",     
    segment.size = 1.1,           
    segment.alpha = 0.7,          
    min.segment.length = 0,
    show.legend = FALSE
  ) +
  annotation_custom(
    my_table, 
    xmin = 0.02,   
    xmax = 0.35,   
    ymin = 0.1,   
    ymax = 0.40    
  ) 

breadth_plt_max <- effector_comp_summ %>% 
  ggplot(aes(x = breadth, y = max_loss, colour = condition)) + 
  geom_point() +
  theme_minimal(base_size = base_size) + 
  labs(x = "Breadth", y = "Maximum loss", colour = "Condition") + 
  scale_color_manual(values = c("#334499", "#994433"), labels = c(
    "numb" = "High impact",
    "rand" = "Randomly High impact"
  )) +
  ggrepel::geom_text_repel(
    data = subset(effector_comp_summ, rank_median_l <= 18 & condition == "numb"),
    aes(label = source, x = breadth, y = max_loss),
    size = 3,
    vjust = -4.2,
    hjust = 0.5,
    segment.color = "gray",     
    segment.size = 1.1,           
    segment.alpha = 0.7,          
    min.segment.length = 0,
    show.legend = FALSE
  ) 


breadth_plt_min <- effector_comp_summ %>% 
  ggplot(aes(x = breadth, y = min_loss, colour = condition)) + 
  geom_point() +
  theme_minimal(base_size = base_size) + 
  labs(x = "Breadth", y = "Min loss", colour = "Condition") + 
  scale_color_manual(values = c("#334499", "#994433"), labels = c(
    "numb" = "High impact",
    "rand" = "Randomly High impact"
  )) +
  ggrepel::geom_text_repel(
    data = subset(effector_comp_summ, rank_median_l <= 18 & condition == "numb"),
    aes(label = source, x = breadth, y = min_loss),
    size = 3,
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





(((bxplt_comp / boxplot_elb) ) |
    (breadth_plt_median /
       breadth_plt_max /
       breadth_plt_min
    )) +
  patchwork::plot_layout(widths = c(2, 3.5)) + 
  patchwork::plot_annotation(tag_levels =  "A") & 
  theme(plot.tag = element_text(size = 8, face = "bold"))




#Supplementary


pca_var_p <- pca_var %>% 
  ggplot(aes(x = pc, y = cumulative)) +
  geom_point() +
  geom_vline(xintercept = 53, colour = "red") +
  theme_minimal(base_size = 25) +
  labs(x = "PC", y = "Cumulative variance explained") +
  theme(panel.grid.major = element_line(color = "grey80", linewidth = 0.5)) + 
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
  theme_minimal(base_size = 25) +
  theme(
    panel.grid.major = element_line(color = "grey80", linewidth = 0.5)
  ) +
  scale_x_continuous(breaks = c(1, seq(10, 90, by = 10), 99)) +
  geom_vline(xintercept = 53, colour = "black") + 
  coord_fixed(15000)



(pca_var_p | null_pca) + 
  patchwork::plot_annotation(tag_levels = "A") 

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
  geom_point() +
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
  labs(x = "Test", y = "Values") +
  theme(legend.position = "none",
        panel.spacing = unit(2, "lines"),
        panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
        
  )

