library(effectsize)
library(dplyr)
library(tibble)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(ggalluvial)
library(cowplot)
library(readr)
library(paletteer)


effector_comp <- readRDS("./results/effector_loss_dom_40.RDS")
# Keep only the columns written by 02_sources_to_del.R: this script adds the rest
# and overwrites the same file, so it must not rely on columns from a previous run
sources_to_del_data <- readRDS("results/source_to_del_data.RDS") %>%
  select(dominant_source, n, median, superclass, dominant_effector)
metrics <- readr::read_tsv("results/perturbome_metrics.tsv")
eff_metr <- readRDS("results/source_to_del_data_full.RDS")


# Obtain median of each perturbed source

effector_comp_summ <-
  effector_comp %>%
  group_by(source, condition) %>%
  summarise(median_loss = median(absolute_loss),
            min_loss = min(absolute_loss),
            max_loss = max(absolute_loss)) %>%
  ungroup() %>%
  mutate(rank_median_l = rank(-(effector_comp %>%
                                  group_by(source, condition) %>%
                                  summarise(median_loss = median(absolute_loss)
                                  ) %>%
                                  ungroup())$median_loss)) %>%
  left_join(
    metrics %>%
      select(source, breadth),
    by  = "source"
  )

# Sep by condition


cond_numb_summ <- effector_comp_summ %>%
  filter(condition == "numb")

cond_rand_summ <- effector_comp_summ %>%
  filter(condition == "rand")


wil <- wilcox.test(cond_numb_summ$median_loss, cond_rand_summ$median_loss)


rb <- rank_biserial(cond_numb_summ$median_loss, cond_rand_summ$median_loss)

# Accumulated median

effector_comp_summ_sel <- effector_comp_summ %>%
  filter(condition =="numb") %>%
  arrange((rank_median_l)) %>%
  mutate(accumulated_median = cumsum(median_loss))


find_elbow <- function(x, y) {
  x_norm <- (x - min(x)) / (max(x) - min(x))
  y_norm <- (y - min(y)) / (max(y) - min(y))

  p1 <- c(x_norm[1], y_norm[1])
  p2 <- c(x_norm[length(x_norm)], y_norm[length(y_norm)])

  line_vec <- p2 - p1
  line_len <- sqrt(sum(line_vec^2))

  distances <- sapply(seq_along(x_norm), function(i) {
    pt <- c(x_norm[i], y_norm[i])
    vec_from_p1 <- pt - p1
    abs(line_vec[1] * vec_from_p1[2] - line_vec[2] * vec_from_p1[1]) / line_len
  })

  dist_ratio <- distances / max(distances)
  best_idx <- which.max(distances)

  return(list(
    optimal = x[best_idx],
    distances = distances,
    distance_ratios = dist_ratio
  ))
}


res <- find_elbow(x = effector_comp_summ_sel$rank_median_l, y = effector_comp_summ_sel$accumulated_median)



supplementary_4 <- effector_comp_summ_sel %>%
  ggplot(aes(x = rank_median_l, y  = accumulated_median)) +
  geom_line() +
  geom_text_repel(
    data = subset(effector_comp_summ_sel, rank_median_l <= res$optimal ),
    aes(label = source, x = rank_median_l, y = accumulated_median),
    size = 5,
    vjust = -2,
    hjust = 1.5,
    segment.color = "gray50",
    segment.size = 1.2,
    segment.alpha = 0.7,
    min.segment.length = 0
  ) +
  geom_point(aes(x = rank_median_l, y  = accumulated_median), size = 3) +
  annotate("segment", x = min(effector_comp_summ_sel$rank_median_l), y = min(effector_comp_summ_sel$accumulated_median), xend = max(effector_comp_summ_sel$rank_median_l), yend = max(effector_comp_summ_sel$accumulated_median), color = "red", linewidth = 1) +
  annotate("point", x = res$optimal, y = effector_comp_summ_sel$accumulated_median[effector_comp_summ_sel$rank_median_l == res$optimal], size = 6, colour = "red") +
  scale_x_continuous(breaks = seq(0, 140, by = 5)) +
  theme_cowplot(font_size = 25) +
  labs( x = "Rank", y = "Accumulated median loss")

supplementary_4

dir.create("plots", showWarnings = FALSE)
ggsave("plots/supplementary_4.jpeg", supplementary_4, width = 20, height = 10, dpi = 300, bg = "white", device = "jpeg", quality = 95)
ggsave("plots/supplementary_4.pdf", supplementary_4, width = 20, height = 10, dpi = 300, bg = "white", device = cairo_pdf)




sources_to_del_data <- sources_to_del_data %>%
  mutate(rank_imp  = rank(-n),
         rank_eff = rank(-median)) %>%
  left_join(effector_comp_summ %>%
              select(-breadth) %>%
              rename("dominant_source" = "source"),
            by = "dominant_source") %>%
  mutate(
    over_elb = ifelse(rank_median_l <= res$optimal, 1, 0))

elb_abs <- wilcox.test(formula = sources_to_del_data$median_loss ~ factor(sources_to_del_data$over_elb))
elb_abs <- wilcox.test(formula = sources_to_del_data$median_loss ~ factor(sources_to_del_data$over_elb))


rb_elb <- rank_biserial(x = sources_to_del_data$median_loss ~ factor(sources_to_del_data$over_elb))


summary_deaffer <-
  effector_comp_summ %>%
  summarise(
    wil_median_all = wilcox.test(median_loss ~ condition)$p.value,
    wil_max_all = wilcox.test(max_loss ~ condition)$p.value,
    wil_min_all = wilcox.test(min_loss ~ condition)$p.value
    ) %>%
  t() %>%
  as.data.frame() %>%
  rename(
    p_val = "V1",
  ) %>%
  mutate(
         p_adj = p.adjust(p_val, method = "holm"),
         comp = "HighImp_vs_Rand",
         test = c("median", "max", "min"),
         join = paste(test, comp)
         ) %>%
  bind_rows(
    sources_to_del_data %>%
      summarise(
        wil_median_elb = wilcox.test(median_loss ~ over_elb)$p.value,
        wil_max_elb = wilcox.test(median_loss ~ over_elb)$p.value,
        wil_min_elb = wilcox.test(median_loss ~ over_elb)$p.value,
      ) %>%
      t() %>%
      as.data.frame() %>%
      rename(
        p_val = "V1",
      ) %>%
      mutate(
        p_adj = p.adjust(p_val, method = "holm"),
        comp = "OverElb_vs_Under",
        test = c("median", "max", "min"),
        join = paste(test, comp)
      )
  ) %>%
  left_join(
    effector_comp_summ %>%
      summarise(
        rank_bis_median = rank_biserial(x = median_loss ~ factor(condition))$r_rank_biserial,
        rank_bis_max = rank_biserial(x = max_loss ~ factor(condition))$r_rank_biserial,
        rank_bis_min = rank_biserial(x = min_loss ~ factor(condition))$r_rank_biserial,
      ) %>%
      t() %>%
      as.data.frame() %>%
      rename(
        rank_bis = "V1",
      ) %>%
      mutate(
        comp = "HighImp_vs_Rand",
        test = c("median", "max", "min"),
        join = paste(test, comp)
      ) %>%
      bind_rows(
        sources_to_del_data %>%
          summarise(
            rank_bis_median_elb = rank_biserial(x = median_loss ~ factor(over_elb))$r_rank_biserial,
            rank_bis_max_elb = rank_biserial(x = max_loss ~ factor(over_elb))$r_rank_biserial,
            rank_bis_min_elb = rank_biserial(x = min_loss ~ factor(over_elb))$r_rank_biserial,
          ) %>%
          t() %>%
          as.data.frame() %>%
          rename(
            rank_bis = "V1",
          ) %>%
          mutate(
            comp = "OverElb_vs_Under",
            test = c("median", "max", "min"),
            join = paste(test, comp)
          )
      ) %>%
      select(-c(comp, test)),
    by = "join"
  )

write_tsv(summary_deaffer, "./results/summary_deaffer.tsv")
saveRDS(effector_comp_summ, "./results/effector_comp_summ.RDS")
saveRDS(sources_to_del_data, "./results/source_to_del_data.RDS")
