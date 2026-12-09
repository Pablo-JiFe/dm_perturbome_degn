# Supplementary Figure 3, step 3 of 3: choice of rho.
#
#   a: 1 - Spearman of the effector order between every pair of rho values from 0.85 to 0.99
#   b: change in effector order between consecutive rho values, with the
#      segmented-regression fit; dashed line and bar = breakpoint and its 95% bootstrap CI
#   c: breakpoints across the bootstrap resamples of the effector groups; band = 95% CI
#
# Reads results/rho_breakpoint.rds (10_2_rho_breakpoint.R).
# Output: plots/supplementary_3.pdf, plots/supplementary_3.jpeg (journal style, 7 pt text).

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(patchwork)
})

dir.create("plots", showWarnings = FALSE)

bp <- readRDS("results/rho_breakpoint.rds")
sb <- bp$summary

INK <- "#222222"
BLUE <- "#1b6ca8"

th <- theme_classic(base_size = 7, base_family = "sans") +
  theme(
    text = element_text(colour = INK),
    axis.text = element_text(colour = INK, size = 6),
    axis.line = element_line(linewidth = 0.25),
    axis.ticks = element_line(linewidth = 0.25),
    legend.title = element_text(size = 6),
    legend.text = element_text(size = 6),
    plot.tag = element_text(face = "bold", size = 8),
    plot.margin = margin(2, 4, 2, 2)
  )

plain <- function(v) format(v, scientific = FALSE, drop0trailing = TRUE)

# a: effector order compared between every pair of rho values from 0.85
pairs_high <- bp$pairwise |>
  filter(rho_a >= 0.85, rho_b >= 0.85, rho_a != rho_b)

zb <- seq(0.85, 0.99, 0.01)
zl <- ifelse(zb %in% c(0.85, 0.9, 0.95, 0.99), sprintf("%.2f", zb), "")

pa <- ggplot(pairs_high, aes(rho_a, rho_b, fill = 1 - spearman)) +
  geom_tile() +
  scale_fill_viridis_c(option = "mako", direction = -1, trans = "log10",
                       labels = plain, name = "1 − Spearman") +
  scale_x_continuous(breaks = zb, labels = zl, expand = c(0, 0)) +
  scale_y_continuous(breaks = zb, labels = zl, expand = c(0, 0)) +
  coord_equal() +
  labs(x = "ρ", y = "ρ") +
  th +
  theme(axis.line = element_blank(),
        legend.key.width = unit(2, "mm"),
        legend.key.height = unit(6, "mm"))

# b: change between consecutive rho values with the segmented-regression fit
d <- bp$consecutive
ytop <- max(d$y) * 1.4

brk <- seq(0.5, 0.95, 0.05)
lab <- ifelse(brk %in% c(0.5, 0.6, 0.7, 0.8, 0.9), sprintf("%.1f", brk), "")

pb <- ggplot(d, aes(rho, y)) +
  geom_vline(xintercept = sb$breakpoint, linewidth = 0.3, linetype = "22", colour = INK) +
  geom_point(size = 0.7, colour = BLUE) +
  geom_line(data = bp$fit, aes(rho, fit), linewidth = 0.4, colour = INK) +
  annotate("segment", x = sb$ci_low, xend = sb$ci_high, y = ytop, yend = ytop,
           linewidth = 0.6, colour = INK) +
  annotate("point", x = sb$breakpoint, y = ytop, size = 1.2, colour = INK) +
  annotate("text", x = sb$ci_low - 0.008, y = ytop, hjust = 1, vjust = 0.5,
           size = 2.1, lineheight = 1.05,
           label = sprintf("breakpoint ρ = %.2f\n95%% CI %.3f–%.3f",
                           sb$breakpoint, sb$ci_low, sb$ci_high)) +
  scale_x_continuous(breaks = brk, labels = lab, expand = c(0, 0.004)) +
  scale_y_log10(labels = plain, expand = expansion(mult = c(0.03, 0.06))) +
  labs(x = "ρ", y = "Change in effector order") +
  th

# c: bootstrap distribution of the breakpoint
pc <- ggplot(tibble(tau = bp$boot), aes(tau)) +
  annotate("rect", xmin = sb$ci_low, xmax = sb$ci_high, ymin = 0, ymax = Inf, fill = "#e6eef5") +
  geom_histogram(binwidth = 0.002, boundary = 0.9, fill = BLUE, colour = "white", linewidth = 0.15) +
  geom_vline(xintercept = sb$breakpoint, linewidth = 0.3, linetype = "22", colour = INK) +
  annotate("text", x = sb$ci_high + 0.002, y = Inf, vjust = 1.5, hjust = 0,
           size = 2.1, label = "95% CI", colour = "#5b7d99") +
  scale_x_continuous(limits = c(0.86, 0.94), breaks = seq(0.86, 0.94, 0.02), expand = c(0, 0)) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Breakpoint ρ (bootstrap)", y = "Resamples") +
  th

supplementary_3 <- (pa | (pb / pc)) +
  plot_layout(widths = c(1.15, 1)) +
  plot_annotation(tag_levels = "a")

ggsave("plots/supplementary_3.jpeg", supplementary_3, width = 180, height = 115, units = "mm",
       dpi = 300, bg = "white", device = "jpeg", quality = 95)
ggsave("plots/supplementary_3.pdf", supplementary_3, width = 180, height = 115, units = "mm",
       bg = "white", device = cairo_pdf)

message("saved: plots/supplementary_3.{pdf,jpeg}")
