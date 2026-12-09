# Supplementary Figure 3, step 2 of 3: where does the effector order stop being
# stable as rho grows?
#
# Effector order: the effector groups ranked by the effective number of units
# feeding them (results/rho_grid_feeding_units.rds, from 10_1_rho_grid.R).
#
#   pairwise change    : 1 - Spearman between the orders at every pair of rho values (panel A)
#   consecutive change : 1 - Spearman between the orders at rho and rho + 0.01      (panel B)
#
# Breakpoint: segmented (broken-stick) regression on log10 of the consecutive
# change (Muggeo 2003, Stat Med 22:3055):
#   log10 y = a + b * rho + c * max(rho - tau, 0)
# where tau minimises the residual sum of squares over 0.60 to 0.97 every 0.001.
#
# 95% interval: percentile bootstrap over the effector groups; the groups are
# resampled with replacement 1,000 times and the curve and the model are
# recomputed on each resample (panel C).
#
# Output: results/rho_breakpoint.rds (for the figure), results/rho_breakpoint.tsv

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tibble)
})

set.seed(2003)

N_BOOT <- 1000L
TAUS <- seq(0.60, 0.97, by = 0.001)

feed <- readRDS("results/rho_grid_feeding_units.rds")
rhos <- as.numeric(colnames(feed))
nr <- length(rhos)

stopifnot(nr > 2L, all(abs(diff(rhos) - 0.01) < 1e-9))

# Panel A: every pair of rho values.
spearman <- cor(feed, method = "spearman")
pairwise <- tibble(
  rho_a = rhos[row(spearman)],
  rho_b = rhos[col(spearman)],
  spearman = as.vector(spearman)
)

# Panel B: change between consecutive rho values, on the groups g.
consecutive_change <- function(g) {
  data.frame(
    rho = rhos[-nr],
    y = vapply(seq_len(nr - 1L), function(i) {
      1 - cor(feed[g, i], feed[g, i + 1L], method = "spearman")
    }, numeric(1L))
  )
}

fit_breakpoint <- function(d) {
  ly <- log10(pmax(d$y, 1e-6))
  design <- function(tau) cbind(1, d$rho, pmax(d$rho - tau, 0))

  rss <- vapply(TAUS, function(tau) sum(lm.fit(design(tau), ly)$residuals^2), numeric(1L))
  tau <- TAUS[which.min(rss)]
  co <- lm.fit(design(tau), ly)$coefficients

  list(
    tau = tau,
    line = data.frame(rho = d$rho, fit = 10^(design(tau) %*% co)[, 1L])
  )
}

groups <- seq_len(nrow(feed))
observed <- consecutive_change(groups)
fit <- fit_breakpoint(observed)

# Panel C: bootstrap over the effector groups.
boot <- replicate(N_BOOT, fit_breakpoint(consecutive_change(sample(groups, replace = TRUE)))$tau)

summary_tab <- tibble(
  breakpoint = fit$tau,
  ci_low = unname(quantile(boot, 0.025)),
  ci_high = unname(quantile(boot, 0.975)),
  # largest consecutive change over its median below the breakpoint
  max_fold_change = max(observed$y) / median(observed$y[observed$rho < fit$tau]),
  n_effector_groups = nrow(feed),
  n_bootstrap = N_BOOT
)

saveRDS(
  list(
    pairwise = pairwise,
    consecutive = observed,
    fit = fit$line,
    boot = boot,
    summary = summary_tab
  ),
  "results/rho_breakpoint.rds"
)

write_tsv(summary_tab, "results/rho_breakpoint.tsv")

print(summary_tab, width = Inf)
