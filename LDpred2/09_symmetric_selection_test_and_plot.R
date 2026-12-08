library(data.table)
library(ggplot2)
library(patchwork)

in_file <- "~/selection_proteins/scripts_figure_may_26/sens_responses/step4_symmetric_selection/data/cis_pqtl_minor_allele_effects.tsv"
out_dir <- "~/selection_proteins/scripts_figure_may_26"   

# ---- 1. Data ----

d <- fread(in_file)
d <- d[!is.na(beta_minor) & beta_minor != 0 & maf > 0]
d[, direction := fifelse(beta_minor > 0, "increasing", "decreasing")]
d[, maf_bin := cut(maf, c(0, 0.02, 0.05, 0.2, 0.5), include.lowest = TRUE,
                   labels = c("1-2%", "2-5%", "5-20%", "20-50%"))]   # cis-pQTLs have MAF >= 1%
cat("Independent cis-pQTLs:", nrow(d), "in", uniqueN(d$prs_key), "proteins\n")


balance <- function(x) {
  k  <- sum(x == "increasing")
  bt <- binom.test(k, length(x), 0.5)
  list(n = length(x), pct_increasing = 100 * k / length(x),
    ci_low = 100 * bt$conf.int[1], ci_high = 100 * bt$conf.int[2], p_binom = bt$p.value)
}
bal <- rbind(d[, balance(direction), by = maf_bin][order(maf_bin)],
             d[, c(maf_bin = "All", balance(direction))])
bal[, maf_bin := factor(maf_bin, c("1-2%", "2-5%", "5-20%", "20-50%", "All"))]
cat("\n== Direction balance ==\n"); print(bal, digits = 3)


fit <- lm(log(beta_minor^2) ~ log(maf * (1 - maf)) * direction, data = d)
cf  <- coef(summary(fit))
slopes <- data.table(
  slope_decreasing = cf["log(maf * (1 - maf))", 1],
  slope_increasing = cf["log(maf * (1 - maf))", 1] + cf["log(maf * (1 - maf)):directionincreasing", 1],
  p_difference     = cf["log(maf * (1 - maf)):directionincreasing", 4]
)
cat("\n== Slope of log(beta^2) on log(MAF(1-MAF)) ==\n"); print(slopes, digits = 3)

fwrite(bal,    file.path(out_dir, "data/sens_step4_direction_balance.tsv"), sep = "\t")
fwrite(slopes, file.path(out_dir, "data/sens_step4_slopes.tsv"), sep = "\t")


# ---- 4. Figure ----

cols <- c(increasing = "#d95f02", decreasing = "#1b9e77")

pA <- ggplot(d, aes(maf, beta_minor, colour = direction)) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  geom_point(alpha = 0.25, size = 0.8) +
  geom_smooth(method = "loess", formula = y ~ x, se = TRUE, linewidth = 0.8) +
  scale_x_log10() +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.05, base = 10),   # keeps the sign
                     breaks = c(-2, -1, -0.5, -0.2, -0.1, 0, 0.1, 0.2, 0.5, 1, 2)) +
  scale_colour_manual(values = cols, name = NULL,
                      labels = c(increasing = "minor allele increases protein",
                                 decreasing = "minor allele decreases protein")) +
  labs(x = "Minor allele frequency (log scale)", y = "Effect of minor allele (SD, pseudo-log scale)") +
  theme_classic(base_size = 12) + theme(legend.position = "top")

pB <- ggplot(bal, aes(maf_bin, pct_increasing)) +
  geom_hline(yintercept = 50, linetype = "dashed", colour = "grey40") +
  geom_pointrange(aes(ymin = ci_low, ymax = ci_high), size = 0.4) +
  coord_cartesian(ylim = c(45, 55)) +
  labs(x = "Minor allele frequency bin", y = "% minor alleles increasing protein (95% CI)") +
  theme_classic(base_size = 12)

p <- pA + pB + plot_layout(widths = c(1.2, 1)) + plot_annotation(tag_levels = "A")

ggsave(file.path(out_dir, "figure_may_26/sens_step4_symmetric_selection.png"), p, width = 13, height = 5.5, dpi = 300)
ggsave(file.path(out_dir, "figure_may_26/sens_step4_symmetric_selection.pdf"), p, width = 13, height = 5.5)
