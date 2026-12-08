library(data.table)
library(ggplot2)
library(patchwork)

in_dir  <- "~/selection_proteins/scripts_figure_may_26/sens_responses/step5_example_curves/data"
fig_dir <- "~/selection_proteins/scripts_figure_may_26/figure_may_26"

bins  <- fread(file.path(in_dir, "example_curves_bins.tsv"))
fits  <- fread(file.path(in_dir, "example_curves_fits.tsv"))
stats <- fread(file.path(in_dir, "example_curves_stats.tsv"))
setnames(stats, c("a1", "a2", "se_a2", "p_a2"), c("b", "c", "se_c", "p_c"), skip_absent = TRUE)   # older output used a1/a2

proxy_order <- c("Health score", "Parental longevity", "Number of children (+EA)")
row_title   <- c("Health score" = "Health score",
                 "Parental longevity" = "Parental longevity",
                 "Number of children (+EA)" = "Number of children")

fmt_p <- function(p) ifelse(p < 1e-300, "p < 1e-300", paste("p =", formatC(p, digits = 2, format = "g")))
stats[, label := sprintf("%s\nc = %.3f, %s", protein, c, fmt_p(p_c))]

# optimum shown only for significantly concave curves with the optimum in range
rng <- fits[, .(xmin = min(P), xmax = max(P)), by = .(proxy, protein)]
opt <- merge(stats, rng, by = c("proxy", "protein"))[c < 0 & p_c < 0.05 & optimum > xmin & optimum < xmax]
opt[, `:=`(optimum_ci_low = pmax(optimum_ci_low, xmin), optimum_ci_high = pmin(optimum_ci_high, xmax))]

plot_row <- function(px) {
  s <- stats[proxy == px]                      # rows already in ranking order
  lv <- s$label
  set_lab <- function(x) {
    x <- merge(x[proxy == px, setdiff(names(x), "label"), with = FALSE], s[, .(protein, label)], by = "protein")
    x[, label := factor(label, levels = lv)]
    x
  }
  b <- set_lab(bins); f <- set_lab(fits); o <- set_lab(opt)

  ggplot() +
    geom_rect(data = o, aes(xmin = optimum_ci_low, xmax = optimum_ci_high, ymin = -Inf, ymax = Inf),
              fill = "aquamarine3", alpha = 0.15) +
    geom_vline(data = o, aes(xintercept = optimum), colour = "aquamarine4", linewidth = 0.4) +
    geom_ribbon(data = f[model == "quadratic"], aes(P, ymin = ci_low, ymax = ci_high),
                fill = "aquamarine4", alpha = 0.2) +
    geom_line(data = f, aes(P, fit, linetype = model, colour = model), linewidth = 0.7) +
    geom_pointrange(data = b, aes(P_mean, fit_mean, ymin = ci_low, ymax = ci_high),
                    size = 0.12, colour = "grey20") +
    facet_wrap(~ label, nrow = 1, scales = "free_y") +
    scale_colour_manual(values = c(linear = "grey50", quadratic = "aquamarine4", spline = "#d95f02"), name = NULL) +
    scale_linetype_manual(values = c(linear = "dashed", quadratic = "solid", spline = "dotted"), name = NULL) +
    labs(x = "Protein level (SD)", y = paste0(row_title[[px]], "\n(SD, mean per bin)")) +
    theme_classic(base_size = 10) +
    theme(legend.position = "top", strip.background = element_blank(),
          strip.text = element_text(size = 8))
}

p <- wrap_plots(lapply(proxy_order, plot_row), ncol = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "A") &
  theme(legend.position = "top")

ggsave(file.path(fig_dir, "supp_fig_example_curves.png"), p, width = 16, height = 10, dpi = 300)
ggsave(file.path(fig_dir, "supp_fig_example_curves.pdf"), p, width = 16, height = 10,
       device = grDevices::quartz, type = "pdf")

# table for the supplement
tab <- stats[, .(proxy, protein, n, c = signif(c, 3), p_c = signif(p_c, 3),
                 optimum = round(optimum, 2),
                 optimum_95CI = sprintf("%.2f to %.2f", optimum_ci_low, optimum_ci_high),
                 p_quad_vs_lin = signif(p_quad_vs_lin, 3),
                 p_spline_vs_quad = signif(p_spline_vs_quad, 3))]
print(tab)
fwrite(tab, "~/selection_proteins/scripts_figure_may_26/data/sens_step5_example_curves_table.tsv", sep = "\t")
