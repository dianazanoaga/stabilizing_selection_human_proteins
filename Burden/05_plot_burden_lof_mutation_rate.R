library(data.table)
library(ggplot2)

orig <- fread("~/alpha_sigmaG_results_all_proteins_0.001_correction_optim.tsv")
orig <- orig[!is.na(Alpha) & pval_alpha < 1, .(Pheno, Alpha, pval_alpha)]
orig[, version := "manuscript"]

new <- fread("~/selection_proteins/scripts_figure_may_26/sens_responses/step3_burden_gene_size/data/burden_alpha_gene_size_corrected.tsv")
new <- new[!is.na(Alpha) & pval_alpha < 1, .(Pheno, Alpha, pval_alpha, version)]

d <- rbind(orig, new)
d[, version := factor(version,
  levels = c("manuscript", "original_mu_genes", "corrected", "corrected_nocis"),
  labels = c("Main analysis",
             "Main analysis\n(genes with gnomAD LoF mutation rate only)",
             "Adjusted for LoF mutation rate",
             "Adjusted for LoF mutation rate\n+ encoding gene excluded"))]
d[, significance := fifelse(pval_alpha < 0.05, "p < 0.05", "not significant")]

xlim <- c(-5, 5)

lab <- d[, .(n = .N,
             median_alpha = median(Alpha),
             pct_neg = round(100 * sum(pval_alpha < 0.05 & Alpha < 0) / sum(pval_alpha < 0.05), 1),
             n_outside = sum(Alpha < xlim[1] | Alpha > xlim[2])),
         by = version]
lab[, text := sprintf("n = %d\nmedian = %.2f\n%.1f%% negative\n(of p < 0.05)\n%d outside [-5, 5]",
                      n, median_alpha, pct_neg, n_outside)]
print(lab)

p <- ggplot(d, aes(Alpha, fill = significance)) +
  geom_histogram(binwidth = 0.2, boundary = 0, colour = "white", linewidth = 0.1) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey30") +
  geom_text(data = lab, aes(x = xlim[1], y = Inf, label = text),
            inherit.aes = FALSE, hjust = 0, vjust = 1.2, size = 3) +
  facet_wrap(~ version, ncol = 2) +
  scale_fill_manual(values = c("p < 0.05" = "aquamarine4", "not significant" = "grey75"), name = NULL) +
  coord_cartesian(xlim = xlim) +
  labs(x = expression("Burden frequency-dependence parameter " * alpha[b]), y = "Number of proteins") +
  theme_classic(base_size = 11) +
  theme(legend.position = "top", strip.background = element_blank(),
        strip.text = element_text(face = "bold"))

ggsave("~/selection_proteins/scripts_figure_may_26/figure_may_26/sens_step3_alpha_distributions.png",
       p, width = 8, height = 6.5, dpi = 300)
ggsave("~/selection_proteins/scripts_figure_may_26/figure_may_26/sens_step3_alpha_distributions.pdf",
       p, width = 8, height = 6.5, device = grDevices::quartz, type = "pdf")
