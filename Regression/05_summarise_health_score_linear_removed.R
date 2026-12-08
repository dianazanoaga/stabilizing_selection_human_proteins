library(data.table)
library(readxl)
library(ggplot2)

res <- fread("~/selection_proteins/data_last/sens_step1/health_score_linear_removed.tsv")
res[Gene == "PSCA.x", Gene := "PSCA"]

orig <- fread("~/selection_proteins/data_last/process/p_health_score.tsv")
chk  <- merge(res[, .(Gene, a2_orig)], orig[, .(Gene, Coefficients_quad)], by = "Gene")
cat("Correlation with manuscript a2:", round(cor(chk$a2_orig, chk$Coefficients_quad), 4), "\n")

# filters
ld <- as.data.frame(read_excel("~/selection_proteins/data_last/process/ldpred2-auto_proteins_coefficients_no_cis.xlsx"))
ld <- ld[!is.na(ld$alpha_est_1), ]
colnames(ld)[1] <- "Gene"
ld <- ld[!duplicated(ld$Gene), ]
res <- merge(res, data.table(Gene = ld$Gene, h2_est_1 = ld$h2_est_1), by = "Gene")

res[, optimum := -a1_orig / (2 * a2_orig)]
d <- res[!is.na(optimum) & abs(optimum) < 1 & h2_est_1 > 0.1]
d[, fdr_a2_res := p.adjust(p_a2_res, method = "BH")]

stab <- d[p_a2_orig < 0.05 & a2_orig < 0]
cat("\nProteins after filters:", nrow(d), "\n")
cat("Stabilizing in manuscript (should be ~661):", nrow(stab), "\n")

cat("\nAfter removing linear effects, among the stabilizing proteins:\n")
cat("  a2 still negative:", sum(stab$a2_res < 0), "of", nrow(stab), "\n")
cat("  a2 negative, nominal p < 0.05:", sum(stab$a2_res < 0 & stab$p_a2_res < 0.05), "\n")
cat("  a2 negative, FDR < 0.05:", sum(stab$a2_res < 0 & stab$fdr_a2_res < 0.05), "\n")
cat("  median a2_res / a2_orig:", round(median(stab$a2_res / stab$a2_orig), 3), "\n")

cat("\nAll filtered proteins (n =", nrow(d), "):\n")
cat("  negative a2, FDR < 0.05:", sum(d$a2_res < 0 & d$fdr_a2_res < 0.05), "\n")
cat("  positive a2, FDR < 0.05:", sum(d$a2_res > 0 & d$fdr_a2_res < 0.05), "\n")

ct <- cor.test(d$a2_orig, d$a2_res, method = "spearman", exact = FALSE)
cat("  Spearman a2_orig vs a2_res: rho =", round(ct$estimate, 3), ", p =", signif(ct$p.value, 3), "\n")

fwrite(d, "~/selection_proteins/scripts_figure_may_26/data/sens_step1_health_score_linear_removed.tsv", sep = "\t")

p <- ggplot(stab, aes(a2_orig, a2_res)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
  geom_point(aes(colour = a2_res < 0 & fdr_a2_res < 0.05), alpha = 0.6, size = 1.4) +
  scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "aquamarine4"),
                      labels = c("not significant", "a2 < 0 after removal (FDR < 0.05)"), name = NULL) +
  labs(x = "a2, manuscript health score",
       y = "a2, health score with linear protein effects removed") +
  theme_classic(base_size = 12) +
  theme(legend.position = "top")

ggsave("~/selection_proteins/scripts_figure_may_26/figure_may_26/sens_step1_health_score_linear_removed.png",
       p, width = 6, height = 5.5, dpi = 300)

