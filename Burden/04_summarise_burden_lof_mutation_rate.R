library(data.table)

orig <- fread("~/alpha_sigmaG_results_all_proteins_0.001_correction_optim.tsv")
orig <- orig[!is.na(Alpha) & pval_alpha < 1, .(Pheno, Alpha, pval_alpha)]
orig[, version := "manuscript"]

new <- fread("~/selection_proteins/scripts_figure_may_26/sens_responses/step3_burden_gene_size/data/burden_alpha_gene_size_corrected.tsv")
cat("Median correlation of log(AF) with log(LoF mutation rate) across proteins:",
    round(median(new[version == "corrected", cor_logAF_logmu], na.rm = TRUE), 3), "\n\n")
new <- new[!is.na(Alpha) & pval_alpha < 1, .(Pheno, Alpha, pval_alpha, version)]

all <- rbind(orig, new)
all[, fdr := p.adjust(pval_alpha, method = "BH"), by = version]

orig_stab <- orig[pval_alpha < 0.05 & Alpha < 0, Pheno]

summ <- all[, {
  sig  <- pval_alpha < 0.05
  sigf <- fdr < 0.05
  m <- merge(orig[, .(Pheno, a0 = Alpha)], data.table(Pheno, a1 = Alpha), by = "Pheno")
  .(n_proteins   = .N,
    stab         = sum(sig & Alpha < 0),
    disr         = sum(sig & Alpha > 0),
    not_sig      = sum(!sig),
    pct_neg      = round(100 * sum(sig & Alpha < 0) / sum(sig), 1),
    fdr_stab     = sum(sigf & Alpha < 0),
    fdr_disr     = sum(sigf & Alpha > 0),
    rho_alpha    = round(cor(m$a0, m$a1, method = "spearman"), 3),
    pct_stab_recovered = round(100 * mean(orig_stab %in% Pheno[sig & Alpha < 0]), 1))
}, by = version]

summ[version == "manuscript", c("rho_alpha", "pct_stab_recovered") := NA]
setorder(summ, -version)
print(summ)
fwrite(summ, "~/selection_proteins/scripts_figure_may_26/data/sens_step3_burden_comparison.tsv", sep = "\t")
