library(data.table)
library(readxl)

new_dir <- "~/selection_proteins/scripts_figure_may_26/sens_responses/step2_covariates_in_model/data/sens_step2"      
old_dir <- "~/selection_proteins/data_last/process"

pairs <- list(
  health_score   = "p_health_score.tsv",
  longevity      = "p_longevity.tsv",
  n.children_edu = "p_nchild_edu.tsv",
  n.children     = "p_nchil_noedu.tsv"
)

# h2 per protein from LDpred2 (trans only)
ld <- as.data.frame(read_excel(file.path(old_dir, "ldpred2-auto_proteins_coefficients_no_cis.xlsx")))
ld <- ld[!is.na(ld$alpha_est_1), ]
colnames(ld)[1] <- "Gene"
ld <- ld[!duplicated(ld$Gene), ]
h2_lookup <- data.table(Gene = ld$Gene, h2_est_1 = ld$h2_est_1)

prep <- function(d) {
  d <- as.data.table(d)
  d[Gene == "PSCA.x", Gene := "PSCA"]
  d[, fdr_quad := p.adjust(PValues_quad, method = "fdr")]
  d[, optimum := -Coefficients_lin / (2 * Coefficients_quad)]
  d[, dist := as.integer(!is.na(optimum) & abs(optimum) < 1)]
  d <- merge(d, h2_lookup, by = "Gene")
  d[dist == 1 & h2_est_1 > 0.1]
}

count <- function(d, pcol) {
  sig  <- d[[pcol]] < 0.05
  stab <- sum(sig & d$Coefficients_quad < 0)
  disr <- sum(sig & d$Coefficients_quad > 0)
  list(stab = stab, disr = disr, not_sig = sum(!sig), pct_neg = round(100 * stab / (stab + disr), 1))
}

out <- rbindlist(lapply(names(pairs), function(nm) {
  new <- prep(read_excel(file.path(new_dir, paste0("protein_regression_", nm, "_covariates_in_model.xlsx"))))
  old <- prep(fread(file.path(old_dir, pairs[[nm]])))

  all_new <- as.data.table(read_excel(file.path(new_dir, paste0("protein_regression_", nm, "_covariates_in_model.xlsx"))))
  all_old <- fread(file.path(old_dir, pairs[[nm]]))
  m <- merge(all_old[, .(Gene, c_old = Coefficients_quad)], all_new[, .(Gene, c_new = Coefficients_quad)], by = "Gene")

  stab_old <- old[PValues_quad < 0.05 & Coefficients_quad < 0, Gene]
  stab_new <- new[PValues_quad < 0.05 & Coefficients_quad < 0, Gene]

  rbind(
    data.table(proxy = nm, version = "manuscript",        as.data.table(count(old, "PValues_quad")),
               fdr_stab = count(old, "fdr_quad")$stab, fdr_disr = count(old, "fdr_quad")$disr),
    data.table(proxy = nm, version = "covariates_in_model", as.data.table(count(new, "PValues_quad")),
               fdr_stab = count(new, "fdr_quad")$stab, fdr_disr = count(new, "fdr_quad")$disr,
               rho_quad = round(cor(m$c_old, m$c_new, method = "spearman"), 3),
               pct_stab_recovered = round(100 * mean(stab_old %in% stab_new), 1)),
    fill = TRUE
  )
}), fill = TRUE)

print(out)
fwrite(out, "~/selection_proteins/scripts_figure_may_26/data/sens_step2_comparison.tsv", sep = "\t")

