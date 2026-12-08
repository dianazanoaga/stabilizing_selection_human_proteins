library(data.table)
library(readxl)
library(splines)

data_dir <- "/data/FAC/FBM/DBC/zkutalik/default_sensitive/mzanoaga/selection_proteins/00_file_preparation/data"
out_dir  <- "/data/FAC/FBM/DBC/zkutalik/default_sensitive/mzanoaga/selection_proteins/01_quadratic_regression/data/sens_step5"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# the 6 proteins with the strongest stabilizing signalfor each fitness proxy
proteins_by_proxy <- list(
  "Health score"             = c("PENK", "CHCHD10", "EFNA4", "YAP1", "FCER2", "PALM2"),
  "Parental longevity"       = c("PGA4", "MSTN", "NPTXR", "LRP11", "NTproBNP", "SCG2"),
  "Number of children (+EA)" = c("IGFBP2", "ADIPOQ", "CDH3", "CKB", "EFNA1", "MOG")
)
example_proteins <- unique(unlist(proteins_by_proxy))
n_bins <- 20

prot <- as.data.frame(fread(file.path(data_dir, "prot_file_for_regression_filtered_Sample")))
prot <- prot[, 1:2924]
prot[prot == ""] <- NA
missing <- setdiff(example_proteins, names(prot))
if (length(missing)) stop("Proteins not found in the protein file: ", paste(missing, collapse = ", "))
prot <- prot[, c("eid", example_proteins)]
prot[, -1] <- lapply(prot[, -1], as.numeric)

all_cov <- as.data.frame(fread(file.path(data_dir, "df_all_pheno_cov_filter_removed_and_add")))
all_cov <- all_cov[, -1]
covs <- all_cov[, 1:45]                                    # eid, age, age2, sex, batch, PC1-40

load(file.path(data_dir, "longevity.RData"))               # df_both
longevity <- data.frame(eid = df_both[[1]], pheno = df_both[[14]])

df_z2 <- as.data.frame(read_excel(file.path(data_dir, "df_composite_regression_and_correlation_zscore.xlsx")))
health <- data.frame(eid = df_z2[[1]], pheno = df_z2[[46]])

load(file.path(data_dir, "pheno_n.children_M_and_F.RData"))
nch <- merge(data_n_child_fathered[, c(1, 6)], data_n_live_births_fem[, c(1, 6)], by = "eid")
nch$pheno <- rowSums(nch[, 2:3], na.rm = TRUE)
nch <- nch[nch$pheno < 10, c("eid", "pheno")]

load(file.path(data_dir, "pheno_education_att.RData"))     # data_qualif
ea <- data.frame(eid = data_qualif[[1]],
                 EA  = ifelse(is.na(data_qualif[[30]]), NA, as.numeric(data_qualif[[30]] > 19)))
covs_edu <- merge(covs, ea, by = "eid")
covs_edu$EA_sex <- ifelse(is.na(covs_edu$sex) | is.na(covs_edu$EA), NA, covs_edu$sex * covs_edu$EA)

make_fitness <- function(pheno, cov_df, residualise = TRUE, invert = FALSE) {
  d <- merge(cov_df, pheno, by = "eid")
  d <- d[d$eid %in% prot$eid, ]
  d <- d[order(d$eid), ]
  if (residualise) {
    y <- residuals(lm(pheno ~ ., data = d[, -1], na.action = na.exclude))
  } else {
    y <- if (invert) -d$pheno else d$pheno
  }
  data.frame(eid = d$eid, fitness = as.numeric(scale(y)))
}

proxies <- list(
  "Health score"            = make_fitness(health,    covs,     residualise = FALSE, invert = TRUE),
  "Parental longevity"      = make_fitness(longevity, covs),
  "Number of children (+EA)" = make_fitness(nch,      covs_edu)
)

bins_out <- list(); fits_out <- list(); stats_out <- list()

for (px in names(proxies)) {
  fit_d <- merge(proxies[[px]], prot, by = "eid")
  for (g in proteins_by_proxy[[px]]) {
    cat(px, "-", g, "\n")
    d <- data.frame(fitness = fit_d$fitness, P = as.numeric(scale(fit_d[[g]])))
    d <- d[complete.cases(d), ]

    # 1. binned means with 95% CI
    d$bin <- cut(d$P, unique(quantile(d$P, seq(0, 1, length.out = n_bins + 1))),
                 include.lowest = TRUE, labels = FALSE)
    b <- as.data.table(d)[, .(P_mean = mean(P), fit_mean = mean(fitness),
                             se = sd(fitness) / sqrt(.N), n = .N), by = bin][order(bin)]
    b[, `:=`(ci_low = fit_mean - 1.96 * se, ci_high = fit_mean + 1.96 * se)]
    bins_out[[length(bins_out) + 1]] <- b[, .(proxy = px, protein = g, bin, P_mean, fit_mean, ci_low, ci_high, n)]

    # 2-3. linear, quadratic and spline fits
    m_lin  <- lm(fitness ~ P, data = d)
    m_quad <- lm(fitness ~ P + I(P^2), data = d)
    m_spl  <- lm(fitness ~ ns(P, df = 4), data = d)

    grid <- data.frame(P = seq(quantile(d$P, 0.005), quantile(d$P, 0.995), length.out = 200))
    pr <- function(m, nm) {
      x <- predict(m, grid, se.fit = TRUE)
      data.table(proxy = px, protein = g, model = nm, P = grid$P, fit = x$fit,
                 ci_low = x$fit - 1.96 * x$se.fit, ci_high = x$fit + 1.96 * x$se.fit)
    }
    fits_out[[length(fits_out) + 1]] <- rbind(pr(m_lin, "linear"), pr(m_quad, "quadratic"), pr(m_spl, "spline"))

    cf <- coef(m_quad); V <- vcov(m_quad)
    b_lin <- cf["P"]; c_quad <- cf["I(P^2)"]
    opt  <- -b_lin / (2 * c_quad)
    grad <- c(-1 / (2 * c_quad), b_lin / (2 * c_quad^2))
    opt_se <- sqrt(as.numeric(t(grad) %*% V[c("P", "I(P^2)"), c("P", "I(P^2)")] %*% grad))
    cq <- summary(m_quad)$coefficients

    stats_out[[length(stats_out) + 1]] <- data.table(
      proxy = px, protein = g, n = nrow(d),
      b = b_lin, c = c_quad, se_c = cq["I(P^2)", 2], p_c = cq["I(P^2)", 4],
      optimum = opt, optimum_ci_low = opt - 1.96 * opt_se, optimum_ci_high = opt + 1.96 * opt_se,
      p_quad_vs_lin   = anova(m_lin, m_quad)$`Pr(>F)`[2],    # does curvature improve the fit?
      p_spline_vs_quad = anova(m_quad, m_spl)$`Pr(>F)`[2]    # does a flexible fit improve on the quadratic?
    )
  }
}

fwrite(rbindlist(bins_out),  file.path(out_dir, "example_curves_bins.tsv"),  sep = "\t")
fwrite(rbindlist(fits_out),  file.path(out_dir, "example_curves_fits.tsv"),  sep = "\t")
fwrite(rbindlist(stats_out), file.path(out_dir, "example_curves_stats.tsv"), sep = "\t")
print(rbindlist(stats_out))
cat("Saved to", out_dir, "\n")
