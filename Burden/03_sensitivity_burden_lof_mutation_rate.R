library(data.table)

base_dir     <- "/data/FAC/FBM/DBC/zkutalik/default_sensitive/mzanoaga/likelihood_zoltan_for_gene_burden/data"
per_prot_dir <- file.path(base_dir, "per_protein_0.001")
gnomad_file  <- file.path(base_dir, "gnomad.v4.1.constraint_metrics.tsv")   
out_dir      <- file.path(base_dir, "sens_step3")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

files <- list.files(per_prot_dir, pattern = "^gene_burden_.*\\.tsv$", full.names = TRUE)

# ---- 1. gnomAD LoF mutation rate per gene ----

gn <- fread(gnomad_file, select = c("gene", "mane_select", "canonical", "lof.mu"))
gn <- gn[!is.na(gene) & gene != "" & !is.na(lof.mu) & lof.mu > 0]   
gn[, pri := fifelse(mane_select %in% c(TRUE, "true"), 1L, fifelse(canonical %in% c(TRUE, "true"), 2L, 3L))]
setorder(gn, gene, pri)
mu <- unique(gn, by = "gene")[, .(gene, lof_mu = lof.mu)]
cat("Genes with a LoF mutation rate:", nrow(mu), "\n")

# ---- 2. Likelihoods  ----

logLr <- function(par, b, se, q) {
  a <- par[1]; sigG <- exp(par[2])
  sum(dnorm(b, mean = 0, sd = sqrt(sigG^2 * (q * (1 - q))^a + se^2), log = TRUE))
}
logLnr <- function(par, b, se, q) {
  sigG <- exp(par[1])
  sum(dnorm(b, mean = 0, sd = sqrt(sigG^2 + se^2), log = TRUE))
}

fit_alpha <- function(b, se, q) {
  if (length(b) < 5) return(list(Alpha = NA_real_, sigG = NA_real_, pval_alpha = NA_real_, n_genes = length(b)))
  res0 <- optim(par = log(sd(b)), fn = logLnr, method = "Brent", control = list(fnscale = -1),
                b = b, se = se, q = q, lower = -100, upper = 10)
  res  <- optim(par = c(0, res0$par[1]), fn = logLr, method = "Nelder-Mead", control = list(fnscale = -1),
                b = b, se = se, q = q)
  LR <- 2 * (res$value - res0$value)
  list(Alpha = res$par[1], sigG = exp(res$par[2]),
       pval_alpha = pchisq(LR, df = 1, lower.tail = FALSE), n_genes = length(b))
}

# rank-mapping: same AF values, re-ordered by the residual of log(AF) ~ log(mu)
size_corrected_af <- function(q, lof_mu) {
  resid <- residuals(lm(log(q) ~ log(lof_mu)))
  sort(q)[rank(resid, ties.method = "first")]
}


# ---- 3. Fit the three versions for every protein ----

res_all <- rbindlist(lapply(seq_along(files), function(i) {
  f <- files[i]
  if (i %% 250 == 0) cat("Protein", i, "of", length(files), "\n")

  dt <- fread(f)
  dt <- dt[complete.cases(A1FREQ, BETA, SE) & A1FREQ > 0]
  prot <- if (length(unique(dt$PROT)) == 1) unique(dt$PROT) else NA_character_

  dt[, gene := sub("\\.M1\\.0\\.001$", "", ID)]
  dt <- merge(dt, mu, by = "gene")                  # genes with a gnomAD mutation rate

  if (nrow(dt) < 5) {
    return(data.table(Pheno = prot, version = c("original_mu_genes", "corrected", "corrected_nocis"),
                      Alpha = NA_real_, sigG = NA_real_, pval_alpha = NA_real_, n_genes = nrow(dt),
                      cor_logAF_logmu = NA_real_))
  }

  r_af <- cor(log(dt$A1FREQ), log(dt$lof_mu))       
  dt[, q_corr := size_corrected_af(A1FREQ, lof_mu)]

  v1 <- fit_alpha(dt$BETA, dt$SE, dt$A1FREQ)
  v2 <- fit_alpha(dt$BETA, dt$SE, dt$q_corr)

  dn <- dt[gene != prot]
  dn[, q_corr := size_corrected_af(A1FREQ, lof_mu)]
  v3 <- fit_alpha(dn$BETA, dn$SE, dn$q_corr)

  rbindlist(lapply(list(original_mu_genes = v1, corrected = v2, corrected_nocis = v3), as.data.table),
            idcol = "version")[, `:=`(Pheno = prot, cor_logAF_logmu = r_af)]
}), fill = TRUE)

setcolorder(res_all, c("Pheno", "version"))
fwrite(res_all, file.path(out_dir, "burden_alpha_gene_size_corrected.tsv"), sep = "\t")
cat("Done:", uniqueN(res_all$Pheno), "proteins. Saved to", out_dir, "\n")
