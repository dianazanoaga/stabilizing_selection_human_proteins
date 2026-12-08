library(data.table)

data_dir <- "/data/FAC/FBM/DBC/zkutalik/default_sensitive/mzanoaga/selection_proteins/00_file_preparation/data"
out_dir  <- "/data/FAC/FBM/DBC/zkutalik/default_sensitive/mzanoaga/selection_proteins/01_quadratic_regression/data/sens_step1"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Covariate-adjusted traits ----

cov_pheno <- as.data.frame(fread(file.path(data_dir, "cov_pheno_filter.csv")))

traits_48 <- c(
  "albumin", "ALP", "ALT", "AST", "bilirubin", "GGT", "total_protein",
  "ApoA", "ApoB", "cholesterol", "HDL", "LDL", "TG", "LPA",
  "glucose", "HbA1c", "Cr", "cystatinC", "urea", "urate",
  "systolic_BP", "diastolic_BP", "heart_rate",
  "BMI", "BMR", "body_fat_mass", "height", "weight", "waist_circumference", "hip_circumference",
  "Ca", "phosphate", "vitamin_D", "IGF1", "SHBG", "CRP",
  "RBC_count", "WBC_count", "platelet_count", "lymphocyte_count", "monocyte_count",
  "neutrophil_count", "reticulocyte_count", "MCH",
  "FVC", "grip_strength_right", "fluid_intelligence", "neuroticism"
)
traits <- cov_pheno[, traits_48]

# ---- 2. Correlation pruning (|rho| > 0.4) ----

cm  <- cor(traits, use = "pairwise.complete.obs", method = "spearman")
tri <- cm
tri[lower.tri(tri, diag = TRUE)] <- NA
drop <- unique(colnames(tri)[which(abs(tri) > 0.4, arr.ind = TRUE)[, "col"]])
traits_25 <- traits[, !(colnames(traits) %in% drop)]
cat("Traits in the score:", ncol(traits_25), "\n")

# ---- 3. Standardised traits ----

z <- scale(traits_25)
colnames(z) <- paste0("trait_", colnames(traits_25))  

score <- rowMeans(z^2, na.rm = TRUE)
score[is.nan(score)] <- NA

d_score <- data.frame(eid = cov_pheno$eid, score = score, z)

# ---- 4. Proteins ----

prot <- as.data.frame(fread(file.path(data_dir, "prot_file_for_regression_filtered_Sample")))
prot <- prot[, 1:2924]                         # eid + 2923 proteins
prot[prot == ""] <- NA
prot[, -1] <- suppressWarnings(lapply(prot[, -1], as.numeric))

prot_names  <- names(prot)[-1]
trait_names <- colnames(z)

d <- merge(d_score, prot, by = "eid")
cat("Participants with proteins and score:", nrow(d), "\n")
stopifnot(all(trait_names %in% names(d)), all(prot_names %in% names(d)))

Z        <- as.matrix(d[, trait_names])
Zobs     <- !is.na(Z)
y_orig   <- as.numeric(scale(-d$score))   
sd_score <- sd(d$score, na.rm = TRUE)     


# ---- 5. Per protein: remove linear effect from each trait, rebuild score, refit ----

res <- rbindlist(lapply(seq_along(prot_names), function(i) {
  g <- prot_names[i]
  if (i %% 250 == 0) cat("Protein", i, "of", length(prot_names), "\n")

  p    <- as.numeric(scale(d[[g]]))
  keep <- !is.na(p)

  # per-trait OLS z_j ~ b0_j + b1_j * p
  M   <- Zobs & keep             
  Z0  <- Z; Z0[!M] <- 0       # missing values to 0 - they add 0 to sum 
  P0  <- ifelse(keep, p, 0)   
  n_j <- colSums(M)           # number of people
  sp  <- colSums(M * P0)      # sum protein value
  spp <- colSums(M * P0^2)    # sum squared protein value
  sz  <- colSums(Z0)          # sum trait values
  spz <- colSums(Z0 * P0)     # sum protein per trait
  b1  <- (spz - sp * sz / n_j) / (spp - sp^2 / n_j)
  b0  <- (sz - b1 * sp) / n_j

  # residual traits z~_j = z_j - (b0_j + b1_j * p)
  R <- Z - (matrix(b0, nrow(Z), ncol(Z), byrow = TRUE) + outer(p, b1))

  score_res <- rowMeans(R^2, na.rm = TRUE)
  score_res[is.nan(score_res)] <- NA
  y_res <- as.numeric(-score_res / sd_score)

  # same rows for both fits
  ok <- keep & !is.na(y_res) & !is.na(y_orig)
  cf_o <- summary(lm(y_orig[ok] ~ p[ok] + I(p[ok]^2)))$coefficients
  cf_r <- summary(lm(y_res[ok]  ~ p[ok] + I(p[ok]^2)))$coefficients

  data.table(
    Gene      = g,
    a1_orig   = cf_o[2, 1], p_a1_orig = cf_o[2, 4],
    a2_orig   = cf_o[3, 1], se_a2_orig = cf_o[3, 2], p_a2_orig = cf_o[3, 4],
    a1_res    = cf_r[2, 1], p_a1_res  = cf_r[2, 4],
    a2_res    = cf_r[3, 1], se_a2_res = cf_r[3, 2], p_a2_res  = cf_r[3, 4],
    mean_b1sq = mean(b1^2),
    max_abs_b = max(abs(b1)),
    n         = sum(ok)
  )
}))

fwrite(res, file.path(out_dir, "health_score_linear_removed.tsv"), sep = "\t")
cat("Done:", nrow(res), "proteins. Saved to", out_dir, "\n")
