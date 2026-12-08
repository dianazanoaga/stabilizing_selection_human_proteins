library(data.table)
library(readxl)
library(writexl)

data_dir <- "/data/FAC/FBM/DBC/zkutalik/default_sensitive/mzanoaga/selection_proteins/00_file_preparation/data"
out_dir  <- "/data/FAC/FBM/DBC/zkutalik/default_sensitive/mzanoaga/selection_proteins/01_quadratic_regression/data/sens_step2"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- 1. Proteins ----

prot <- as.data.frame(fread(file.path(data_dir, "prot_file_for_regression_filtered_Sample")))
prot <- prot[, 1:2924]                         # eid + 2923 proteins
prot[prot == ""] <- NA
prot[, -1] <- suppressWarnings(lapply(prot[, -1], as.numeric))
prot_names <- names(prot)[-1]


# ---- 2. Covariates  ----

all_cov <- as.data.frame(fread(file.path(data_dir, "df_all_pheno_cov_filter_removed_and_add")))
all_cov <- all_cov[, -1]
covs <- all_cov[, 1:45]                        # eid, age, age2, sex, batch, PC1-40
cov_names <- names(covs)[-1]

batch_col <- grep("batch", cov_names, value = TRUE, ignore.case = TRUE)
cat("Batch column(s):", batch_col, "\n")
for (bc in batch_col) covs[[bc]] <- factor(covs[[bc]])
str(covs[, 1:6])

# parental longevity
load(file.path(data_dir, "longevity.RData"))                     # df_both
longevity <- data.frame(eid = df_both[[1]], fitness = df_both[[14]])

# health score
df_z2 <- as.data.frame(read_excel(file.path(data_dir, "df_composite_regression_and_correlation_zscore.xlsx")))
health <- data.frame(eid = df_z2[[1]], fitness = -df_z2[[46]])

# number of children
load(file.path(data_dir, "pheno_n.children_M_and_F.RData"))    
nch <- merge(data_n_child_fathered[, c(1, 6)], data_n_live_births_fem[, c(1, 6)], by = "eid")
nch$fitness <- rowSums(nch[, 2:3], na.rm = TRUE)
nch <- nch[nch$fitness < 10, c("eid", "fitness")]

# educational attainment 
load(file.path(data_dir, "pheno_education_att.RData"))           # data_qualif
ea <- data.frame(eid = data_qualif[[1]],
                 EA  = ifelse(is.na(data_qualif[[30]]), NA, as.numeric(data_qualif[[30]] > 19)))

proxies <- list(
  longevity        = list(data = longevity, extra = NULL),
  health_score     = list(data = health,    extra = NULL),
  n.children       = list(data = nch,       extra = NULL),
  n.children_edu   = list(data = nch,       extra = c("EA", "EA_sex"))
)

# ---- 4. Quadratic regression with covariates in the model ----

for (nm in names(proxies)) {
  cat("\n==== ", nm, " ====\n")

  d <- merge(proxies[[nm]]$data, covs, by = "eid")
  extra <- proxies[[nm]]$extra
  if (!is.null(extra)) {
    d <- merge(d, ea, by = "eid")
    d$EA_sex <- d$EA * as.numeric(as.character(d$sex))
  }
  d <- merge(d, prot, by = "eid")
  cat("Participants:", nrow(d), "\n")

  d$fitness <- as.numeric(scale(d$fitness))

  rhs_cov <- paste0("`", c(cov_names, extra), "`", collapse = " + ")
  form <- as.formula(paste("fitness ~ P + I(P^2) +", rhs_cov))

  res <- rbindlist(lapply(seq_along(prot_names), function(i) {
    g <- prot_names[i]
    if (i %% 250 == 0) cat("Protein", i, "of", length(prot_names), "\n")

    dd <- d[, c("fitness", cov_names, extra)]
    dd$P <- as.numeric(scale(d[[g]]))           

    cf <- summary(lm(form, data = dd))$coefficients

    data.table(
      Pheno = nm, Gene = g,
      Coefficients_intercept = cf["(Intercept)", 1], StdErrors_intercept = cf["(Intercept)", 2],
      TValues_intercept      = cf["(Intercept)", 3], PValues_intercept   = cf["(Intercept)", 4],
      Coefficients_lin  = cf["P", 1],      StdErrors_lin  = cf["P", 2],
      TValues_lin       = cf["P", 3],      PValues_lin    = cf["P", 4],
      Coefficients_quad = cf["I(P^2)", 1], StdErrors_quad = cf["I(P^2)", 2],
      TValues_quad      = cf["I(P^2)", 3], PValues_quad   = cf["I(P^2)", 4]
    )
  }))

  write_xlsx(res, file.path(out_dir, paste0("protein_regression_", nm, "_covariates_in_model.xlsx")))
  cat("Saved", nm, "\n")
}
