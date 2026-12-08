library(data.table)
library(arrow)

prs_dir   <- "/data/FAC/FBM/DBC/zkutalik/default_sensitive/mzanoaga/pqtl_g/02_PRS_calculation/data/each_prot_to_use_for_regression_after_bgen_v3"
ss_dir    <- "/data/FAC/FBM/DBC/zkutalik/default_sensitive/_avdg/2025_02_11_ukb_ppp_non_normalized/harmonized"
var_file  <- "/data/FAC/FBM/DBC/zkutalik/default_sensitive/sumstat/GWAS/neale/variants.tsv.gz"
out_dir   <- "/data/FAC/FBM/DBC/zkutalik/default_sensitive/mzanoaga/selection_proteins/02_ldpred2/proteins/data/sens_step4"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)


# ---- 1. Independent cis-pQTLs per protein  ----

prs_files <- list.files(prs_dir, pattern = "^prot_", full.names = TRUE)
cat("PRS files:", length(prs_files), "\n")

cis <- rbindlist(lapply(prs_files, function(f) {
  snps <- setdiff(names(fread(f, nrows = 0)), c("V1", "PRS", "n_snps"))
  key  <- sub("^prot_", "", basename(f))                
  data.table(prs_key = key,
             UniProt = sub("_.*$", "", key),
             panel   = sub("^[^_]*_", "", key),
             rsid    = snps)
}))
cat("Independent cis-pQTLs:", nrow(cis), "in", uniqueN(cis$prs_key), "proteins\n")

var <- fread(var_file)
cat("\nColumns in the variant file:\n"); print(names(var))
stopifnot(all(c("rsid", "chr", "pos") %in% names(var)))
keep_cols <- intersect(c("rsid", "chr", "pos", "consequence", "consequence_category"), names(var))
var <- unique(var[rsid %in% cis$rsid, ..keep_cols], by = "rsid")
var[, chr := as.character(chr)]
cis <- merge(cis, var, by = "rsid")
cat("cis-pQTLs with a position:", nrow(cis), "\n")

# ---- 3. Summary statistics for each protein ----

ss_files <- list.files(ss_dir, pattern = "\\.parq$")
ss_key <- sapply(strsplit(sub("\\.parq$", "", ss_files), ":"), function(x) paste0(x[2], "_", x[length(x)]))
ss_map <- data.table(prs_key = ss_key, ss_file = ss_files, gene = sub(":.*$", "", ss_files))

cis <- merge(cis, ss_map, by = "prs_key")
cat("cis-pQTLs matched to a summary-statistics file:", nrow(cis), "in", uniqueN(cis$prs_key), "proteins\n")

ex <- as.data.frame(read_parquet(file.path(ss_dir, cis$ss_file[1])))
cat("\nColumns in the summary statistics:\n"); print(names(ex)); print(head(ex, 2))
need <- c("chromosome", "base_pair_location", "effect_allele", "other_allele",
          "beta", "standard_error", "effect_allele_frequency")
if (!all(need %in% names(ex))) {
  stop("Summary-statistics columns differ from the expected names: ",
       paste(setdiff(need, names(ex)), collapse = ", "),
       ". Edit 'need' and the column names below to match the printed names.")
}
p_col <- intersect(c("p_value", "neg_log_10_p_value", "LOG10P"), names(ex))[1]

n_chunks <- 20
chunk    <- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID", "1"))
keys     <- sort(unique(cis$prs_key))
keys     <- keys[ceiling(seq_along(keys) * n_chunks / length(keys)) == chunk]
cis      <- cis[prs_key %in% keys]
cat("Chunk", chunk, "of", n_chunks, ":", length(keys), "proteins\n")

prot_list <- split(cis, by = "prs_key")
n_prot <- length(prot_list)
t0 <- Sys.time()

res <- rbindlist(lapply(seq_len(n_prot), function(i) {
  x <- prot_list[[i]]
  if (i %% 10 == 0) cat("protein", i, "/", n_prot, "-",
                        round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")

  ss <- as.data.table(read_parquet(file.path(ss_dir, x$ss_file[1]), col_select = tidyselect::all_of(c(need, p_col))))
  ss <- ss[base_pair_location %in% x$pos]
  ss[, chromosome := as.character(chromosome)]
  x <- copy(x)
  setnames(x, "rsid", "cis_rsid")
  m <- merge(x, ss, by.x = c("chr", "pos"), by.y = c("chromosome", "base_pair_location"))
  setnames(m, "cis_rsid", "rsid")
  if (!nrow(m)) return(NULL)
  m[, .(protein = gene, prs_key, rsid, chr, pos,
        consequence = if ("consequence" %in% names(m)) consequence else NA_character_,
        effect_allele, other_allele,
        eaf = effect_allele_frequency, beta, se = standard_error,
        p_raw = get(p_col))]
}), fill = TRUE)

res[, p := if (p_col == "p_value") p_raw else 10^(-p_raw)]

res[, maf := pmin(eaf, 1 - eaf)]
res[, beta_minor := fifelse(eaf > 0.5, -beta, beta)]
res <- unique(res, by = c("prs_key", "rsid"))

cat("\ncis-pQTLs with summary statistics:", nrow(res), "in", uniqueN(res$prs_key), "proteins\n")
cat("Minor allele increases the protein:", round(100 * mean(res$beta_minor > 0), 1), "%\n")
print(summary(res$maf))

part_dir <- file.path(out_dir, "parts")
dir.create(part_dir, showWarnings = FALSE)
fwrite(res, file.path(part_dir, sprintf("chunk_%02d.tsv", chunk)), sep = "\t")
cat("Saved chunk", chunk, "to", part_dir, "\n")

# ---- Combine the chunks: runs in the job that finishes last ----
parts <- list.files(part_dir, pattern = "^chunk_\\d+\\.tsv$", full.names = TRUE)
if (length(parts) == n_chunks) {
  fwrite(rbindlist(lapply(parts, fread)), file.path(out_dir, "cis_pqtl_minor_allele_effects.tsv"), sep = "\t")
  cat("All", n_chunks, "chunks combined into", file.path(out_dir, "cis_pqtl_minor_allele_effects.tsv"), "\n")
}
