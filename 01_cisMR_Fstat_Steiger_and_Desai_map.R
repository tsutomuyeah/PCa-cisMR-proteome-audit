# ==============================================================================
# 01_cisMR_Fstat_Steiger_and_Desai_map.R
# External PRACTICAL cis-MR replication, instrument F-statistics, Steiger
# directionality tests, and cross-audit mapping of Desai et al. (2024).
# ==============================================================================
source("scripts/00_config.R")

# 1. Load discovery prescreen (1,343 tested proteins; 39 hits with FDR < 0.05)
pre   <- fread(prescreen_file)
sig39 <- unique(pre[mvp_pca_fdr < 0.05]$exposure)
iv    <- fread(pqtl_iv_file)

iv39 <- iv[exposure %in% sig39]
iv39[, `:=`(
  chr_clean = gsub("^chr", "", as.character(chr.exposure), ignore.case = TRUE),
  pos_int   = as.integer(pos.exposure),
  b_exp     = as.numeric(beta.exposure),
  se_exp    = as.numeric(se.exposure),
  p_exp     = as.numeric(pval.exposure),
  eaf_exp   = as.numeric(eaf.exposure),
  n_exp     = fifelse(is.na(samplesize.exposure) | samplesize.exposure <= 0, 35559, as.numeric(samplesize.exposure)),
  ea_exp    = toupper(effect_allele.exposure),
  oa_exp    = toupper(other_allele.exposure)
)]
iv39[, key := paste0(chr_clean, ":", pos_int)]
iv39[, `:=`(
  F_stat = (b_exp / se_exp)^2,
  R2_snp = ((b_exp / se_exp)^2) / (((b_exp / se_exp)^2) + n_exp - 2)
)]

# Build ±500 kb cis windows for all 39 discovery hits
gene_coords <- unique(
  iv39[, .(gene = exposure,
           chr  = gsub("^chr", "", as.character(Chr.gene), ignore.case = TRUE),
           start = pmax(1L, as.integer(Gene.start) - WIN_FLANK_COLOC),
           end   = as.integer(Gene.end) + WIN_FLANK_COLOC)]
)[, .(start = min(start), end = max(end)), by = .(gene, chr)]

out_cis <- load_cis_outcomes(gene_coords)

# 2. External PRACTICAL cis-MR (Wald ratio / fixed-effects IVW)
m_pr <- merge(
  iv39[, .(key, exposure, ea_exp, oa_exp, b_exp, eaf_exp)],
  out_cis$prac_pca[, .(key, ea, oa, beta, se)], by = "key", allow.cartesian = TRUE
)
m_pr[, is_pal := (ea_exp == "A" & oa_exp == "T") | (ea_exp == "T" & oa_exp == "A") |
                 (ea_exp == "C" & oa_exp == "G") | (ea_exp == "G" & oa_exp == "C")]
m_pr <- m_pr[!(is_pal & eaf_exp > 0.42 & eaf_exp < 0.58)]
m_pr[, dir := fifelse(ea_exp == ea & oa_exp == oa, 1L, fifelse(ea_exp == oa & oa_exp == ea, -1L, 0L))]
m_pr <- m_pr[dir != 0]
m_pr[, `:=`(b_iv = (beta * dir) / b_exp, se_iv = se / abs(b_exp))]
m_pr[, w := 1 / (se_iv^2)]

prac_mr <- m_pr[, .(
  prac_nsnp = .N,
  prac_b    = sum(w * b_iv) / sum(w),
  prac_se   = sqrt(1 / sum(w))
), by = exposure]
prac_mr[, prac_p := 2 * pnorm(-abs(prac_b / prac_se))]
fwrite(prac_mr, file.path(work_dir, "practical_cisMR_39genes.csv"))

# 3. Instrument F-statistics and Steiger directionality across 3 PCa cohorts
run_steiger <- function(iv_dt, out_dt, n_eff_out, tag) {
  m <- merge(iv_dt[, .(exposure, key, ea_exp, oa_exp, R2_snp, n_exp)],
             out_dt[, .(key, ea_o = ea, oa_o = oa, beta_o = beta, se_o = se)],
             by = "key", allow.cartesian = TRUE)
  m[, dir := fifelse(ea_exp == ea_o & oa_exp == oa_o, 1L, fifelse(ea_exp == oa_o & oa_exp == ea_o, -1L, 0L))]
  m <- m[dir != 0]
  m[, R2_out_snp := ((beta_o / se_o)^2) / (((beta_o / se_o)^2) + n_eff_out - 2)]
  res <- m[, .(n_iv = .N, r2_exp = sum(R2_snp, na.rm = TRUE), r2_out = sum(R2_out_snp, na.rm = TRUE),
               n_exp_m = median(n_exp, na.rm = TRUE)), by = exposure]
  res[, z_st := (atanh(sqrt(pmin(r2_exp, 0.9999))) - atanh(sqrt(pmin(r2_out, 0.9999)))) /
                sqrt(1 / (n_exp_m - 3) + 1 / (n_eff_out - 3))]
  res[, `:=`(dir_correct = r2_exp > r2_out, steiger_p = 2 * pnorm(-abs(z_st)))]
  setnames(res, c("n_iv", "r2_exp", "r2_out", "dir_correct", "steiger_p"),
           paste0(tag, "_", c("niv", "r2_exp", "r2_out", "steiger_pass", "steiger_p")))
  res[, c("exposure", paste0(tag, "_", c("niv", "r2_exp", "r2_out", "steiger_pass", "steiger_p"))), with = FALSE]
}

f_sum <- iv39[, .(n_iv = .N, min_F = round(min(F_stat), 1), median_F = round(median(F_stat), 1),
                  max_P = max(p_exp), total_R2_exp = round(sum(R2_snp), 4)), by = .(gene = exposure)]
neff_mvp  <- 4 / (1 / 42997 + 1 / 368045)
neff_prac <- 4 / (1 / 79148 + 1 / 61106)
neff_fg   <- 4 / (1 / 21482 + 1 / 153446)

f_steiger <- Reduce(function(x, y) merge(x, y, by.x = "gene", by.y = "exposure", all.x = TRUE), list(
  f_sum,
  run_steiger(iv39, out_cis$mvp_pca,  neff_mvp,  "mvp"),
  run_steiger(iv39, out_cis$prac_pca, neff_prac, "prac"),
  run_steiger(iv39, out_cis$fg_pca,   neff_fg,   "fg")
))
fwrite(f_steiger, file.path(work_dir, "audit_Fstat_Steiger_39genes.csv"))

# 4. Cross-audit mapping of Desai et al. (2024, eBioMedicine) 20 reported proteins
desai20 <- data.table(
  desai_symbol = c("MSMB", "PRSS3", "SERPINA3", "PPA2", "CREB3L4", "5NTC", "PLG",
                   "EHBP1", "TPM3", "MMP7", "POGLUT3", "TNFRSF10B", "SERPINA1",
                   "CREBL1", "IFNA14", "ISLR2", "PYY", "TNFRSF6B", "C4A", "C2"),
  hgnc_symbol  = c("MSMB", "PRSS3", "SERPINA3", "PPA2", "CREB3L4", "NT5C2", "PLG",
                   "EHBP1", "TPM3", "MMP7", "POGLUT3", "TNFRSF10B", "SERPINA1",
                   "ATF6B", "IFNA14", "ISLR2", "PYY", "TNFRSF6B", "C4A", "C2")
)
desai_map <- merge(desai20, pre[, .(hgnc_symbol = exposure, mvp_pca_b, mvp_pca_p, mvp_pca_fdr,
                                    fg_pca_b, fg_pca_p, psa_b, psa_p)], by = "hgnc_symbol", all.x = TRUE, sort = FALSE)
fwrite(desai_map, file.path(work_dir, "audit_Desai2024_20proteins_mapping.csv"))
cat("01_cisMR_Fstat_Steiger_and_Desai_map.R completed.
")
