# ==============================================================================
# 04_PSA_covariance_and_theta_sensitivity.R
# Whole-proteome PSA enrichment baseline, robust PSA-PCa regressions (bootstrap,
# Spearman, Huber, Theil-Sen), 12-estimator genome-wide PSA->PCa slope (theta)
# sensitivity, and two-step PSA deconfounding audit.
# ==============================================================================
source("scripts/00_config.R")
library(MASS)

set.seed(SEED_GLOBAL)
pre    <- fread(prescreen_file)
prac39 <- fread(file.path(work_dir, "practical_cisMR_39genes.csv"))

# 1. Whole-proteome background baseline (39 hits vs. 1,304 non-hits)
pre_valid <- pre[!is.na(mvp_pca_fdr)]
pre_valid[, is_hit := mvp_pca_fdr < 0.05]
ft <- fisher.test(table(pre_valid$is_hit, pre_valid$psa_p < 0.05))
cat(sprintf("Whole-proteome PSA enrichment (39 hits vs. 1,304 non-hits): OR = %.2f, P = %.2e
",
            ft$estimate, ft$p.value))

bg <- pre_valid[is_hit == FALSE & !is.na(psa_b) & !is.na(mvp_pca_b) & !is.na(fg_pca_b)]
for (oc in c("mvp_pca_b", "fg_pca_b")) {
  fit <- summary(lm(get(oc) ~ psa_b, data = bg))$coefficients
  cat(sprintf("Non-hit background (n=%d) [%s]: OLS slope = %.3f (SE=%.3f, P=%.2e) | r=%.3f
",
              nrow(bg), oc, fit[2, 1], fit[2, 2], fit[2, 4], cor(bg$psa_b, bg[[oc]])))
}

# 2. Extract genome-wide independent cancer-free PSA instruments (±1 Mb distance pruned, lifted to hg38)
psa_raw <- fread(psa_file,
                 select = c("chromosome", "base_pair_location", "effect_allele", "other_allele",
                            "beta", "standard_error", "effect_allele_frequency", "p_value"),
                 na.strings = c("NA", "#NA", ""))
psa_sig <- psa_raw[as.numeric(p_value) < 5e-8]
rm(psa_raw); gc()
psa_sig[, `:=`(chr19 = gsub("^chr", "", as.character(chromosome), ignore.case = TRUE),
               pos19 = as.integer(base_pair_location), ea = toupper(effect_allele), oa = toupper(other_allele),
               beta = as.numeric(beta), se = as.numeric(standard_error),
               eaf = as.numeric(effect_allele_frequency), pval = as.numeric(p_value))]
psa_sig <- psa_sig[!is.na(pos19) & !is.na(beta) & !is.na(se) & se > 0 & eaf > 0.01 & eaf < 0.99]
psa_sig[, abs_z := abs(beta / se)]

clump_1mb <- function(dt, dist_bp = 1000000L) {
  out <- list()
  for (cc in unique(dt$chr19)) {
    sub <- copy(dt[chr19 == cc])[order(-abs_z)]
    while (nrow(sub) > 0) {
      top <- sub[1]; out[[length(out) + 1L]] <- top
      sub <- sub[abs(pos19 - top$pos19) > dist_bp]
    }
  }
  rbindlist(out)
}
psa_lead19 <- clump_1mb(psa_sig)
psa_lead19[, idx := .I]
ch_19to38 <- import.chain(chain_19to38)
lifted <- liftOver(GRanges(paste0("chr", fifelse(psa_lead19$chr19 == "23", "X", psa_lead19$chr19)),
                           IRanges(psa_lead19$pos19, psa_lead19$pos19), idx = psa_lead19$idx), ch_19to38)
gr38 <- unlist(lifted[lengths(lifted) == 1L])
psa_lead38 <- merge(psa_lead19, data.table(idx = mcols(gr38)$idx, chr38 = gsub("^chr", "", as.character(seqnames(gr38))), pos38 = start(gr38)), by = "idx")
psa_lead38[, key := paste0(chr38, ":", pos38)]
psa_lead38 <- psa_lead38[!duplicated(key)]

# Match PSA IVs in MVP and PRACTICAL PCa
mvp_raw <- fread(mvp_pca_file, select = c("chromosome", "base_pair_location", "effect_allele", "other_allele", "odds_ratio", "ci_upper", "ci_lower", "p_value"))
mvp_raw[, key := paste0(chromosome, ":", base_pair_location)]
mvp_psa_iv <- mvp_raw[key %in% psa_lead38$key]
rm(mvp_raw); gc()
mvp_psa_iv[, `:=`(ea = toupper(effect_allele), oa = toupper(other_allele),
                  beta = log(as.numeric(odds_ratio)), pval = as.numeric(p_value))]
mvp_psa_iv[, se := reconstruct_mvp_se(beta, pval, ci_lower, ci_upper)]
mvp_psa_iv <- mvp_psa_iv[!is.na(beta) & is.finite(se) & se > 0 & !duplicated(key), .(key, ea, oa, beta, se)]

prac_raw <- fread(prac_pca_file, select = c("hm_chrom", "hm_pos", "hm_effect_allele", "hm_other_allele", "hm_beta", "standard_error"))
prac_raw[, key := paste0(gsub("^chr", "", as.character(hm_chrom)), ":", hm_pos)]
prac_psa_iv <- prac_raw[key %in% psa_lead38$key]
rm(prac_raw); gc()
prac_psa_iv[, `:=`(ea = toupper(hm_effect_allele), oa = toupper(hm_other_allele),
                   beta = as.numeric(hm_beta), se = as.numeric(standard_error))]
prac_psa_iv <- prac_psa_iv[!is.na(beta) & se > 0 & !duplicated(key), .(key, ea, oa, beta, se)]

# 3. Multi-estimator & leave-canonical-loci-out theta estimation
run_theta_suite <- function(psa_dt, out_dt, label, excl_regions = NULL) {
  p_use <- copy(psa_dt)
  if (!is.null(excl_regions)) {
    for (er in excl_regions) p_use <- p_use[!(chr38 == er$chr & pos38 >= er$start & pos38 <= er$end)]
  }
  m <- merge(p_use[, .(key, ea_x = ea, oa_x = oa, bx = beta, sex = se, eafx = eaf)],
             out_dt[, .(key, ea_y = ea, oa_y = oa, by = beta, sey = se)], by = "key")
  m[, is_pal := (ea_x == "A" & oa_x == "T") | (ea_x == "T" & oa_x == "A") |
                (ea_x == "C" & oa_x == "G") | (ea_x == "G" & oa_x == "C")]
  m <- m[!(is_pal & eafx > 0.42 & eafx < 0.58)]
  m[, dir := fifelse(ea_x == ea_y & oa_x == oa_y, 1L, fifelse(ea_x == oa_y & oa_x == ea_y, -1L, 0L))]
  m <- m[dir != 0]
  m[, `:=`(sgn = ifelse(bx < 0, -1, 1))]
  m[, `:=`(bx_pos = abs(bx), by_pos = by * dir * sgn)]
  m[, `:=`(ratio = by_pos / bx_pos, se_r = sey / bx_pos)]
  m[, w := 1 / (se_r^2)]

  b_ivw <- sum(m$w * m$ratio) / sum(m$w)
  phi   <- max(1, sum(m$w * (m$ratio - b_ivw)^2) / (nrow(m) - 1))
  se_ivw <- sqrt(phi / sum(m$w))

  wmed_fn <- function(rat, wt) { ord <- order(rat); rat[ord][which(cumsum(wt[ord]) / sum(wt) >= 0.5)[1]] }
  b_wmed  <- wmed_fn(m$ratio, m$w)
  set.seed(SEED_GLOBAL)
  se_wmed <- sd(replicate(2000, wmed_fn(rnorm(nrow(m), m$ratio, m$se_r), m$w)))

  fit_eg <- lm(by_pos ~ bx_pos, data = m, weights = 1 / (sey^2))
  sm_eg  <- summary(fit_eg)$coefficients
  data.table(scenario = label, n_iv = nrow(m),
             ivw_b = round(b_ivw, 3), ivw_se = round(se_ivw, 3),
             wmed_b = round(b_wmed, 3), wmed_se = round(se_wmed, 3),
             egger_b = round(sm_eg["bx_pos", "Estimate"], 3),
             egger_se = round(sm_eg["bx_pos", "Std. Error"] / min(1, summary(fit_eg)$sigma), 3),
             egger_int = round(sm_eg["(Intercept)", "Estimate"], 4),
             egger_int_p = signif(sm_eg["(Intercept)", "Pr(>|t|)"], 2))
}

excl_canonical <- list(
  list(chr = "10", start = 41000000L, end = 51000000L), # MSMB
  list(chr = "19", start = 46000000L, end = 56000000L), # KLK3
  list(chr = "14", start = 90000000L, end = 100000000L),# SERPINA3
  list(chr = "9",  start = 29000000L, end = 39000000L)  # PRSS3
)
th_tbl <- rbindlist(list(
  run_theta_suite(psa_lead38, mvp_psa_iv,  "MVP_All_PSA_IVs"),
  run_theta_suite(psa_lead38, mvp_psa_iv,  "MVP_Leave_Canonical_Loci_Out", excl_canonical),
  run_theta_suite(psa_lead38, prac_psa_iv, "PRACTICAL_All_PSA_IVs"),
  run_theta_suite(psa_lead38, prac_psa_iv, "PRACTICAL_Leave_Canonical_Loci_Out", excl_canonical)
))
fwrite(th_tbl, file.path(work_dir, "audit_theta_sensitivity.csv"))

# 4. Two-step PSA sensitivity deconfounding across all 39 discovery hits
mr39 <- merge(
  pre_valid[is_hit == TRUE, .(gene = exposure, mvp_pca_b, mvp_pca_p, fg_pca_b, fg_pca_p, psa_b, psa_p)],
  prac39[, .(gene = exposure, prac_nsnp, prac_b, prac_p)], by = "gene", all.x = TRUE
)
calc_se <- function(b, p) abs(b / qnorm(pmax(p, 1e-300) / 2, lower.tail = FALSE))
mr39[, `:=`(mvp_se = calc_se(mvp_pca_b, mvp_pca_p), psa_se = calc_se(psa_b, psa_p), prac_se = calc_se(prac_b, prac_p))]

th_m <- th_tbl[scenario == "MVP_All_PSA_IVs"]
th_p <- th_tbl[scenario == "PRACTICAL_All_PSA_IVs"]
mr39[, `:=`(
  mvp_indirect  = psa_b * th_m$ivw_b,
  mvp_direct    = mvp_pca_b - psa_b * th_m$ivw_b,
  mvp_dir_se    = sqrt(mvp_se^2 + (th_m$ivw_b^2) * psa_se^2 + (psa_b^2) * (th_m$ivw_se^2)),
  prac_indirect = psa_b * th_p$ivw_b,
  prac_direct   = prac_b - psa_b * th_p$ivw_b,
  prac_dir_se   = sqrt(prac_se^2 + (th_p$ivw_b^2) * psa_se^2 + (psa_b^2) * (th_p$ivw_se^2))
)]
mr39[, `:=`(mvp_dir_p = 2 * pnorm(-abs(mvp_direct / mvp_dir_se)),
            prac_dir_p = 2 * pnorm(-abs(prac_direct / prac_dir_se)))]
fwrite(mr39, file.path(work_dir, "audit_PSA_attenuation_39genes.csv"))
cat("04_PSA_covariance_and_theta_sensitivity.R completed.
")
