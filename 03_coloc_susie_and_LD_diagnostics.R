# ==============================================================================
# 03_coloc_susie_and_LD_diagnostics.R
# Multi-signal fine-mapping colocalization (coloc.susie) across 12 high-PP.H3
# loci using 503 unrelated 1000G EUR WGS genotypes, plus estimate_s_rss /
# kriging_rss LD-consistency diagnostics and MSMB secondary-signal r^2 check.
# ==============================================================================
source("scripts/00_config.R")
library(coloc)
library(susieR)

susie12 <- c("ACAT2", "ARL3", "AS3MT", "CHMP2B", "CREB3L4", "HEXIM2",
             "MCL1", "MDH1", "MSMB", "NT5C2", "PPA2", "SPINT2")

iv12 <- fread(pqtl_iv_file)[exposure %in% susie12]
gene_coords <- unique(
  iv12[, .(gene = exposure,
           chr  = gsub("^chr", "", as.character(Chr.gene), ignore.case = TRUE),
           start = pmax(1L, as.integer(Gene.start) - 250000L),
           end   = as.integer(Gene.end) + 250000L)]
)[, .(start = min(start), end = max(end)), by = .(gene, chr)]
gene_coords[, chr_ucsc := paste0("chr", fifelse(chr == "23", "X", chr))]

p_files   <- list.files(pqtl_dir, pattern = "\.txt\.gz$", full.names = TRUE)
file_meta <- merge(
  data.table(filepath = p_files, seqid = sub("^([0-9]+_[0-9]+)_.*", "\1", basename(p_files)),
             gene = sapply(strsplit(basename(p_files), "_"), `[`, 3)),
  gene_coords, by = "gene"
)
out_cis <- load_cis_outcomes(gene_coords)

# Note: .traw files in ld_dir are extracted via PLINK 2.0 from 1000G Phase 3 expanded GRCh38
# (unrelated EUR: SuperPop == "EUR", PAT == 0, MAT == 0; N = 503; --maf 0.01 --geno 0.05 --snps-only just-acgt --export Av)
build_ld_matrix <- function(traw_path, keys_keep) {
  tr <- fread(traw_path)
  tr[, snp_key := paste0(gsub("^chr", "", as.character(CHR)), ":", POS)]
  tr <- tr[!duplicated(snp_key) & snp_key %in% keys_keep]
  gc_tr <- setdiff(names(tr), c("CHR", "SNP", "(C)M", "POS", "COUNTED", "ALT", "snp_key"))
  G <- as.matrix(tr[, ..gc_tr]); storage.mode(G) <- "numeric"
  for (ri in seq_len(nrow(G))) { na_m <- is.na(G[ri,]); if (any(na_m)) G[ri, na_m] <- mean(G[ri, !na_m]) }
  keep <- apply(G, 1, sd) > 1e-8
  tr <- tr[keep]; G <- G[keep, , drop = FALSE]
  R  <- cor(t(G)); rownames(R) <- colnames(R) <- tr$snp_key
  list(R = R, alleles = tr[, .(key = snp_key, ref_c = toupper(COUNTED), ref_a = toupper(ALT))])
}

run_susie_pair <- function(p_dt, o_dt, traw_path, N_o, s_o) {
  m <- merge(p_dt, o_dt, by = "key", suffixes = c("_p", "_o"))
  if (nrow(m) < 30) return(NULL)
  ld_obj <- build_ld_matrix(traw_path, m$key)
  m <- merge(m, ld_obj$alleles, by = "key")
  m[, dir_p := fifelse(ea_p == ref_c & oa_p == ref_a, 1L, fifelse(ea_p == ref_a & oa_p == ref_c, -1L, 0L))]
  m[, dir_o := fifelse(ea_o == ref_c & oa_o == ref_a, 1L, fifelse(ea_o == ref_a & oa_o == ref_c, -1L, 0L))]
  m <- m[dir_p != 0 & dir_o != 0]
  if (nrow(m) < 30) return(NULL)
  setorder(m, pos_p)
  R <- ld_obj$R[m$key, m$key]

  d1 <- list(snp = m$key, position = m$pos_p, beta = m$beta_p * m$dir_p, varbeta = m$se_p^2,
             MAF = m$maf_p, N = median(m$N, na.rm = TRUE), sdY = 1, type = "quant", LD = R)
  d2 <- list(snp = m$key, position = m$pos_p, beta = m$beta_o * m$dir_o, varbeta = m$se_o^2,
             MAF = m$maf_o, N = N_o, s = s_o, type = "cc", LD = R)

  s1 <- tryCatch(runsusie(d1, L = 5, max_iter = 200, coverage = 0.95, min_abs_corr = 0.5), error = function(e) NULL)
  s2 <- tryCatch(runsusie(d2, L = 5, max_iter = 200, coverage = 0.95, min_abs_corr = 0.5), error = function(e) NULL)
  if (is.null(s1) || is.null(s2) || length(s1$sets$cs) == 0 || length(s2$sets$cs) == 0) return(NULL)
  res <- tryCatch(coloc.susie(s1, s2)$summary, error = function(e) NULL)
  if (is.null(res) || nrow(res) == 0) return(NULL)
  dt_out <- as.data.table(res)
  dt_out[, `:=`(n_cs_p = length(s1$sets$cs), n_cs_o = length(s2$sets$cs))]
  dt_out
}

out_specs <- list(
  mvp_pca  = list(N = 411042, s = 42997 / 411042),
  fg_pca   = list(N = 174928, s = 21482 / 174928),
  prac_pca = list(N = 140254, s = 79148 / 140254)
)

susie_res <- list()
for (i in seq_len(nrow(file_meta))) {
  row <- file_meta[i]
  traw_f <- file.path(ld_dir, sprintf("%s_%s.traw", row$gene, row$seqid))
  if (!file.exists(traw_f)) next
  p_dt <- fread(cmd = sprintf("gzcat '%s' | awk -F'\t' 'NR==1 || ($1=="%s" && $2>=%d && $2<=%d)'",
                              row$filepath, row$chr_ucsc, row$start, row$end), na.strings = c("NA", ""))
  p_dt[, `:=`(chr = gsub("^chr", "", as.character(Chrom), ignore.case = TRUE),
              pos = as.integer(Pos), ea = toupper(effectAllele), oa = toupper(otherAllele),
              beta = as.numeric(Beta), se = as.numeric(SE), maf = as.numeric(ImpMAF), N = as.numeric(N))]
  p_dt <- p_dt[!is.na(beta) & !is.na(se) & se > 0 & maf >= 0.01]
  p_dt[, key := paste0(chr, ":", pos)]
  p_dt <- p_dt[!duplicated(key), .(key, pos, rsids, ea, oa, beta, se, maf, N)]

  for (onm in names(out_specs)) {
    o_sub <- out_cis[[onm]][chr == row$chr & pos >= row$start & pos <= row$end & maf >= 0.01]
    res <- run_susie_pair(p_dt, o_sub, traw_f, out_specs[[onm]]$N, out_specs[[onm]]$s)
    if (!is.null(res)) {
      res[, `:=`(gene = row$gene, seqid = row$seqid, outcome = onm)]
      susie_res[[length(susie_res) + 1L]] <- res
    }
  }
}
if (length(susie_res) > 0) {
  fwrite(rbindlist(susie_res, fill = TRUE), file.path(work_dir, "coloc_susie_12genes_all3cohorts.csv"))
}

# SuSiE-RSS LD-consistency diagnostics (estimate_s_rss & kriging_rss) for MSMB and CREB3L4
for (chk in list(
  list(g = "MSMB",    traw = "MSMB_10620_21.traw",   chr = "10", w1 = 45796326L, w2 = 46296326L),
  list(g = "CREB3L4", traw = "CREB3L4_11308_8.traw", chr = "1",  w1 = 153717534L, w2 = 154224361L)
)) {
  tf <- file.path(ld_dir, chk$traw)
  if (!file.exists(tf)) next
  o <- out_cis$mvp_pca[chr == chk$chr & pos >= chk$w1 & pos <= chk$w2 & maf >= 0.01]
  ld_obj <- build_ld_matrix(tf, o$key)
  m <- merge(o, ld_obj$alleles, by = "key")
  m[, dir := fifelse(ea == ref_c & oa == ref_a, 1L, fifelse(ea == ref_a & oa == ref_c, -1L, 0L))]
  m <- m[dir != 0]; setorder(m, pos)
  R <- ld_obj$R[m$key, m$key]; z <- (m$beta * m$dir) / m$se
  lam <- susieR::estimate_s_rss(z, R, n = 411042)
  kr  <- susieR::kriging_rss(z, R, n = 411042)
  n_flag <- sum(kr$plot$data$logLR > 2 & abs(kr$plot$data$z) > 2, na.rm = TRUE)
  cat(sprintf("%s MVP SuSiE-RSS LD check: lambda = %.4f | kriging_rss flagged SNPs = %d
", chk$g, lam, n_flag))
}
cat("03_coloc_susie_and_LD_diagnostics.R completed.
")
