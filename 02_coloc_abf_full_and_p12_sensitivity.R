# ==============================================================================
# 02_coloc_abf_full_and_p12_sensitivity.R
# Single-signal Bayesian colocalization (full PP.H0-H4 across 47 aptamers)
# and p12 prior sensitivity (1e-5, 5e-6, 1e-6).
# ==============================================================================
source("scripts/00_config.R")
library(coloc)

pre   <- fread(prescreen_file)
sig39 <- unique(pre[mvp_pca_fdr < 0.05]$exposure)
iv39  <- fread(pqtl_iv_file)[exposure %in% sig39]

gene_coords <- unique(
  iv39[, .(gene = exposure,
           chr  = gsub("^chr", "", as.character(Chr.gene), ignore.case = TRUE),
           start = pmax(1L, as.integer(Gene.start) - WIN_FLANK_COLOC),
           end   = as.integer(Gene.end) + WIN_FLANK_COLOC)]
)[, .(start = min(start), end = max(end)), by = .(gene, chr)]
gene_coords[, chr_ucsc := paste0("chr", fifelse(chr == "23", "X", chr))]

# Map all 47 SomaScan v4 aptamer files matching the 39 discovery proteins
p_files   <- list.files(pqtl_dir, pattern = "\.txt\.gz$", full.names = TRUE)
file_meta <- data.table(
  filepath = p_files,
  filename = basename(p_files),
  seqid    = sub("^([0-9]+_[0-9]+)_.*", "\1", basename(p_files)),
  gene     = sapply(strsplit(basename(p_files), "_"), `[`, 3)
)
file_meta <- merge(file_meta, gene_coords, by = "gene")
out_cis   <- load_cis_outcomes(gene_coords)

run_full_abf <- function(p_dt, o_dt, type2 = "cc", N2 = NA_real_, s2 = NA_real_, p12 = 1e-5) {
  m <- merge(p_dt, o_dt, by = "key", suffixes = c("_p", "_o"))
  if (nrow(m) < 20) return(NULL)
  m[, dir := fifelse(ea_p == ea_o & oa_p == oa_o, 1L, fifelse(ea_p == oa_o & oa_p == ea_o, -1L, 0L))]
  m <- m[dir != 0]
  if (nrow(m) < 20) return(NULL)
  d1 <- list(snp = m$key, position = m$pos_p, beta = m$beta_p, varbeta = m$se_p^2,
             MAF = m$maf_p, N = median(m$N, na.rm = TRUE), sdY = 1, type = "quant")
  d2 <- list(snp = m$key, position = m$pos_p, beta = m$beta_o * m$dir, varbeta = m$se_o^2,
             MAF = m$maf_o, type = type2)
  if (type2 == "quant") {
    d2$N <- if ("n" %in% names(o_dt)) median(m$n, na.rm = TRUE) else N2
  } else {
    d2$N <- N2; d2$s <- s2
  }
  s <- suppressWarnings(coloc.abf(d1, d2, p12 = p12))$summary
  data.table(nsnps = as.integer(s["nsnps"]),
             H0 = round(as.numeric(s["PP.H0.abf"]), 4),
             H1 = round(as.numeric(s["PP.H1.abf"]), 4),
             H2 = round(as.numeric(s["PP.H2.abf"]), 4),
             H3 = round(as.numeric(s["PP.H3.abf"]), 4),
             H4 = round(as.numeric(s["PP.H4.abf"]), 4))
}

specs <- list(
  mvp_500k  = list(nm = "mvp_pca",  win = 500000L, type = "cc",    N = 411042, s = 42997 / 411042),
  mvp_100k  = list(nm = "mvp_pca",  win = 100000L, type = "cc",    N = 411042, s = 42997 / 411042),
  prac_500k = list(nm = "prac_pca", win = 500000L, type = "cc",    N = 140254, s = 79148 / 140254),
  prac_100k = list(nm = "prac_pca", win = 100000L, type = "cc",    N = 140254, s = 79148 / 140254),
  fg_500k   = list(nm = "fg_pca",   win = 500000L, type = "cc",    N = 174928, s = 21482 / 174928),
  psa_500k  = list(nm = "psa",      win = 500000L, type = "quant", N = 392522, s = NA_real_)
)
if ("mvp_bph" %in% names(out_cis)) {
  specs$bph_500k <- list(nm = "mvp_bph", win = 500000L, type = "cc", N = 382363, s = 138928 / 382363)
}

full_list <- list()
p12_list  <- list()
focus_p12 <- c("PRSS3", "SERPINA3", "METAP1", "RALB", "CBR3", "ENTPD6", "DDX19B", "FGG", "HEXIM2", "PLXNB2")

for (i in seq_len(nrow(file_meta))) {
  row <- file_meta[i]
  cmd <- sprintf("gzcat '%s' | awk -F'\t' 'NR==1 || ($1=="%s" && $2>=%d && $2<=%d)'",
                 row$filepath, row$chr_ucsc, row$start, row$end)
  p_dt <- fread(cmd = cmd, na.strings = c("NA", ""))
  if (nrow(p_dt) < 20) next
  p_dt[, `:=`(chr = gsub("^chr", "", as.character(Chrom), ignore.case = TRUE),
              pos = as.integer(Pos), ea = toupper(effectAllele), oa = toupper(otherAllele),
              beta = as.numeric(Beta), se = as.numeric(SE), maf = as.numeric(ImpMAF), N = as.numeric(N))]
  p_dt <- p_dt[!is.na(beta) & !is.na(se) & se > 0 & !is.na(maf) & maf >= 0.005]
  p_dt[, key := paste0(chr, ":", pos)]
  p_dt <- p_dt[!duplicated(key) & !duplicated(key, fromLast = TRUE)]
  lead_pos <- p_dt[which.max(abs(beta / se))]$pos
  p_dt <- p_dt[, .(key, pos, ea, oa, beta, se, maf, N)]

  for (sp_nm in names(specs)) {
    sp    <- specs[[sp_nm]]
    o_sub <- out_cis[[sp$nm]][chr == row$chr & pos >= row$start & pos <= row$end]
    p_use <- if (sp$win == 100000L) p_dt[abs(pos - lead_pos) <= 100000L] else p_dt
    o_use <- if (sp$win == 100000L) o_sub[abs(pos - lead_pos) <= 100000L] else o_sub
    res   <- run_full_abf(p_use, o_use, type2 = sp$type, N2 = sp$N, s2 = sp$s, p12 = 1e-5)
    if (!is.null(res)) {
      res[, `:=`(gene = row$gene, seqid = row$seqid, analysis = sp_nm)]
      full_list[[length(full_list) + 1L]] <- res
    }
    if (row$gene %in% focus_p12 && sp_nm %in% c("mvp_100k", "prac_100k")) {
      r5 <- run_full_abf(p_use, o_use, type2 = sp$type, N2 = sp$N, s2 = sp$s, p12 = 5e-6)
      r6 <- run_full_abf(p_use, o_use, type2 = sp$type, N2 = sp$N, s2 = sp$s, p12 = 1e-6)
      if (!is.null(res) && !is.null(r5) && !is.null(r6)) {
        p12_list[[length(p12_list) + 1L]] <- data.table(
          gene = row$gene, seqid = row$seqid, outcome = sp$nm,
          H4_p12_1e5 = round(res$H4, 3), H4_p12_5e6 = round(r5$H4, 3), H4_p12_1e6 = round(r6$H4, 3)
        )
      }
    }
  }
}

full_h <- rbindlist(full_list, use.names = TRUE)
setcolorder(full_h, c("gene", "seqid", "analysis", "nsnps", "H0", "H1", "H2", "H3", "H4"))
fwrite(full_h, file.path(work_dir, "coloc_abf_47pqtl_full_H0toH4.csv"))
fwrite(unique(rbindlist(p12_list)), file.path(work_dir, "audit_coloc_p12_sensitivity.csv"))
cat("02_coloc_abf_full_and_p12_sensitivity.R completed.
")
