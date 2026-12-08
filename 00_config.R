# ==============================================================================
# 00_config.R: Shared Configuration, Paths, and Utility Functions
# ==============================================================================
suppressPackageStartupMessages({
  library(data.table)
  library(rtracklayer)
  library(GenomicRanges)
})

# Set your local data directory (or define environment variable PCA_AUDIT_DIR)
work_dir     <- Sys.getenv("PCA_AUDIT_DIR", unset = "./data")
pqtl_dir     <- file.path(work_dir, "pQTL")
olink_dir    <- file.path(work_dir, "olink")
ld_dir       <- file.path(work_dir, "tmp_susie_ld")
fig_dir      <- file.path(work_dir, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

# Input summary statistics files
pqtl_iv_file   <- file.path(work_dir, "cis_pqtl.csv")
prescreen_file <- file.path(work_dir, "prescreen_cisMR_5outcomes.csv")
mvp_pca_file   <- file.path(work_dir, "GCST90475591.tsv.gz")
mvp_bph_file   <- file.path(work_dir, "GCST90476153.tsv.gz")
fg_pca_file    <- file.path(work_dir, "finngen_R13_C3_PROSTATE_WIDE.gz")
prac_pca_file  <- file.path(work_dir, "GCST006085.tsv")
psa_file       <- file.path(work_dir, "GCST90461907.tsv.gz")
chain_19to38   <- file.path(work_dir, "hg19ToHg38.over.chain")
chain_38to19   <- file.path(work_dir, "hg38ToHg19.over.chain")

# Constants
WIN_FLANK_COLOC <- 500000L
SEED_GLOBAL     <- 2026L

# Helper: Complement single-base alleles (used for GRCh37->GRCh38 10q11.23 strand inversion)
flip_base <- function(x) chartr("ACGT", "TGCA", toupper(x))

# Helper: Convert beta/se to -log10(P) without IEEE-754 underflow to Inf
z_to_mlog10p <- function(beta, se) {
  z <- abs(beta / se)
  -(pnorm(z, lower.tail = FALSE, log.p = TRUE) + log(2)) / log(10)
}

# Helper: Reconstruct high-precision SE from log-OR and P-value (Altman & Bland, 2011)
reconstruct_mvp_se <- function(beta, pval, ci_lo, ci_hi) {
  fifelse(
    !is.na(pval) & pval > 1e-300 & pval < 1 & abs(beta) > 1e-6,
    abs(beta / qnorm(pval / 2, lower.tail = FALSE)),
    (log(as.numeric(ci_hi)) - log(as.numeric(ci_lo))) / (2 * qnorm(0.975))
  )
}

# Helper: Load cis-region outcome summary statistics for a set of GRCh38 gene windows
load_cis_outcomes <- function(win_dt) {
  wdt <- copy(unique(win_dt[, .(chr, start, end)]))
  setkey(wdt, chr, start, end)

  sub_win <- function(dt, w) {
    dt <- dt[!is.na(chr) & chr != "" & !is.na(pos)]
    dt[, pos2 := pos]
    res <- foverlaps(dt, w, by.x = c("chr", "pos", "pos2"),
                     by.y = c("chr", "start", "end"), nomatch = 0L)
    res[, c("start", "end", "pos2") := NULL]
    unique(res)
  }
  dedup_key <- function(dt) {
    dt[, key := paste0(chr, ":", pos)]
    dk <- dt[duplicated(key), unique(key)]
    if (length(dk) > 0) dt <- dt[!key %in% dk]
    dt
  }

  # 1. MVP PCa (SE reconstructed from high-precision P-values)
  mvp <- fread(mvp_pca_file,
               select = c("chromosome", "base_pair_location", "effect_allele", "other_allele",
                          "odds_ratio", "ci_upper", "ci_lower", "effect_allele_frequency", "p_value"),
               na.strings = c("NA", "#NA", ""))
  mvp[, `:=`(chr = as.character(chromosome), pos = as.integer(base_pair_location))]
  mvp <- sub_win(mvp, wdt)
  mvp[, `:=`(beta = log(as.numeric(odds_ratio)), pval = as.numeric(p_value),
             ea = toupper(effect_allele), oa = toupper(other_allele),
             maf = pmin(as.numeric(effect_allele_frequency), 1 - as.numeric(effect_allele_frequency)))]
  mvp[, se := reconstruct_mvp_se(beta, pval, ci_lower, ci_upper)]
  mvp <- dedup_key(mvp[!is.na(beta) & !is.na(se) & is.finite(se) & se > 0 & maf >= 0.005,
                       .(chr, pos, ea, oa, beta, se, maf, pval)])

  # 2. FinnGen R13 PCa
  fg <- fread(fg_pca_file,
              select = c("#chrom", "pos", "ref", "alt", "beta", "sebeta", "af_alt", "pval"),
              na.strings = c("NA", "#NA", ""))
  fg[, `:=`(chr = as.character(`#chrom`), pos = as.integer(pos))]
  fg <- sub_win(fg, wdt)
  fg[, `:=`(ea = toupper(alt), oa = toupper(ref), beta = as.numeric(beta), se = as.numeric(sebeta),
            maf = pmin(as.numeric(af_alt), 1 - as.numeric(af_alt)), pval = as.numeric(pval))]
  fg <- dedup_key(fg[!is.na(beta) & !is.na(se) & se > 0 & maf >= 0.005,
                     .(chr, pos, ea, oa, beta, se, maf, pval)])

  # 3. PRACTICAL PCa (GRCh38 harmonized columns)
  pr <- fread(prac_pca_file,
              select = c("hm_chrom", "hm_pos", "hm_effect_allele", "hm_other_allele",
                         "hm_beta", "standard_error", "hm_effect_allele_frequency", "p_value"),
              na.strings = c("NA", "#NA", ""))
  pr[, `:=`(chr = gsub("^chr", "", as.character(hm_chrom), ignore.case = TRUE), pos = as.integer(hm_pos))]
  pr <- sub_win(pr, wdt)
  pr[, `:=`(ea = toupper(hm_effect_allele), oa = toupper(hm_other_allele),
            beta = as.numeric(hm_beta), se = as.numeric(standard_error),
            maf = pmin(as.numeric(hm_effect_allele_frequency), 1 - as.numeric(hm_effect_allele_frequency)),
            pval = as.numeric(p_value))]
  pr <- dedup_key(pr[!is.na(beta) & !is.na(se) & se > 0 & maf >= 0.005,
                     .(chr, pos, ea, oa, beta, se, maf, pval)])

  # 4. Cancer-free PSA (GRCh37 -> GRCh38 liftOver)
  ch_38to19 <- import.chain(chain_38to19)
  ch_19to38 <- import.chain(chain_19to38)
  gr38 <- GRanges(seqnames = paste0("chr", wdt$chr), ranges = IRanges(wdt$start, wdt$end))
  w19_list <- liftOver(gr38, ch_38to19)
  win19 <- rbindlist(lapply(w19_list, function(g) {
    if (length(g) == 0) return(NULL)
    data.table(chr = gsub("^chr", "", as.character(seqnames(g)[1])),
               start = pmax(1L, min(start(g)) - 100000L), end = max(end(g)) + 100000L)
  }))
  setkey(win19, chr, start, end)
  psa <- fread(psa_file,
               select = c("chromosome", "base_pair_location", "effect_allele", "other_allele",
                          "beta", "standard_error", "effect_allele_frequency", "p_value", "n"),
               na.strings = c("NA", "#NA", ""))
  psa[, `:=`(chr = as.character(chromosome), pos = as.integer(base_pair_location))]
  psa <- sub_win(psa, win19)
  psa[, idx := .I]
  lifted <- liftOver(GRanges(paste0("chr", psa$chr), IRanges(psa$pos, psa$pos), idx = psa$idx), ch_19to38)
  g38 <- unlist(lifted[lengths(lifted) == 1L])
  psa <- merge(psa, data.table(idx = mcols(g38)$idx, chr38 = gsub("^chr", "", as.character(seqnames(g38))), pos38 = start(g38)), by = "idx")
  psa[, `:=`(chr = chr38, pos = pos38, ea = toupper(effect_allele), oa = toupper(other_allele),
             beta = as.numeric(beta), se = as.numeric(standard_error),
             maf = pmin(as.numeric(effect_allele_frequency), 1 - as.numeric(effect_allele_frequency)),
             pval = as.numeric(p_value), n = as.numeric(n))]
  psa <- dedup_key(psa[!is.na(beta) & !is.na(se) & se > 0 & maf >= 0.005,
                       .(chr, pos, ea, oa, beta, se, maf, pval, n)])

  out <- list(mvp_pca = mvp, fg_pca = fg, prac_pca = pr, psa = psa)

  # 5. MVP BPH (optional negative control)
  if (file.exists(mvp_bph_file)) {
    bph <- fread(mvp_bph_file,
                 select = c("chromosome", "base_pair_location", "effect_allele", "other_allele",
                            "odds_ratio", "ci_upper", "ci_lower", "effect_allele_frequency", "p_value"),
                 na.strings = c("NA", "#NA", ""))
    bph[, `:=`(chr = as.character(chromosome), pos = as.integer(base_pair_location))]
    bph <- sub_win(bph, wdt)
    bph[, `:=`(beta = log(as.numeric(odds_ratio)), pval = as.numeric(p_value),
               ea = toupper(effect_allele), oa = toupper(other_allele),
               maf = pmin(as.numeric(effect_allele_frequency), 1 - as.numeric(effect_allele_frequency)))]
    bph[, se := reconstruct_mvp_se(beta, pval, ci_lower, ci_upper)]
    out$mvp_bph <- dedup_key(bph[!is.na(beta) & !is.na(se) & is.finite(se) & se > 0 & maf >= 0.005,
                                 .(chr, pos, ea, oa, beta, se, maf, pval)])
  }
  out
}
