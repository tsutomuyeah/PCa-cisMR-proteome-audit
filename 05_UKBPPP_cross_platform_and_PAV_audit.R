# ==============================================================================
# 05_UKBPPP_cross_platform_and_PAV_audit.R
# Cross-platform orthogonal validation (deCODE SomaScan vs. UKB-PPP Olink
# Explore 3072, with 10q11.23 strand-inversion alignment for MSMB) and
# discovery-wide Ensembl VEP PAV annotation across all 39 discovery hits.
# ==============================================================================
source("scripts/00_config.R")
library(coloc)
library(jsonlite)

olink_genes <- c("ENTPD6", "METAP1", "MSMB", "PLXNB2", "RALB", "SERPINA3")
iv <- fread(pqtl_iv_file)
gene_coords <- unique(
  iv[exposure %in% olink_genes, .(gene = exposure,
                                  chr = gsub("^chr", "", as.character(Chr.gene), ignore.case = TRUE),
                                  start = pmax(1L, as.integer(Gene.start) - WIN_FLANK_COLOC),
                                  end   = as.integer(Gene.end) + WIN_FLANK_COLOC)]
)[, .(start = min(start), end = max(end)), by = .(gene, chr)]
gene_coords[, chr_ucsc := paste0("chr", fifelse(chr == "23", "X", chr))]
out_cis <- load_cis_outcomes(gene_coords)

read_olink_cis <- function(tar_path, chr_num, w_start, w_end) {
  members <- system2("tar", c("-tf", tar_path), stdout = TRUE)
  mem <- members[grepl(sprintf("(^|/)discovery_chr%s_.*\.gz$", chr_num), members) & !grepl("/\._|^\._", members)][1]
  cmd <- sprintf("tar -xOf '%s' '%s' | gzcat | awk 'NR==1 || ($2>=%d && $2<=%d)'", tar_path, mem, w_start, w_end)
  dt  <- fread(cmd = cmd, na.strings = c("NA", ""))
  dt[, `:=`(chr = gsub("^chr", "", as.character(CHROM), ignore.case = TRUE), pos = as.integer(GENPOS),
            ea = toupper(ALLELE1), oa = toupper(ALLELE0),
            beta = as.numeric(BETA), se = as.numeric(SE),
            maf = pmin(as.numeric(A1FREQ), 1 - as.numeric(A1FREQ)),
            info = as.numeric(INFO), N = as.numeric(N), log10p = as.numeric(LOG10P))]
  dt <- dt[!is.na(beta) & !is.na(se) & se > 0 & maf >= 0.005 & (is.na(info) | info >= 0.6)]
  dt[, key := paste0(chr, ":", pos)]
  dt[!duplicated(key) & !duplicated(key, fromLast = TRUE), .(key, pos, ea, oa, beta, se, maf, N, log10p)]
}

align_pair <- function(d1, d2, allow_strand_flip = FALSE) {
  m <- merge(d1, d2, by = "key", suffixes = c("_1", "_2"))
  if (allow_strand_flip) {
    is_pal <- (m$ea_1 == "A" & m$oa_1 == "T") | (m$ea_1 == "T" & m$oa_1 == "A") |
              (m$ea_1 == "C" & m$oa_1 == "G") | (m$ea_1 == "G" & m$oa_1 == "C")
    m <- m[!is_pal]
    ea2f <- flip_base(m$ea_2); oa2f <- flip_base(m$oa_2)
    m[, dir := fifelse((ea_1 == ea_2 & oa_1 == oa_2) | (ea_1 == ea2f & oa_1 == oa2f),  1L,
               fifelse((ea_1 == oa_2 & oa_1 == ea_2) | (ea_1 == oa2f & oa_1 == ea2f), -1L, 0L))]
  } else {
    m[, dir := fifelse(ea_1 == ea_2 & oa_1 == oa_2, 1L, fifelse(ea_1 == oa_2 & oa_1 == ea_2, -1L, 0L))]
  }
  m[dir != 0]
}

run_coloc_aligned <- function(d1, d2, type2 = "quant", N2 = NA_real_, s2 = NA_real_, allow_strand_flip = FALSE) {
  m <- align_pair(d1, d2, allow_strand_flip = allow_strand_flip)
  if (nrow(m) < 20) return(NULL)
  l1 <- list(snp = m$key, position = m$pos_1, beta = m$beta_1, varbeta = m$se_1^2,
             MAF = m$maf_1, N = median(m$N_1, na.rm = TRUE), sdY = 1, type = "quant")
  l2 <- list(snp = m$key, position = m$pos_1, beta = m$beta_2 * m$dir, varbeta = m$se_2^2,
             MAF = m$maf_2, type = type2)
  if (type2 == "quant") { l2$N <- if (is.na(N2)) median(m$N_2, na.rm = TRUE) else N2; l2$sdY <- 1 }
  else { l2$N <- N2; l2$s <- s2 }
  s <- suppressWarnings(coloc.abf(l1, l2))$summary
  list(nsnps = as.integer(s["nsnps"]), H4 = as.numeric(s["PP.H4.abf"]),
       cor_z = cor(m$beta_1 / m$se_1, (m$beta_2 * m$dir) / m$se_2, use = "complete.obs"))
}

# Run cross-platform validation for all 6 UKB-PPP covered focal proteins
tar_files <- list.files(olink_dir, pattern = "\.tar$", full.names = TRUE)
p_files   <- list.files(pqtl_dir, pattern = "\.txt\.gz$", full.names = TRUE)
olink_meta <- merge(
  data.table(tar_path = tar_files, gene = sub("_.*", "", basename(tar_files))),
  gene_coords, by = "gene"
)
olink_meta <- merge(
  olink_meta,
  data.table(decode_path = p_files, seqid = sub("^([0-9]+_[0-9]+)_.*", "\1", basename(p_files)),
             gene = sapply(strsplit(basename(p_files), "_"), `[`, 3)),
  by = "gene", allow.cartesian = TRUE
)

out_specs <- list(
  mvp_pca  = list(type = "cc",    N = 411042, s = 42997 / 411042),
  prac_pca = list(type = "cc",    N = 140254, s = 79148 / 140254),
  fg_pca   = list(type = "cc",    N = 174928, s = 21482 / 174928),
  psa      = list(type = "quant", N = 392522, s = NA_real_)
)

res_list <- list()
for (i in seq_len(nrow(olink_meta))) {
  row <- olink_meta[i]
  flip_flag <- (row$gene == "MSMB") # GRCh37->GRCh38 10q11.23 strand inversion
  ol <- read_olink_cis(row$tar_path, row$chr, row$start, row$end)
  dc <- fread(cmd = sprintf("gzcat '%s' | awk -F'\t' 'NR==1 || ($1=="%s" && $2>=%d && $2<=%d)'",
                            row$decode_path, row$chr_ucsc, row$start, row$end), na.strings = c("NA", ""))
  dc[, `:=`(chr = gsub("^chr", "", as.character(Chrom), ignore.case = TRUE), pos = as.integer(Pos),
            ea = toupper(effectAllele), oa = toupper(otherAllele),
            beta = as.numeric(Beta), se = as.numeric(SE), maf = as.numeric(ImpMAF), N = as.numeric(N))]
  dc <- dc[!is.na(beta) & !is.na(se) & se > 0 & maf >= 0.005]
  dc[, key := paste0(chr, ":", pos)]
  dc <- dc[!duplicated(key) & !duplicated(key, fromLast = TRUE), .(key, pos, rsids, ea, oa, beta, se, maf, N)]

  ol_lead <- ol[which.max(abs(beta / se))]
  plat500 <- run_coloc_aligned(dc, ol, type2 = "quant", allow_strand_flip = flip_flag)
  r_out <- data.table(
    gene = row$gene, decode_seqid = row$seqid,
    plat_nsnps = if (!is.null(plat500)) plat500$nsnps else NA_integer_,
    plat_cor_z = if (!is.null(plat500)) round(plat500$cor_z, 3) else NA_real_,
    plat_H4_500k = if (!is.null(plat500)) round(plat500$H4, 3) else NA_real_
  )
  for (nm in names(out_specs)) {
    sp <- out_specs[[nm]]
    o_sub <- out_cis[[nm]][chr == row$chr & pos >= row$start & pos <= row$end]
    c500 <- run_coloc_aligned(ol, o_sub, type2 = sp$type, N2 = sp$N, s2 = sp$s, allow_strand_flip = flip_flag)
    c100 <- run_coloc_aligned(ol[abs(pos - ol_lead$pos) <= 100000L],
                              o_sub[abs(pos - ol_lead$pos) <= 100000L],
                              type2 = sp$type, N2 = sp$N, s2 = sp$s, allow_strand_flip = flip_flag)
    r_out[, paste0("ol_H4_500k_", nm) := if (!is.null(c500)) round(c500$H4, 3) else NA_real_]
    r_out[, paste0("ol_H4_100k_", nm) := if (!is.null(c100)) round(c100$H4, 3) else NA_real_]
  }
  res_list[[i]] <- r_out
}
fwrite(rbindlist(res_list, fill = TRUE), file.path(work_dir, "ukbppp_6genes_cross_platform_final.csv"))

# Discovery-wide Ensembl VEP PAV annotation across all 39 discovery lead cis-pQTLs
m39 <- fread(file.path(work_dir, "master_3cohorts_PSA_coloc_final.csv"))
leads39 <- unique(m39[, .(gene, rsid = sub(",.*", "", trimws(lead_rsid)))])[!duplicated(gene)]
pav_terms <- c("missense_variant", "stop_gained", "stop_lost", "start_lost",
               "frameshift_variant", "inframe_insertion", "inframe_deletion",
               "splice_acceptor_variant", "splice_donor_variant", "protein_altering_variant")

q_vep <- function(rs) {
  Sys.sleep(0.12)
  js <- tryCatch(fromJSON(sprintf("https://rest.ensembl.org/vep/human/id/%s?content-type=application/json", rs),
                          simplifyVector = FALSE), error = function(e) NULL)
  if (!is.list(js) || length(js) < 1 || is.null(js[[1]]$most_severe_consequence)) {
    return(data.table(rsid = rs, consequence = NA_character_, is_PAV = NA, pav_genes = ""))
  }
  it <- js[[1]]; msc <- it$most_severe_consequence; pg <- character(0)
  if (!is.null(it$transcript_consequences)) {
    for (tc in it$transcript_consequences) {
      if (any(unlist(tc$consequence_terms) %in% pav_terms)) {
        pg <- c(pg, if (!is.null(tc$gene_symbol)) tc$gene_symbol else "?")
      }
    }
  }
  data.table(rsid = rs, consequence = msc, is_PAV = (msc %in% pav_terms) || length(pg) > 0,
             pav_genes = paste(unique(pg), collapse = ";"))
}
pav39 <- merge(leads39, rbindlist(lapply(unique(leads39$rsid), q_vep)), by = "rsid", all.x = TRUE)
fwrite(pav39, file.path(work_dir, "audit_PAV_all39genes.csv"))
cat("05_UKBPPP_cross_platform_and_PAV_audit.R completed.
")
