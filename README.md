# PCa-cisMR-proteome-audit
Code for the methodological audit of cis-pQTL Mendelian randomization in prostate cancer
This repository contains the final, reproducible R analysis and visualization pipeline accompanying the manuscript:

> **Orthogonal Audit of *Cis*-Proteome Mendelian Randomization Hits for Prostate Cancer: Linkage Disequilibrium Confounding, Prostate-Specific Antigen Covariance, and Assay Liabilities**

## Repository Structure

```text
PCa_cisMR_Audit_Code/
├── README.md
├── LICENSE
└── scripts/
    ├── 00_config.R                              # Shared paths, constants, and helper functions
    ├── 01_cisMR_Fstat_Steiger_and_Desai_map.R   # Discovery/replication cis-MR, F-stats, Steiger, Desai (2024) mapping
    ├── 02_coloc_abf_full_and_p12_sensitivity.R  # SE-precision-corrected single-signal coloc.abf (PP.H0-H4) & p12 sensitivity
    ├── 03_coloc_susie_and_LD_diagnostics.R      # Multi-signal coloc.susie (1000G EUR LD) & estimate_s_rss/kriging_rss
    ├── 04_PSA_covariance_and_theta_sensitivity.R# Whole-proteome PSA enrichment, robust slopes, 12-estimator theta audit
    ├── 05_UKBPPP_cross_platform_and_PAV_audit.R # UKB-PPP Olink validation (with 10q11.23 strand fix) & 39-protein VEP PAV audit
    └── 06_generate_Figures_1_to_4.R             # Publication-ready Figures 1-4 (PDF & 600 dpi PNG)
```

## Public Data Sources (Not Included in Repository)

All summary-level datasets are publicly available and should be placed in the directory specified by `work_dir` in `scripts/00_config.R`:

1. **deCODE SomaScan v4 plasma pQTLs** (Ferkingstad et al., 2021): https://www.decode.com/summarydata/ (place cis-pQTL files in `pQTL/` and pre-clumped instruments in `cis_pqtl.csv`)
2. **UKB-PPP Olink Explore 3072 European discovery pQTLs** (Sun et al., 2023): https://www.synapse.org/Synapse:syn51364943 (place `.tar` files in `olink/`)
3. **MVP Prostate Cancer** (`GCST90475591`) & **MVP BPH** (`GCST90476153`) (Verma et al., 2024): NHGRI-EBI GWAS Catalog (https://www.ebi.ac.uk/gwas/)
4. **PRACTICAL Prostate Cancer** (`GCST006085`, GRCh38 harmonized `.h.tsv.gz`) (Schumacher et al., 2018): NHGRI-EBI GWAS Catalog
5. **FinnGen Release 13 Prostate Cancer** (`C3_PROSTATE_WIDE`) (Kurki et al., 2023): https://www.finngen.fi/en/access_results
6. **Cancer-Free Baseline PSA** (`GCST90461907`) (Hoffmann et al., 2025): NHGRI-EBI GWAS Catalog (GRCh37; lifted to GRCh38 via UCSC `hg19ToHg38.over.chain`)
7. **1000 Genomes Project Phase 3 Expanded GRCh38 WGS** (Byrska-Bishop et al., 2022): https://www.internationalgenome.org/ (unrelated EUR individuals, *N* = 503)

## Software Requirements

* **R** (>= 4.3) with packages: `data.table`, `coloc`, `susieR`, `rtracklayer`, `GenomicRanges`, `TwoSampleMR`, `ieugwasr`, `MASS`, `jsonlite`, `ggplot2`, `patchwork`, `ggrepel`, `scales`
* **PLINK 2.0** (for extracting unrelated 1000 Genomes EUR `.traw` genotypes)
* Unix utilities (`gzcat`, `tar`, `awk`, `curl`)

## Execution Order

1. Edit `work_dir` in `scripts/00_config.R` to point to your local data directory.
2. Run scripts sequentially from `01_` through `06_`. Random seeds are fixed (`set.seed(2026)`) for all bootstrap and downsampling steps.
