# Reverse two-sample Mendelian randomisation
# Exposure: FinnGen R12 gestational diabetes (GDM)
# Outcome: MRPL43 (ENSG00000055950) eQTL

options(stringsAsFactors = FALSE)
set.seed(20261119)

required_packages <- c(
  "data.table",
  "readr",
  "VariantAnnotation",
  "gwasglue",
  "TwoSampleMR",
  "ieugwasr"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop(
    "Missing required packages: ",
    paste(missing_packages, collapse = ", "),
    ". Please install them before running this script."
  )
}

suppressPackageStartupMessages({
  library(data.table)
  library(readr)
  library(VariantAnnotation)
  library(gwasglue)
  library(TwoSampleMR)
  library(ieugwasr)
})

# Run this script from the directory containing the two input files.
# Relative paths avoid an R 4.4 Windows long/Unicode path conversion issue.
gdm_file <- "finngen_R12_GEST_DIABETES.gz"
eqtl_file <- "eqtl-a-ENSG00000055950.vcf.gz"
output_dir <- "reverse_MR_output"

# Local relative paths avoid Windows long-path problems in the Chinese-named
# working directory. The tools and 1000G.EUR directories are local junctions.
plink_bin <- Sys.getenv("PLINK_BIN", file.path("tools", "plink.exe"))
ld_ref_bfile <- Sys.getenv("LD_REF_BFILE", file.path("1000G.EUR", "1000G_EUR"))

if (!file.exists(gdm_file)) {
  stop("GDM file not found: ", gdm_file)
}
if (!file.exists(eqtl_file)) {
  stop("eQTL file not found: ", eqtl_file)
}
if (!file.exists(plink_bin)) {
  stop("PLINK executable not found.")
}
if (!file.exists(paste0(ld_ref_bfile, ".bed"))) {
  stop("The 1000G EUR PLINK reference panel was not found.")
}

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

# FinnGen summary statistics do not provide total sample size in this file.
# It is not needed for the main MR analysis.
gdm_n <- NA_real_

cat("Analysis directory:", getwd(), "\n")
cat("PLINK:", plink_bin, "\n")
cat("LD reference:", ld_ref_bfile, "\n")

# -------------------------------------------------------------------------
# 1. Extract genome-wide significant GDM instruments in a memory-safe way
# -------------------------------------------------------------------------
cat("\nReading GDM summary statistics and selecting p < 5e-8...\n")
gdm_con <- gzfile(gdm_file, "rb")
gdm_sig_chunks <- list()

gdm_callback <- SideEffectChunkCallback$new(function(chunk, pos) {
  chunk <- as.data.table(chunk)
  setnames(chunk, "#chrom", "chrom")
  chunk <- chunk[, .(
    chrom, pos, ref, alt, rsids, pval, beta, sebeta, af_alt
  )]
  chunk <- chunk[
    !is.na(rsids) &
      rsids != "" &
      !is.na(beta) &
      !is.na(sebeta) &
      !is.na(pval) &
      sebeta > 0 &
      !is.na(alt) &
      !is.na(ref) &
      pval < 5e-8
  ]
  if (nrow(chunk) > 0L) {
    gdm_sig_chunks[[length(gdm_sig_chunks) + 1L]] <<- chunk
  }
})

read_tsv_chunked(
  gdm_con,
  callback = gdm_callback,
  chunk_size = 250000L,
  col_types = cols(
    `#chrom` = col_integer(),
    pos = col_integer(),
    ref = col_character(),
    alt = col_character(),
    rsids = col_character(),
    nearest_genes = col_character(),
    pval = col_double(),
    mlogp = col_double(),
    beta = col_double(),
    sebeta = col_double(),
    af_alt = col_double(),
    af_alt_cases = col_double(),
    af_alt_controls = col_double()
  ),
  show_col_types = FALSE,
  progress = FALSE
)
close(gdm_con)

gdm_sig <- unique(rbindlist(gdm_sig_chunks), by = "rsids")
rm(gdm_sig_chunks)
gc()

cat("Genome-wide significant SNPs before clumping:", nrow(gdm_sig), "\n")
if (nrow(gdm_sig) == 0L) {
  stop("No SNPs reached p < 5e-8.")
}

write.csv(
  gdm_sig[order(pval)],
  file = file.path(output_dir, "GDM_instruments_preclump.csv"),
  row.names = FALSE
)

# -------------------------------------------------------------------------
# 2. Format exposure data and perform local LD clumping
# -------------------------------------------------------------------------
exposure_dat <- format_data(
  as.data.frame(gdm_sig),
  type = "exposure",
  snp_col = "rsids",
  beta_col = "beta",
  se_col = "sebeta",
  pval_col = "pval",
  effect_allele_col = "alt",
  other_allele_col = "ref",
  eaf_col = "af_alt",
  chr_col = "chrom",
  pos_col = "pos"
)
exposure_dat$exposure <- "GDM"
exposure_dat$id.exposure <- "GDM"
exposure_dat$samplesize.exposure <- gdm_n

cat("Clumping with 1000G EUR: r2 < 0.001, window = 10,000 kb...\n")
clumped <- ld_clump(
  dat = data.frame(
    rsid = exposure_dat$SNP,
    pval = exposure_dat$pval.exposure,
    id = "GDM",
    stringsAsFactors = FALSE
  ),
  clump_kb = 10000,
  clump_r2 = 0.001,
  clump_p = 5e-8,
  pop = "EUR",
  opengwas_jwt = NULL,
  bfile = ld_ref_bfile,
  plink_bin = plink_bin
)

if (is.null(clumped) || nrow(clumped) == 0L) {
  stop("LD clumping returned no instruments.")
}

exposure_dat <- exposure_dat[exposure_dat$SNP %in% clumped$rsid, , drop = FALSE]
exposure_dat$F_statistic <- (
  exposure_dat$beta.exposure / exposure_dat$se.exposure
) ^ 2

instruments_before_f <- nrow(exposure_dat)
exposure_dat <- exposure_dat[exposure_dat$F_statistic > 10, , drop = FALSE]

cat("Instruments after clumping:", instruments_before_f, "\n")
cat("Instruments after F > 10:", nrow(exposure_dat), "\n")
if (nrow(exposure_dat) == 0L) {
  stop("No instruments remained after F-statistic filtering.")
}

write.csv(
  exposure_dat,
  file = file.path(output_dir, "GDM_instruments_clumped_F10.csv"),
  row.names = FALSE
)

# -------------------------------------------------------------------------
# 3. Read the MRPL43 eQTL outcome from the VCF
# -------------------------------------------------------------------------
cat("\nReading MRPL43 eQTL outcome...\n")

# readVcf can fail when the input path contains Chinese characters on Windows.
eqtl_tmp <- tempfile(pattern = "MRPL43_eqtl_", fileext = ".vcf.gz")
if (!file.copy(eqtl_file, eqtl_tmp, overwrite = TRUE)) {
  stop("Could not copy the eQTL VCF to a temporary path.")
}
on.exit(unlink(eqtl_tmp), add = TRUE)

vcf <- readVcf(eqtl_tmp, genome = "hg19")
outcome_dat_all <- gwasvcf_to_TwoSampleMR(vcf, type = "outcome")
outcome_dat <- outcome_dat_all[
  outcome_dat_all$SNP %in% exposure_dat$SNP,
  ,
  drop = FALSE
]
outcome_dat$outcome <- "MRPL43 eQTL"
outcome_dat$id.outcome <- "ENSG00000055950"

cat("GDM instruments available in the MRPL43 eQTL:", nrow(outcome_dat), "\n")
if (nrow(outcome_dat) == 0L) {
  stop("No GDM instruments were found in the MRPL43 eQTL outcome.")
}

write.csv(
  outcome_dat,
  file = file.path(output_dir, "MRPL43_eQTL_outcome_for_instruments.csv"),
  row.names = FALSE
)

# -------------------------------------------------------------------------
# 4. Harmonise alleles and run the MR analysis
# -------------------------------------------------------------------------
dat <- harmonise_data(
  exposure_dat = exposure_dat,
  outcome_dat = outcome_dat,
  action = 2
)
dat_keep <- dat[dat$mr_keep, , drop = FALSE]

write.csv(
  dat,
  file = file.path(output_dir, "harmonised_SNPs_all.csv"),
  row.names = FALSE
)
write.csv(
  dat_keep,
  file = file.path(output_dir, "harmonised_SNPs_used.csv"),
  row.names = FALSE
)

cat("Valid instruments after harmonisation:", nrow(dat_keep), "\n")
if (nrow(dat_keep) == 0L) {
  stop("No valid instruments remained after harmonisation.")
}

mr_result <- mr(dat_keep)
mr_table <- generate_odds_ratios(mr_result)
write.csv(
  mr_table,
  file = file.path(output_dir, "MR_results.csv"),
  row.names = FALSE
)

# The MR outcome is a continuous eQTL; exp(beta) is saved for compatibility
# with generate_odds_ratios(), but beta is the primary effect estimate.
ivw <- mr_table[mr_table$method == "Inverse variance weighted", ]

if (nrow(dat_keep) >= 2L) {
  heterogeneity <- mr_heterogeneity(dat_keep)
  pleiotropy <- mr_pleiotropy_test(dat_keep)
  singlesnp <- mr_singlesnp(dat_keep)
  leaveoneout <- mr_leaveoneout(dat_keep)

  write.csv(
    heterogeneity,
    file = file.path(output_dir, "heterogeneity.csv"),
    row.names = FALSE
  )
  write.csv(
    pleiotropy,
    file = file.path(output_dir, "pleiotropy.csv"),
    row.names = FALSE
  )
  write.csv(
    singlesnp,
    file = file.path(output_dir, "single_SNP_results.csv"),
    row.names = FALSE
  )
  write.csv(
    leaveoneout,
    file = file.path(output_dir, "leave_one_out_results.csv"),
    row.names = FALSE
  )

  pdf(
    file = file.path(output_dir, "scatter_plot.pdf"),
    width = 7.5,
    height = 7
  )
  print(mr_scatter_plot(mr_result, dat_keep)[[1]])
  dev.off()

  pdf(
    file = file.path(output_dir, "forest_plot.pdf"),
    width = 7,
    height = 5.5
  )
  print(mr_forest_plot(singlesnp)[[1]])
  dev.off()

  pdf(
    file = file.path(output_dir, "funnel_plot.pdf"),
    width = 7,
    height = 6.5
  )
  print(mr_funnel_plot(singlesnp)[[1]])
  dev.off()

  pdf(
    file = file.path(output_dir, "leave_one_out_plot.pdf"),
    width = 7,
    height = 5.5
  )
  print(mr_leaveoneout_plot(leaveoneout)[[1]])
  dev.off()
}

# Save a concise, analysis-ready summary table.
summary_table <- data.frame(
  exposure = "GDM",
  outcome = "MRPL43 eQTL (ENSG00000055950)",
  n_instruments = nrow(dat_keep),
  method = "Inverse variance weighted",
  beta = ivw$b,
  se = ivw$se,
  pval = ivw$pval,
  ci_lower = ivw$lo_ci,
  ci_upper = ivw$up_ci,
  stringsAsFactors = FALSE
)
write.csv(
  summary_table,
  file = file.path(output_dir, "MR_summary.csv"),
  row.names = FALSE
)

cat("\nMR results:\n")
print(mr_table)
cat("\nPrimary IVW result:\n")
print(summary_table)

writeLines(
  capture.output(sessionInfo()),
  con = file.path(output_dir, "sessionInfo.txt")
)
cat("\nAnalysis complete. Results are in:", output_dir, "\n")
