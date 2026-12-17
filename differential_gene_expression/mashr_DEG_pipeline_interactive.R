# mash Differential Gene Expression Pipeline
# Purpose: Identify DEGs that are shared or condition specific for the Urban microbiome response and Rural microbiome response (LFC generated relative to control)

# ---------------------------------------------------------------------------
# HOW TO RUN: open in R / RStudio and run top to bottom (or source() it).
# All results are written to a NEW directory (outDir below), so nothing from
# earlier runs is overwritten. Input data is only read from dataDir.
# ---------------------------------------------------------------------------

# ---------------------------------------------------------------------------
# Variables
# ---------------------------------------------------------------------------
# Input (read only): DESeq2 meta-analysis results
platePrefix        <- "GMCcol_deep_urbanism_v_control_no83C_meta-analysis"
dataDir            <- "/rs/rs_grp_gmccol/deseq/out_data_GMCcol_deep_urbanism_v_control_no83C_meta-analysis/stats"
filter_thresh_name <- "filter-0"
model_file         <- "Urbanism_only"

# Output: a new, date-stamped directory (change the name if you prefer)
outDir <- paste0("/rs/rs_grp_gmccol/deseq/urbanism_v_control/mash_DEGs_interactive_run_",
                 format(Sys.Date(), "%Y%m%d"))
dir.create(outDir, showWarnings = FALSE, recursive = TRUE)
cat("Writing all results to:", outDir, "\n")

mashR_dir   <- outDir
PREFIX      <- "GMCcol_URC_deseq"
CONDITIONS  <- c("rural", "urban")
THRESH_LFSR <- 0.10      # lfsr cutoff for calling a gene significant in a condition
COND1       <- "rural"
COND2       <- "urban"
N_CORES     <- 1        # cores for doParallel

suppressPackageStartupMessages({
  library(data.table)
  library(ashr)
  library(mashr)
  library(doParallel)
  library(RhpcBLASctl)
  library(tidyverse)
  library(stringr)
  library(ggplot2)
  library(tls)
})
registerDoParallel(cores = N_CORES)
blas_set_num_threads(1)


# 1. Prepare DESeq2 output for mash
# DEseq model : expression ~ Treatment (microbiome versus control) ran for Urban v control and Rural v control separately

fname=paste(dataDir, '/', platePrefix, "_", filter_thresh_name, "_", model_file,"_urban_meta_analysis_results", ".txt", sep="")
res_urban <- read.table(fname, sep="\t", stringsAsFactors=F, header=T, comment="")
res_urban$group <- "Urban Microbiome Response"

fname=paste(dataDir, '/', platePrefix, "_", filter_thresh_name, "_", model_file,"_rural_meta_analysis_results", ".txt", sep="")
res_rural <- read.table(fname, sep="\t", stringsAsFactors=F, header=T, comment="")
res_rural$group <- "Rural Microbiome Response"

# Keep only genes tested in both conditions
res_urban <- res_urban %>% select(identifier=gene, estimate=beta, std.error=stderr) %>% filter(identifier %in% res_rural$gene)
res_rural <- res_rural %>% select(identifier=gene, estimate=beta, std.error=stderr) %>% filter(identifier %in% res_urban$identifier)

# Check alignment
stopifnot(setequal(res_urban$identifier, res_rural$identifier))

# ----------------------------
# Write per-treatment tables
# ----------------------------
write.table(res_urban,
            file = file.path(outDir, paste0(PREFIX, "_mean_urban_estimates.txt")),
            quote = FALSE, row.names = FALSE, sep = "\t")

write.table(res_rural,
            file = file.path(outDir, paste0(PREFIX, "_mean_rural_estimates.txt")),
            quote = FALSE, row.names = FALSE, sep = "\t")


# 2. Generate the input for mashr (pvalues,SEs)
# based on SCAIP-genetic/mashr_eQTL/mashr_prep.R and GxP-code/mashr/mashr_prep.R
# 7/20/2026 SN

mashr_input_dir <- file.path(mashR_dir, "input")
dir.create(mashr_input_dir, showWarnings = FALSE, recursive = TRUE)

for (cond in CONDITIONS) {
  infile <- file.path(mashR_dir, paste0(PREFIX, "_mean_", cond, "_estimates.txt"))
  if (!file.exists(infile)) stop("Missing input file: ", infile)

  m_sub <- fread(infile)
  # allow if p.value missing
  if (!("p.value" %in% names(m_sub))) {
    z <- m_sub$estimate / m_sub$std.error
    m_sub$p.value <- 2 * (1 - pnorm(abs(z)))
  }

  m_sub <- m_sub %>% select(identifier, slope=estimate, slope_se=std.error, pval_nominal=p.value)

  fit <- ash(m_sub$slope, m_sub$slope_se)
  m_sub$lfsr <- fit$result$lfsr

  slope <- m_sub[, .(identifier, slope)]
  SE    <- m_sub[, .(identifier, slope_se)]
  pvals <- m_sub[, .(identifier, pval_nominal)]
  lfsr  <- m_sub[, .(identifier, lfsr)]

  setnames(slope, c("identifier", cond))
  setnames(SE,    c("identifier", cond))
  setnames(pvals, c("identifier", cond))
  setnames(lfsr,  c("identifier", cond))

  fwrite(slope, file.path(mashr_input_dir, paste0(cond, "_slope.txt")),  sep="\t")
  fwrite(SE,    file.path(mashr_input_dir, paste0(cond, "_SE.txt")),     sep="\t")
  fwrite(pvals, file.path(mashr_input_dir, paste0(cond, "_pvalue.txt")), sep="\t")
  fwrite(lfsr,  file.path(mashr_input_dir, paste0(cond, "_lfsr.txt")),   sep="\t")
}

system(paste0("for file in ", shQuote(mashr_input_dir), "/*.txt ; do gzip -f $file; done"))
cat("Done. Wrote gz mash inputs to:", mashr_input_dir, "\n")


# 3. Fit mashR model
# this script fits mash on LFC effect sizes and saves the model used for the posterior computation in step 4
# based on https://stephenslab.github.io/mashr/articles/eQTL_outline.html
# based on SCAIP-genetic/mashr_eQTL/mashr-fit-model.R and GxP_code/mashr/mashr_fit_model.R

contrast <- PREFIX

### Only run this section once to generate mashr object input
# 1. read in all the data
slope_files <-list.files(path=paste0(mashR_dir,"/input/"),pattern=".*_slope.txt.gz",full.name=T)
datasets <- gsub("_slope.txt.gz","", basename(slope_files))
SE_files <- list.files(path=paste0(mashR_dir,"/input/"),pattern=".*_SE.txt.gz", full.name=T)
p_files <- list.files(path=paste0(mashR_dir,"/input/"),pattern=".*_pvalue.txt.gz", full.name=T)
lfsr_files <- list.files(path=paste0(mashR_dir,"/input/"),pattern=".*lfsr.txt.gz",full.name=T)

# 2. create list of files
ldf_slope <- lapply(slope_files, function(f) as.data.frame(fread(f)))
ldf_SE <- lapply(SE_files, function(f) as.data.frame(fread(f)))
ldf_p <- lapply(p_files, function(f) as.data.frame(fread(f)))
ldf_lfsr <- lapply(lfsr_files, function(f) as.data.frame(fread(f)))

# 3. merge them into one data frame:
slopes <- Reduce(function(x,y) merge(x = x, y = y, by="identifier", all=TRUE), ldf_slope)
SEs <- Reduce(function(x,y) merge(x = x, y = y, by="identifier", all=TRUE), ldf_SE)
pvalues <- Reduce(function(x,y) merge(x = x, y = y, by="identifier", all=TRUE), ldf_p)
lfsrs <- Reduce(function(x,y) merge(x = x, y = y, by="identifier", all=TRUE), ldf_lfsr)

# 4. clean up
slopes <- slopes[!duplicated(slopes$identifier),]
rownames(slopes) <- slopes$identifier
slopes$identifier <- NULL

SEs <- SEs[!duplicated(SEs$identifier),]
rownames(SEs) <- SEs$identifier
SEs$identifier <- NULL

pvalues <- pvalues[!duplicated(pvalues$identifier),]
rownames(pvalues) <- pvalues$identifier
pvalues$identifier <- NULL

lfsrs <- lfsrs[!duplicated(lfsrs$identifier),]
rownames(lfsrs) <- lfsrs$identifier
lfsrs$identifier <- NULL

# 5. save as input
save(slopes, SEs, pvalues, lfsrs,file=paste0(mashR_dir,"/",contrast ,"_mashr_input.Rd"))


### Begin mashr model fitting #####
### 1. Read in and clean up input file
load(paste0(mashR_dir,"/",contrast ,"_mashr_input.Rd"))

# Remove rows where ANY column has NA or Inf values in the SE matrix
SEs <- SEs[!rowSums(is.finite(as.matrix(SEs)))<ncol(SEs),]

# Remove the same rows from pvalue and slope matrixes:
slopes <- slopes[rownames(SEs),]
pvalues <- pvalues[rownames(SEs),]

# Check:
sum(rowSums(is.na(as.matrix(slopes))>0))
sum(rowSums(is.na(as.matrix(pvalues))>0))
stopifnot(identical(rownames(slopes),rownames(SEs)))
stopifnot(identical(rownames(slopes),rownames(pvalues)))

# Save final gene list
write.table(rownames(pvalues),file=paste0(mashR_dir,"/",contrast,"_rownames_mash.txt"),row.names=F,col.names=F,quote=F)

# Sample 5k random tests:
set.seed(12)
sset <- sample(c(1:nrow(slopes)),5000)
data.temp = mash_set_data(as.matrix(slopes[sset,]), as.matrix(SEs[sset,]))

# calculate Vhat:
Vhat = estimate_null_correlation_simple(data.temp)
rm(data.temp)
data = mash_set_data(as.matrix(slopes), as.matrix(SEs),V=Vhat)
data.random <- mash_set_data(as.matrix(slopes[sset,]), as.matrix(SEs[sset,]),V=Vhat)

### 2. Set up the covariance matrices
# 2.1. select strong signals
m.1by1 = mash_1by1(data)
strong = get_significant_results(m.1by1, 0.05)

# 2.2. Obtain initial DATA-DRIVEN covariance matrices
# this step estimates the covariances of the observed data
# number of PCs = number of conditions (2 here: rural, urban)
U.pca = cov_pca(data,length(CONDITIONS),subset=strong)
print(names(U.pca))

# 2.3. Apply Extreme Deconvolution
# this step estimates the covariances of the actual underlying effects
U.ed = cov_ed(data, U.pca, subset=strong)

# 2.4. Obtain CANONICAL matrix:
U.c = cov_canonical(data.random)

# save all objects created up to now:
save(data,U.c,U.ed,Vhat, file=paste0(mashR_dir,"/",contrast ,"_mashr-fit-model_objects.Rd"))

### 3. Fit the model on sampled data
Sys.time()
m   = mash(data.random, c(U.c, U.ed), outputlevel=1)
Sys.time()

save(data,data.random,m,Vhat,file=paste0(mashR_dir,"/",contrast ,"_mash-model-fit.Rd"))

# save the colnames:
write.table(colnames(pvalues),file=paste0(mashR_dir,"/",contrast,"_cASE-colnames.txt"),sep="\n",col.names=F, row.names=F, quote=F)


# 4. Compute posteriors with the fitted mash model on ALL data (no chunking)
# based on mashr vignette https://stephenslab.github.io/mashr/articles/intro_mash.html
# based on SCAIP-genetic/mashr_eQTL/mashr_compute_posterior_chunks.R and GxP-code/mashr/mashr_compute_posterior_chunks.R
# prereq: step 3 (fit model)
# 2/23/2026 SN
# NOTE: previously run in chunks (SLURM array) and concatenated; here the posteriors are computed
# on the full dataset in one call and written directly as the "_all" files the chunk
# concatenation used to produce (output/<name>/<name>_mashr_all.txt.gz, tab-separated, rownames
# in column 1, no header).

mashr_output_dir <- file.path(mashR_dir, "output")

# load the mashr prefit model (gives data, data.random, m, Vhat):
load(paste0(mashR_dir,"/",contrast ,"_mash-model-fit.Rd"))

# compute posterior matrices for every gene
print(Sys.time())
m.all <- mash_compute_posterior_matrices(g=m, data=data)
print(Sys.time())

post_outputs <- list(
  lfsr           = m.all$lfsr,
  posterior_mean = m.all$PosteriorMean,
  posterior_SD   = m.all$PosteriorSD,
  lfdr           = m.all$lfdr,
  NegativeProb   = m.all$NegativeProb
)

for (nm in names(post_outputs)) {
  outdir <- file.path(mashr_output_dir, nm)
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  fwrite(as.data.table(post_outputs[[nm]], keep.rownames = "identifier"),
         file = file.path(outdir, paste0(nm, "_mashr_all.txt.gz")),
         sep = "\t", col.names = FALSE)
}
rm(m.all, post_outputs)


# 5. Classify mashr DEGs using lfsr significance + ratio of posterior means
# 7/20/2026 SN
#
# Classes (DEG_class, one per tested gene):
#   not_significant      : lfsr >= threshold in both conditions
#   shared_DEG           : significant in at least one condition, same direction of effect,
#                          and |urban| / |rural| posterior-mean ratio within [1/mag_T, mag_T]
#   cDEG_signflip        : significant in at least one condition, opposite sign of effect
#   cDEG_magnitude_only  : significant in at least one condition, same sign, ratio outside [1/mag_T, mag_T]
#   cDEG_other           : significant, but not covered above (e.g. a posterior mean of exactly 0 / NA)
#                          -- should be 0 genes; kept so no gene is left unlabeled

suppressPackageStartupMessages({
  library(data.table)
})

mashR_dir <- "/rs/rs_grp_gmccol/deseq/urbanism_v_control/mash_DEGs"
contrast <- "GMCcol_URC_deseq"
thresh_lfsr <- 0.10
mag_T <- 2        # ratio cutoff: shared if 1/mag_T <= |pm_cond2| / |pm_cond1| <= mag_T
eps <- 1e-8       # avoids division by zero

cond1 <- "rural"
cond2 <- "urban"
pair <- paste0(cond2, "_vs_", cond1)

results_dir <- file.path(mashR_dir, "results")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

### Load mashr results ----
mlfsr <- fread(file.path(mashR_dir, "output/lfsr/lfsr_mashr_all.txt.gz"), data.table = FALSE)
rownames(mlfsr) <- mlfsr[, 1]
mlfsr <- mlfsr[, -1, drop = FALSE]

pm <- fread(file.path(mashR_dir, "output/posterior_mean/posterior_mean_mashr_all.txt.gz"), data.table = FALSE)
rownames(pm) <- pm[, 1]
pm <- pm[, -1, drop = FALSE]

cols <- read.table(file.path(mashR_dir, paste0(contrast, "_cASE-colnames.txt")), stringsAsFactors = FALSE)[, 1]
colnames(mlfsr) <- gsub("[.]", "-", cols)
colnames(pm) <- gsub("[.]", "-", cols)

stopifnot(cond1 %in% colnames(mlfsr), cond2 %in% colnames(mlfsr))
stopifnot(cond1 %in% colnames(pm), cond2 %in% colnames(pm))
stopifnot(identical(rownames(mlfsr), rownames(pm)))   # same genes, same order

### Classify DEGs using lfsr + posterior mean ratio ----
classify_mashr_DEGs <- function(mlfsr, post_mean, cond1, cond2, thresh_lfsr = 0.1, mag_T = 2, eps = 1e-8) {

  TESTED <- rownames(mlfsr)

  # --- lfsr significance in each condition ---
  sig_cond1 <- !is.na(mlfsr[, cond1]) & mlfsr[, cond1] < thresh_lfsr
  sig_cond2 <- !is.na(mlfsr[, cond2]) & mlfsr[, cond2] < thresh_lfsr
  in_union  <- sig_cond1 | sig_cond2

  # --- posterior mean comparison (computed for every tested gene) ---
  pm_cond1 <- post_mean[TESTED, cond1]
  pm_cond2 <- post_mean[TESTED, cond2]

  same_dir <- (pm_cond2 * pm_cond1) > 0
  same_dir[is.na(same_dir)] <- FALSE

  sign_flip <- (pm_cond2 * pm_cond1) < 0
  sign_flip[is.na(sign_flip)] <- FALSE

  abs_ratio <- (abs(pm_cond2) + eps) / (abs(pm_cond1) + eps)   # cond2 / cond1 (urban / rural)

  mag_within <- (abs_ratio <= mag_T) & (abs_ratio >= 1 / mag_T)
  mag_within[is.na(mag_within)] <- FALSE

  mag_outside <- (abs_ratio > mag_T) | (abs_ratio < 1 / mag_T)
  mag_outside[is.na(mag_outside)] <- FALSE

  # --- per-gene classification table ---
  # lfsr_class : lfsr-only classification (same definition as the lfsr-only script)
  # DEG_class  : final class using lfsr + posterior-mean ratio (precedence: shared, sign flip, magnitude)
  classification_df <- data.frame(
    id = TESTED,
    lfsr_cond1 = mlfsr[, cond1],
    lfsr_cond2 = mlfsr[, cond2],
    pm_cond1 = pm_cond1,
    pm_cond2 = pm_cond2,
    significant_cond1 = sig_cond1,
    significant_cond2 = sig_cond2,
    abs_ratio_cond2_over_cond1 = abs_ratio,
    same_direction = same_dir,
    ratio_within_T = mag_within,
    lfsr_class = fifelse(sig_cond1 & sig_cond2, "both_significant",
                         fifelse(sig_cond1 & !sig_cond2, paste0(cond1, "_only"),
                                 fifelse(sig_cond2 & !sig_cond1, paste0(cond2, "_only"), "not_significant"))),
    DEG_class = fcase(
      !in_union,             "not_significant",
      same_dir & mag_within, "shared_DEG",
      sign_flip,             "cDEG_signflip",
      mag_outside,           "cDEG_magnitude_only",
      default =              "cDEG_other"
    ),
    stringsAsFactors = FALSE
  )

  # --- gene sets (derived from the table so everything stays consistent) ---
  DEG_union       <- TESTED[in_union]
  cond1_only_DEG  <- TESTED[sig_cond1 & !sig_cond2]
  cond2_only_DEG  <- TESTED[sig_cond2 & !sig_cond1]
  both_sig_DEG    <- TESTED[sig_cond1 & sig_cond2]
  not_significant <- TESTED[!in_union]
  shared_DEG      <- TESTED[classification_df$DEG_class == "shared_DEG"]
  cDEG            <- TESTED[classification_df$DEG_class %in% c("cDEG_signflip", "cDEG_magnitude_only", "cDEG_other")]
  cDEG_signflip   <- TESTED[classification_df$DEG_class == "cDEG_signflip"]
  cDEG_magnitude  <- TESTED[classification_df$DEG_class == "cDEG_magnitude_only"]

  # --- summary counts ---
  summary_df <- data.frame(
    contrast = paste0(cond2, "_vs_", cond1),
    lfsr_threshold = thresh_lfsr,
    mag_T = mag_T,
    n_tested = length(TESTED),
    n_DEG_union = length(DEG_union),
    n_cond1_only = length(cond1_only_DEG),
    n_cond2_only = length(cond2_only_DEG),
    n_both_sig = length(both_sig_DEG),
    n_not_significant = length(not_significant),
    n_shared_DEG = length(shared_DEG),
    n_cDEG = length(cDEG),
    n_cDEG_signflip = length(cDEG_signflip),
    n_cDEG_magnitude_only = length(cDEG_magnitude),
    n_cDEG_other = length(cDEG) - length(cDEG_signflip) - length(cDEG_magnitude),
    stringsAsFactors = FALSE
  )

  list(
    TESTED = TESTED,
    DEG_union = DEG_union,
    cond1_only_DEG = cond1_only_DEG,
    cond2_only_DEG = cond2_only_DEG,
    both_sig_DEG = both_sig_DEG,
    not_significant = not_significant,
    shared_DEG = shared_DEG,
    cDEG = cDEG,
    cDEG_signflip = cDEG_signflip,
    cDEG_magnitude = cDEG_magnitude,
    classification_df = classification_df,
    summary_df = summary_df
  )
}

### Run classification ----
out <- classify_mashr_DEGs(mlfsr, pm, cond1, cond2, thresh_lfsr, mag_T = mag_T, eps = eps)

print(out$summary_df)
    contrast lfsr_threshold mag_T n_tested n_DEG_union n_cond1_only
1 urban_vs_rural            0.1     2    16000         808           17
  n_cond2_only n_both_sig n_not_significant n_shared_DEG n_cDEG n_cDEG_signflip
1           70        721             15192          757     51               3
  n_cDEG_magnitude_only n_cDEG_other
1                    48            0
       48

print(table(out$classification_df$DEG_class))
cDEG_magnitude_only       cDEG_signflip     not_significant          shared_DEG
                 48                   3               15192                 757

# Sanity check: every gene is labeled and the classes add up
stopifnot(!anyNA(out$classification_df$DEG_class))
stopifnot(out$summary_df$n_shared_DEG + out$summary_df$n_cDEG == out$summary_df$n_DEG_union)

### Save results ----
# NOTE: file names include "_ratio_T<mag_T>" so these do NOT overwrite the lfsr-only results
# from the other classification script.
stem <- paste0(contrast, "_mashr_", pair, "_DEG_%s_lfsr_", thresh_lfsr, "_ratio_T", mag_T)

write.table(out$summary_df,
            file = file.path(results_dir, paste0(sprintf(stem, "summary"), ".txt")),
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

write.table(out$classification_df,
            file = file.path(results_dir, paste0(sprintf(stem, "classification"), ".txt")),
            col.names = TRUE, row.names = FALSE, quote = FALSE, sep = "\t")

out$contrast <- pair
out$lfsr_threshold <- thresh_lfsr
out$mag_T <- mag_T

save(out, file = file.path(results_dir, paste0(sprintf(stem, "sets"), ".Rd")))

# 6. Plot urban versus rural mashr posterior means
# DEGs classified using condition-specific lfsr significance
# 7/20/2026 SN

analysis <- PREFIX
lfsr_thresh <- THRESH_LFSR
out_format <- "png"
png_dpi <- 300

theme_clean <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      axis.text.x = element_text(angle = 35, hjust = 1),
      plot.title = element_text(face = "bold"),
      legend.title = element_blank()
    )
}

plots_dir <- file.path(results_dir, "plots")
dir.create(plots_dir, showWarnings = FALSE, recursive = TRUE)

rd_path <- file.path(results_dir, paste0(analysis, "_mashr_", pair, "_DEG_sets_lfsr_", lfsr_thresh, ".Rd"))

if (!file.exists(rd_path)) {
  stop("Could not find: ", rd_path)
}

load(rd_path)

post_mean <- fread(file.path(mashR_dir, "output/posterior_mean/posterior_mean_mashr_all.txt.gz"), data.table = FALSE)
rownames(post_mean) <- post_mean[, 1]
post_mean <- post_mean[, -1, drop = FALSE]

cols <- read.table(file.path(mashR_dir, paste0(analysis, "_cASE-colnames.txt")), stringsAsFactors = FALSE)[, 1]
colnames(post_mean) <- gsub("[.]", "-", cols)

stopifnot(cond1 %in% colnames(post_mean), cond2 %in% colnames(post_mean))

TESTED <- intersect(out$TESTED, rownames(post_mean))

plot_df <- data.frame(
  identifier = TESTED,
  mean_rural = post_mean[TESTED, cond1],
  mean_urban = post_mean[TESTED, cond2],
  class = "not significant",
  stringsAsFactors = FALSE
)

plot_df$class[plot_df$identifier %in% out$cond1_only_DEG] <- "rural-specific"
plot_df$class[plot_df$identifier %in% out$cond2_only_DEG] <- "urban-specific"
plot_df$class[plot_df$identifier %in% out$shared_DEG] <- "shared"

plot_df <- plot_df[is.finite(plot_df$mean_rural) & is.finite(plot_df$mean_urban), ]

plot_df$class <- factor(
  plot_df$class,
  levels = c("not significant", "shared", "rural-specific", "urban-specific")
)

print(table(plot_df$class))

p <- ggplot(plot_df, aes(x = mean_rural, y = mean_urban, color = class, alpha = class)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  geom_hline(yintercept = 0, linewidth = 0.5) +
  geom_vline(xintercept = 0, linewidth = 0.5) +
  geom_point(size = 0.8) +
  scale_color_manual(values = c(
    "not significant" = "gray",
    "shared" = "#08519c",
    "rural-specific" = "#68a691",
    "urban-specific" = "#9984d4"
  )) +
  scale_alpha_manual(values = c(
    "not significant" = 0.25,
    "shared" = 0.8,
    "rural-specific" = 0.9,
    "urban-specific" = 0.9
  )) +
  labs(
    title = paste0("Posterior mean expression: urban vs rural"),
    subtitle = paste0("DEG classification based on lfsr < ", lfsr_thresh),
    x = "Posterior mean log fold change (rural vs control)",
    y = "Posterior mean log fold change (urban vs control)",
    color = "",
    alpha = ""
  ) +
  theme_classic()

print(p)

ggsave(
  file.path(plots_dir, paste0("scatter_posterior_mean_", pair, "_DEG_lfsr_", lfsr_thresh, ".", out_format)),
  plot = p,
  width = 7,
  height = 6,
  dpi = png_dpi
)

# Total least squares slope (urban ~ rural, through the origin)
fit <- tls(mean_urban  ~ mean_rural - 1, data=plot_df, method = "normal")
summary(fit)

fit$coefficient
# Output (previous run): 1.189151

fit$confidence.interval
# Output (previous run): 2.5% = 1.184953, 97.5% = 1.19335

tls_slope <- as.numeric(fit$coefficient)
tls_ci <- fit$confidence.interval[1, ]

tls_label <- paste0(
    "TLS slope = ", signif(tls_slope, 3),
    "\n95% CI: [",
    signif(tls_ci[1], 3), ", ",
    signif(tls_ci[2], 3), "]"
)

p <- ggplot(plot_df, aes(x = mean_rural, y = mean_urban, color = class, alpha = class)) +
  geom_hline(yintercept = 0, linewidth = 0.25) +
  geom_vline(xintercept = 0, linewidth = 0.25) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_abline(slope = tls_slope, intercept = 0, color = "#D55E00", linewidth = 0.9) +
  geom_point(size = 1) +
  scale_color_manual(values = c(
    "not significant" = "gray",
    "shared" = "#08519c",
    "rural-specific" = "#68a691",
    "urban-specific" = "#9984d4"
  )) +
  scale_alpha_manual(values = c(
    "not significant" = 0.25,
    "shared" = 0.8,
    "rural-specific" = 0.9,
    "urban-specific" = 0.9
  )) +
  annotate(
        "text",
        x = 0,
        y = min(plot_df$mean_urban),
        label = tls_label,
        size = 5,
        colour = "#D55E00"
    ) +
  labs(
    title = paste0("Posterior mean expression: urban vs rural"),
    subtitle = paste0("DEG classification based on lfsr < ", lfsr_thresh),
    x = "Posterior mean log fold change (rural vs control)",
    y = "Posterior mean log fold change (urban vs control)",
    color = "",
    alpha = ""
  ) +
   coord_fixed(
        ratio = 1,
        xlim = c(-1.5, 1.5),
        ylim = c(-1.5, 1.5)
    ) +
  theme_clean()

print(p)

ggsave(
  file.path(plots_dir, paste0("TLS_slope_scatter_posterior_mean_", pair, "_DEG_lfsr_", lfsr_thresh, ".", out_format)),
  plot = p,
  width = 7,
  height = 6,
  dpi = png_dpi
)


# Save session info with the results for reproducibility
writeLines(capture.output(sessionInfo()), file.path(outDir, paste0(PREFIX, "_sessionInfo.txt")))
cat("Done. All results are in:", outDir, "\n")
