# =========================================================================
# Pre/post-admixture selection detection in Ethiopian populations (AdaptMix)
#
# Analysis, visualisation and validation scripts from my MSc dissertation
# (University College London, 2024).
#
# The AdaptMix software itself (Mendoza-Revilla et al. 2022) was run on a
# university HPC; this script processes and visualises its output.
#
# NOTE: this is a cleaned, representative version. The full analysis repeated
# the data-loading and plotting patterns below across ~20 parameter
# combinations (surrogate populations, MAF-binned drift settings, minimum
# allele-frequency shift). The raw AdaptMix output files are not included,
# so this script is a record of the analysis rather than a self-contained
# pipeline.
# =========================================================================

library(ggplot2)
library(viridisLite)
library(ggpubr)
library(tidyr)

# -------------------------------------------------------------------------
# 1. Load AdaptMix output
# -------------------------------------------------------------------------
# Each AdaptMix run writes an output table with, among other columns, the
# log10 p-value for selection at each SNP. Output files have two header rows,
# which are stripped before the columns are named and coerced to numeric.
#
# Representative example (repeated for each parameter setting):

BPY <- read.delim("BPY_output.txt", header = FALSE, sep = "")
BPY1 <- BPY[-(1:2), ]              # drop the two header rows
colnames(BPY1) <- BPY1[1, ]        # first remaining row holds column names
BPY1 <- BPY1[-1, ]
BPY1[] <- lapply(BPY1, as.numeric)

# Some runs carried trailing annotation columns, which were dropped, e.g.:
# BPY_newMAF1 <- BPY_newMAF1[, -c((ncol(BPY_newMAF1) - 12 + 1):ncol(BPY_newMAF1))]

# -------------------------------------------------------------------------
# 2. Filter SNPs passing the significance threshold
# -------------------------------------------------------------------------
sig_threshold <- -log10(1.9e-7)   # genome-wide significance threshold

selected <- BPY1[BPY1$log10.pval.target.1 > sig_threshold, ]
selected <- selected[order(selected$log10.pval.target.1, decreasing = TRUE), ]
nrow(selected)

# -------------------------------------------------------------------------
# 3. Independent FST-style validation
# -------------------------------------------------------------------------
# AdaptMix reports an expected allele frequency in the target population
# (motaEST) and observed frequencies in the surrogates (obs.Surr). We compare
# the two with an FST-style statistic to validate candidate selection signals
# independently of the AdaptMix likelihood.

FST_cal <- function(motaEST, n.Surr, obs.Surr, ESS_mota) {
  FST <- c()
  for (i in 1:length(motaEST)) {
    c    <- ESS_mota + n.Surr[i]
    c1   <- 0.5
    c2   <- 0.5
    p1   <- obs.Surr[i] / n.Surr[i]
    p2   <- motaEST[i]
    p    <- c1 * p1 + c2 * p2
    FST[i] <- (c1 * (p1 - p)^2 + c2 * (p2 - p)^2) / (p * (1 - p))
  }
  print(FST)
}

# Example call:
# SPB        <- read.delim("EthiopiaAdaptMixAnalysis_SPB.allelefreqEST.txt", header = TRUE)
# SPB_idfile <- read.delim("EthiopiaAdaptMixAnalysis_Sandawe_Palestinian_Buganda.idfile.txt", header = FALSE)
# SPB_idfile <- SPB_idfile[SPB_idfile[, 2] == "Ethiopia_allclusters", ]
# ESS_mota    <- length(SPB_idfile[, 3]) * 2
# FST_SPB     <- FST_cal(motaEST = SPB$Mota.est.Ethiopia_allclusters,
#                        n.Surr  = SPB$n.Sandawe,
#                        obs.Surr = SPB$obs.Sandawe,
#                        ESS_mota = ESS_mota)

# -------------------------------------------------------------------------
# 4. Compare p-values across parameter settings
# -------------------------------------------------------------------------
# To assess how sensitive the selection signals were to parameter choices,
# -log10 p-values from two settings were plotted against each other, coloured
# by expected allele frequency. This block was repeated across settings.

# color_bins <- cut(exp_freq, breaks = seq(0, 0.1, 0.005))
# df <- data.frame(x = setting1$log10.pval.target.1,
#                  y = setting2$log10.pval.target.1,
#                  color_bins = as.character(color_bins))
#
# ggplot(df, aes(x, y, color = color_bins)) +
#   geom_point() +
#   geom_abline(intercept = 0, slope = 1, color = "red") +
#   scale_color_manual(values = custom_palette2) +
#   labs(x = "setting 1 (-log10 p)",
#        y = "setting 2 (-log10 p)",
#        color = "expected freq.")
