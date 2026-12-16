#!/usr/bin/env Rscript
# MDS likelihood ratios: interval method, gene clustering, and dependence on AlphaMissense.
#
# Inputs are the gene-keyed per-variant tables written by 24_clinvar_mds_lr.R:
#   Rscript analyses/24_clinvar_mds_lr.R --out=analyses/tmp/clinvar/clinvar_mds_2star_keyed.rds
#   Rscript analyses/24_clinvar_mds_lr.R --in=analyses/tmp/clinvar/clinvar_missense_1star.tsv \
#           --review=single --out=analyses/tmp/clinvar/clinvar_mds_1star_only_keyed.rds
#
# Reports, for each set:
#   1. LR+ at each threshold with a log-scale (Katz) 95% interval and a gene-clustered
#      bootstrap percentile interval (genes resampled with replacement).
#   2. LR+ of MDS <= -4 within AlphaMissense strata cut at the calibrated PP3 intervals
#      the engine uses (0.792, 0.906, 0.972), i.e. the evidence MDS adds given PP3.
#   3. Spearman correlation of MDS with AlphaMissense, and the odds ratio of MDS <= -4
#      in a logistic model that already holds logit(AlphaMissense).
# The gnomAD-common test set has no gene key, so it gets the Katz interval only.
#
#   Rscript analyses/27_mds_lr_dependence.R
suppressMessages(library(data.table))
set.seed(20261214)
B_REPS <- 2000L
THR <- c(-4, -6, -8, -10, -12)
AM_GZ <- "analyses/tmp/AlphaMissense_aa_substitutions.tsv.gz"
SETS <- c("2-star calibration" = "analyses/tmp/clinvar/clinvar_mds_2star_keyed.rds",
          "1-star only"        = "analyses/tmp/clinvar/clinvar_mds_1star_only_keyed.rds")

katz <- function(tp, nP, fp, nB) {
  if (tp == 0 || fp == 0) return(c(NA, NA, NA))
  lr <- (tp / nP) / (fp / nB); se <- sqrt(1 / tp - 1 / nP + 1 / fp - 1 / nB)
  c(lr, exp(log(lr) - 1.96 * se), exp(log(lr) + 1.96 * se))
}
lr_of <- function(d, t) katz(sum(d$cls == 1 & d$mds <= t), sum(d$cls == 1),
                            sum(d$cls == 0 & d$mds <= t), sum(d$cls == 0))

gm <- fread("analyses/derived/gene_mane.tsv")
acc_of <- setNames(gm$uniprot_id, gm$gene_name)
dat <- lapply(SETS, function(f) { d <- readRDS(f); d[, acc := acc_of[gene]]; d[, pv := paste0(wt, pos, mut)]; d })
stopifnot(all(sapply(dat, function(d) all(c("gene", "mds", "cls") %in% names(d)))))

# AlphaMissense rows for the proteins in either set only (the full table is ~216 M rows)
ids <- tempfile(); writeLines(unique(unlist(lapply(dat, function(d) d$acc[!is.na(d$acc)]))), ids)
am <- fread(cmd = sprintf("zcat %s | awk -F'\\t' 'NR==FNR{k[$1];next} ($1 in k)' %s -", shQuote(AM_GZ), shQuote(ids)),
            header = FALSE, col.names = c("acc", "pv", "am", "am_class"))
stopifnot(nrow(am) > 0)
am <- unique(am, by = c("acc", "pv"))

for (nm in names(dat)) {
  d <- merge(dat[[nm]], am[, .(acc, pv, am)], by = c("acc", "pv"), all.x = TRUE)
  cat(sprintf("\n===== %s: n=%d (P=%d B=%d), genes=%d, AlphaMissense matched %d (%.1f%%)\n", nm, nrow(d),
              sum(d$cls == 1), sum(d$cls == 0), uniqueN(d$gene), sum(!is.na(d$am)), 100 * mean(!is.na(d$am))))

  # 1. intervals
  genes <- unique(d$gene); idx <- split(seq_len(nrow(d)), d$gene)
  boot <- replicate(B_REPS, {
    b <- d[unlist(idx[sample(genes, length(genes), replace = TRUE)], use.names = FALSE)]
    sapply(THR, function(t) lr_of(b, t)[1])
  })
  cat(sprintf("%-9s %7s  %-13s %-22s\n", "thresh", "LR+", "Katz 95%", "gene-clustered bootstrap 95%"))
  for (i in seq_along(THR)) {
    k <- lr_of(d, THR[i]); q <- quantile(boot[i, ], c(.025, .975), na.rm = TRUE)
    cat(sprintf("MDS<=%-4d %7.1f  %5.1f-%-7.1f %5.1f-%-6.1f (NA reps %d)\n", THR[i], k[1], k[2], k[3], q[1], q[2],
                sum(is.na(boot[i, ]))))
  }

  # 2. LR+ of MDS <= -4 within AlphaMissense PP3 strata
  a <- d[!is.na(am)]
  a[, stratum := cut(am, c(-Inf, 0.792, 0.906, 0.972, Inf), right = FALSE,
                     labels = c("below Supporting (<0.792)", "Supporting (0.792-0.905)",
                                "Moderate (0.906-0.971)", "above Moderate (>=0.972)"))]
  cat(sprintf("%-28s %6s %6s %6s %6s %6s  %s\n", "AlphaMissense stratum", "nP", "nB", "sens", "fpr", "LR+", "Katz 95%"))
  for (s in levels(a$stratum)) {
    x <- a[stratum == s]; k <- lr_of(x, -4)
    cat(sprintf("%-28s %6d %6d %6.3f %6.3f %6.1f  %.1f-%.1f\n", s, sum(x$cls == 1), sum(x$cls == 0),
                mean(x[cls == 1]$mds <= -4), mean(x[cls == 0]$mds <= -4), k[1], k[2], k[3]))
  }
  k <- lr_of(a, -4); cat(sprintf("%-28s %6d %6d %13s %6.1f  %.1f-%.1f\n", "all with AlphaMissense", sum(a$cls == 1), sum(a$cls == 0), "", k[1], k[2], k[3]))

  # 3. correlation and adjusted odds ratio
  ct <- suppressWarnings(cor.test(a$mds, a$am, method = "spearman"))
  cat(sprintf("Spearman rho(MDS, AlphaMissense) = %.3f\n", ct$estimate))
  a[, aml := qlogis(pmin(pmax(am, 1e-4), 1 - 1e-4))][, flag := as.integer(mds <= -4)]
  for (f in c("cls ~ flag", "cls ~ aml + flag")) {
    m <- glm(as.formula(f), binomial, a); co <- summary(m)$coefficients["flag", ]
    cat(sprintf("logistic %-18s OR(MDS<=-4) = %.2f (%.2f-%.2f)\n", f, exp(co[1]), exp(co[1] - 1.96 * co[2]), exp(co[1] + 1.96 * co[2])))
  }
}

# gnomAD-common test set: Katz interval only (table carries no gene key).
# pfes_mds.rds holds scores on the superseded table scale; 1.072776 is the rescale that
# pfes_mds_lr_quantfix.log applied, and the tail counts below must reproduce that log.
pf <- readRDS("analyses/tmp/pfes/pfes_mds.rds"); pf[, mds := mds * 1.072776]
P <- pf[cls == 1]; G <- pf[cls == 0 & src == "gnomAD"]
stopifnot(nrow(P) == 29113, nrow(G) == 11311, sum(G$mds <= -4) == 1195, sum(G$mds <= -12) == 27)
cat(sprintf("\n===== gnomAD-common controls: P=%d B=%d\n", nrow(P), nrow(G)))
for (t in THR) { k <- katz(sum(P$mds <= t), nrow(P), sum(G$mds <= t), nrow(G)); cat(sprintf("MDS<=%-4d %7.1f  Katz %.1f-%.1f\n", t, k[1], k[2], k[3])) }
cat("done\n")
