# REVEL backfill when dbNSFP carries no REVEL for the row. Run from the repo root:
#   Rscript analyses/tests/test_revel_backfill.R
suppressPackageStartupMessages(library(data.table))
source("analyses/lib/local_predictors.R")
rv <- data.table(grch38_pos = c(100L, 100L), ref = c("T", "T"), alt = c("A", "G"), REVEL = c(0.9, 0.1))
setkey(rv, grch38_pos, ref, alt); attr(rv, "revel_chrom") <- "2"
hit <- function(revel, alt = "A") structure(locus = list(pos = "100", ref = "T", alt = alt), list(
                                       dbnsfp = list(revel = list(score = revel), sift = list(score = 0.2))))
ok <- TRUE
chk <- function(label, got, want) { pass <- isTRUE(all.equal(got, want)); ok <<- ok && pass
  cat(sprintf("%s  %s\n", if (pass) "PASS" else "FAIL", label)) }
chk("empty REVEL filled from the REVEL file", backfill_revel(hit(NA_real_), rv, "2")$dbnsfp$revel$score, 0.9)
chk("alt allele respected", backfill_revel(hit(NA_real_, "G"), rv, "2")$dbnsfp$revel$score, 0.1)
chk("existing REVEL kept", backfill_revel(hit(0.5), rv, "2")$dbnsfp$revel$score, 0.5)
chk("no REVEL row -> stays NA", is.na(backfill_revel(hit(NA_real_, "C"), rv, "2")$dbnsfp$revel$score), TRUE)
chk("other predictors untouched", backfill_revel(hit(NA_real_), rv, "2")$dbnsfp$sift$score, 0.2)
chk("no REVEL table -> unchanged", is.na(backfill_revel(hit(NA_real_), NULL, "2")$dbnsfp$revel$score), TRUE)
if (!ok) quit(status = 1)
cat("all passed\n")
