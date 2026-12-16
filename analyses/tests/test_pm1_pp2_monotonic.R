# Regression check for the PM1/PP2 rule in classify_acmg() (engine 1.2.14).
#
# On 1.2.13, 657 benchmark variants (656 KCNH2, 1 CASR) carrying
# PM1 + PM2 + PP2 + PP3_strong with a ClinVar-hotspot PM1 scored 5 points in
# Pass-Full and 6 in Pass-Blind: withholding PM1 restored the PP2 point that
# the PM1/PP2 rule had removed, while the PM1 + PP3 cap had already absorbed
# PM1. Withholding evidence must never raise a score.
#
# Run from project root: Rscript analyses/tests/test_pm1_pp2_monotonic.R
#   optional arg: a harness run directory, to re-score every saved tag set.

src <- readLines("server.R", warn = FALSE)
grab <- function(start_pat, end_pat) {
  i <- grep(start_pat, src)[1]
  j <- i - 1 + grep(end_pat, src[i:length(src)])[1]
  paste(src[i:j], collapse = "\n")
}
source("analyses/lib/clinvar_blind.R")
eval(parse(text = grab("^ACMG_TAG_PTS <- c\\(", "^\\)")))
eval(parse(text = grab("^PP1_PP4_CAP <- ", "^PP1_PP4_CAP <- ")))
eval(parse(text = grab("^PM1_PP3_CAP <- ", "^PM1_PP3_CAP <- ")))
eval(parse(text = grab("^classify_acmg <- function\\(tags_vec", "^\\}")))

fails <- 0L
check <- function(ok, msg) {
  cat(sprintf("  [%s] %s\n", if (ok) "ok" else "FAIL", msg))
  if (!ok) fails <<- fails + 1L
}

# 1. The exact tag set of the 657 variants.
full  <- classify_acmg(c("PM1", "PM2", "PP2", "PP3_strong"))
blind <- classify_acmg(strip_clinvar_tags(c("PM1", "PM2", "PP2", "PP3_strong"), "clinvar_hotspot"))
check(blind$pts == 6L, "Pass-Blind scores PM2 + PP2 + PP3_strong at 6")
check(full$pts == 6L && identical(as.character(full$classification), "Likely Pathogenic"),
      "Pass-Full is not below Pass-Blind (6 pts, Likely Pathogenic; was 5, VUS-High)")

# 2. The rule still removes PP2 where PM1 adds more than PP2 would.
check(classify_acmg(c("PM1", "PM2", "PP2", "PP3_moderate"))$pts == 5L,
      "PM1 + PP3_moderate: PP2 still dropped (5, not 6)")
check(classify_acmg(c("PM1", "PM2", "PP2"))$pts == 3L, "PM1 without PP3: PP2 still dropped (3, not 4)")

# 3. Exhaustive: removing any PM1 tag never raises the score.
pm1s <- c("PM1", "PM1_strong", "PM1_supporting")
pp3s <- intersect(c("PP3", "PP3_moderate", "PP3_moderate_plus", "PP3_strong"), names(ACMG_TAG_PTS))
others <- list(character(0), "PM2", "PP2", c("PM2", "PP2"), c("PM2", "PP2", "PM5"), c("PP2", "BP4"), c("PP2", "BS1"))
bad <- 0L
for (p in pm1s) for (q in c(list(character(0)), as.list(pp3s))) for (o in others) {
  t <- c(p, q, o)
  if (classify_acmg(setdiff(t, p))$pts > classify_acmg(t)$pts) bad <- bad + 1L
}
check(bad == 0L, "no PM1 strength x PP3 strength x background where dropping PM1 raises the score")

# 4. Optional: every saved tag set of a benchmark run, Full re-scored against Blind.
run <- commandArgs(trailingOnly = TRUE)[1]
if (!is.na(run)) {
  n <- 0L; over <- 0L
  for (f in list.files(file.path(run, "classifications"), "__dual\\.tsv$", full.names = TRUE)) {
    d <- unique(read.delim(f, quote = "", stringsAsFactors = FALSE)[, c("tags_full", "tags_blind")])
    for (k in seq_len(nrow(d))) {
      n <- n + 1L
      if (classify_acmg(strsplit(d$tags_blind[k], ",")[[1]])$pts >
          classify_acmg(strsplit(d$tags_full[k],  ",")[[1]])$pts) over <- over + 1L
    }
  }
  check(over == 0L, sprintf("%d distinct tag-set pairs in %s: Blind never above Full", n, run))
}

if (fails > 0L) { cat(sprintf("\n%d check(s) failed\n", fails)); quit(status = 1L) }
cat("\nall checks passed\n")
