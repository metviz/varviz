#!/usr/bin/env Rscript
# LR+ of MDS <= -4 within the computational-evidence category the engine itself
# assigned (PP3 strength or BP4, read from the saved tag sets), on a labelled
# harness run. Script 27 stratified by AlphaMissense score intervals, which is
# only a proxy for PP3: the engine's PP3 also uses REVEL, the meta-predictors,
# conservation and per-gene expert-panel cutoffs.
#
# usage: Rscript analyses/28_mds_lr_by_engine_pp3.R <run_dir> <universe.tsv> [check_run_dir] [alphamissense.tsv.gz] [mane_canonical_map.tsv]
#   run_dir        harness output holding classifications/*__dual.tsv
#   universe.tsv   gene, p_notation, label (the truth label of each variant)
#   check_run_dir  optional run with master/*__master.tsv; its stored MDS_Score
#                  is compared with the value recomputed here
#   mane map       optional output of 29_mane_canonical_map.py; adds MDS looked up
#                  after moving MANE positions onto canonical numbering
#   alphamissense  optional AlphaMissense_aa_substitutions.tsv.gz; adds strata for
#                  variants with and without a published AlphaMissense score
suppressMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 2) stop("usage: 28_mds_lr_by_engine_pp3.R <run_dir> <universe.tsv> [check_run_dir]")
THR <- -4; REPS <- 2000; set.seed(20261214)

source("analyses/lib/pssm_lookup.R")
tbl <- pssm_table_load("data/pfam_pssm_human.rds")
mp <- as.data.table(tbl$map)[, .(id = as.character(id), residue, family = as.character(family), column)]
setkey(mp, id, residue)
ae <- fread("analyses/tmp/mane/uniprot_acc_entry.tsv"); gm <- fread("analyses/derived/gene_mane.tsv")
entry_of <- setNames(ae$entry, ae$accession)[setNames(gm$uniprot_id, gm$gene_name)]
names(entry_of) <- gm$gene_name
acc_of <- setNames(gm$uniprot_id, gm$gene_name)
am <- NULL
if (length(a) >= 4) {   # published per-protein table, the source the engine reads first
  ids <- tempfile(); writeLines(unique(na.omit(gm$uniprot_id)), ids)
  am <- fread(cmd = sprintf("zcat %s | awk -F'\\t' 'NR==FNR{k[$1];next} ($1 in k)' %s -", shQuote(a[4]), shQuote(ids)),
              header = FALSE, col.names = c("acc", "pv", "am", "am_class"))
  stopifnot(nrow(am) > 0); am <- unique(am, by = c("acc", "pv")); setkey(am, acc, pv)
}
has_am <- function(gene, p) !is.na(am[.(unname(acc_of[gene]), sub("^p\\.", "", p))]$am)

# Same value the engine stores in MDS_Score: most-disfavoured delta across the
# residue's Pfam families (pssm_delta), NA outside a domain.
REMAP <- NULL   # data.table gene, mane_pos, canon_pos, aa; set only for the remapped pass
mds_of <- function(gene, p) {
  m <- regmatches(p, regexec("^p\\.([A-Z])([0-9]+)([A-Z])$", p))
  vapply(seq_along(p), function(i) {
    x <- m[[i]]; e <- entry_of[[gene[i]]]
    if (length(x) != 4 || is.null(e) || is.na(e)) return(NA_real_)
    pos <- as.integer(x[3])
    if (!is.null(REMAP) && gene[i] %in% REMAP$gene) {   # no aligned identical residue -> no MDS
      gi <- gene[i]   # not gene[i] inside [: REMAP has a gene column and data.table would read that
      r <- REMAP[.(gi, pos), nomatch = 0L]
      if (!nrow(r) || r$aa != x[2]) return(NA_real_)
      pos <- r$canon_pos
    }
    s <- mp[.(e, pos), nomatch = 0L]
    if (!nrow(s)) return(NA_real_)
    d <- vapply(seq_len(nrow(s)), function(k) {
      M <- tbl$pssm[[s$family[k]]]
      if (is.null(M) || s$column[k] > nrow(M) || !all(c(x[2], x[4]) %in% colnames(M))) return(NA_real_)
      .pssm_dequant(M[s$column[k], x[4]], tbl) - .pssm_dequant(M[s$column[k], x[2]], tbl)
    }, numeric(1))
    if (all(is.na(d))) NA_real_ else min(d, na.rm = TRUE)
  }, numeric(1))
}

if (length(a) >= 3) {   # self-check against a run that stored MDS_Score
  ck <- rbindlist(lapply(list.files(file.path(a[3], "master"), "__master\\.tsv$", full.names = TRUE), function(f)
    fread(f, sep = "\t", quote = "", select = c("gene", "Variant", "MDS_Score", "AM_Score"), colClasses = "character")))
  ck <- ck[sample(.N, min(.N, 3000))]
  ck[, mine := round(mds_of(gene, Variant), 2)][, theirs := suppressWarnings(as.numeric(MDS_Score))]
  bad <- ck[xor(is.na(mine), is.na(theirs)) | (!is.na(mine) & abs(mine - theirs) > 0.011)]
  cat(sprintf("self-check vs stored MDS_Score: %d sampled, %d with a stored score, %d disagree\n",
              nrow(ck), sum(!is.na(ck$theirs)), nrow(bad)))
  if (nrow(bad)) { print(head(bad, 10)); stop("recomputed MDS does not match the engine's stored MDS_Score") }
  if (!is.null(am)) {   # reported, not fatal: the engine can fall back to another source
    ck[, a_mine := has_am(gene, Variant)][, a_theirs := !is.na(suppressWarnings(as.numeric(AM_Score)))]
    cat("AlphaMissense presence, table (rows) vs engine AM_Score (cols):\n"); print(table(table = ck$a_mine, engine = ck$a_theirs))
  }
}

d <- rbindlist(lapply(list.files(file.path(a[1], "classifications"), "__dual\\.tsv$", full.names = TRUE),
                      fread, sep = "\t", quote = "", colClasses = "character"))
u <- fread(a[2], sep = "\t", quote = "", colClasses = "character")[, .(gene, p_notation, label)]
n0 <- nrow(d); d <- merge(d, unique(u), by = c("gene", "p_notation"))
cat(sprintf("run rows %d, with a truth label %d\n", n0, nrow(d)))
d[, cls := fifelse(grepl("pathogenic", label, ignore.case = TRUE) & !grepl("conflict", label, ignore.case = TRUE), "P",
           fifelse(grepl("benign", label, ignore.case = TRUE), "B", NA_character_))]
cat("labels:\n"); print(d[, .N, by = .(label, cls)][order(-N)])
d <- d[!is.na(cls)]
tg <- strsplit(gsub(" ", "", d$tags_full), ",")
has <- function(pat) vapply(tg, function(t) any(grepl(pat, t)), logical(1))
d[, comp := fifelse(has("^PP3_strong"), "PP3 Strong", fifelse(has("^PP3_moderate"), "PP3 Moderate",
            fifelse(has("^PP3"), "PP3 Supporting", fifelse(has("^BP4"), "BP4", "neither PP3 nor BP4"))))]
cat("PP3/BP4 tags seen:\n"); print(sort(table(unlist(lapply(tg, grep, pattern = "^(PP3|BP4)", value = TRUE))), decreasing = TRUE))
d[, mds := mds_of(gene, p_notation)]
cat(sprintf("P/LP or B/LB: %d (P=%d B=%d); with an MDS (inside a Pfam domain): %d (P=%d B=%d), genes=%d\n",
            nrow(d), sum(d$cls == "P"), sum(d$cls == "B"), sum(!is.na(d$mds)),
            sum(!is.na(d$mds) & d$cls == "P"), sum(!is.na(d$mds) & d$cls == "B"), uniqueN(d[!is.na(mds)]$gene)))
dall <- copy(d)
d <- d[!is.na(mds)][, flag := mds <= THR]

lr <- function(x) { nP <- sum(x$cls == "P"); nB <- sum(x$cls == "B")
  tp <- sum(x$flag & x$cls == "P"); fp <- sum(x$flag & x$cls == "B")
  c(nP = nP, nB = nB, tp = tp, fp = fp, lr = if (nP && nB && fp) (tp / nP) / (fp / nB) else NA_real_) }
katz <- function(r) { if (is.na(r[["lr"]]) || !r[["tp"]]) return(c(NA, NA))
  se <- sqrt(1 / r[["tp"]] - 1 / r[["nP"]] + 1 / r[["fp"]] - 1 / r[["nB"]]); r[["lr"]] * exp(c(-1, 1) * 1.96 * se) }
boot <- function(x) { g <- split(seq_len(nrow(x)), x$gene)
  b <- replicate(REPS, lr(x[unlist(g[sample(length(g), replace = TRUE)], use.names = FALSE)])[["lr"]])
  c(quantile(b, c(.025, .975), na.rm = TRUE), na = sum(is.na(b))) }
row <- function(lab, x) { r <- lr(x); k <- katz(r); b <- if (is.na(r[["lr"]])) c(NA, NA, NA) else boot(x)
  cat(sprintf("%-22s %5d %5d  %4d/%-5d %5.3f  %4d/%-5d %5.3f  %5s  %-10s %-10s %s\n", lab, r[["nP"]], r[["nB"]],
      r[["tp"]], r[["nP"]], r[["tp"]] / r[["nP"]], r[["fp"]], r[["nB"]], if (r[["nB"]]) r[["fp"]] / r[["nB"]] else NA,
      if (is.na(r[["lr"]])) "NA" else sprintf("%.1f", r[["lr"]]),
      if (is.na(k[1])) "NA" else sprintf("%.1f-%.1f", k[1], k[2]),
      if (is.na(b[1])) "NA" else sprintf("%.1f-%.1f", b[1], b[2]),
      if (is.na(b[3])) "" else sprintf("(NA reps %d, genes %d)", b[3], uniqueN(x$gene)))) }
cat(sprintf("\nMDS <= %g by engine-assigned computational evidence\n%-22s %5s %5s  %-10s %5s  %-10s %5s  %5s  %-10s %-10s\n",
            THR, "stratum", "nP", "nB", "P flagged", "sens", "B flagged", "fpr", "LR+", "Katz 95%", "gene-boot 95%"))
for (s in c("neither PP3 nor BP4", "BP4", "PP3 Supporting", "PP3 Moderate", "PP3 Strong")) row(s, d[comp == s])
row("any PP3", d[grepl("^PP3", comp)])
row("no PP3 (neither + BP4)", d[!grepl("^PP3", comp)])
row("all", d)
# Variants are named on the MANE protein; MDS is looked up on the UniProt canonical
# isoform. Where the two number differently the lookup can land on another residue.
d[, num_ok := gm$numbering_ok[match(gene, gm$gene_name)] %in% TRUE]
cat(sprintf("\nMANE and UniProt canonical numbering agree: %d variants in %d genes; differ or unknown: %d in %d genes\n",
            sum(d$num_ok), uniqueN(d[num_ok == TRUE]$gene), sum(!d$num_ok), uniqueN(d[num_ok == FALSE]$gene)))
row("numbering agrees", d[num_ok == TRUE]); row("numbering differs", d[num_ok == FALSE])
for (s in c("neither PP3 nor BP4", "PP3 Supporting", "PP3 Moderate")) row(paste(s, "| agrees"), d[num_ok == TRUE & comp == s])
if (length(a) >= 5) {
  REMAP <- fread(a[5]); setkey(REMAP, gene, mane_pos)
  x <- copy(dall)[, old := mds][, mds := mds_of(gene, p_notation)]
  w <- x[gene %in% REMAP$gene]; pp <- as.integer(gsub("\\D", "", w$p_notation))
  cat(sprintf("\nremap: %d labelled variants in %d remapped genes; wild-type matches the MANE residue for %d; MDS before %d, after %d, changed %d\n",
              nrow(w), uniqueN(w$gene), sum(REMAP[.(w$gene, pp)]$aa == substr(w$p_notation, 3, 3), na.rm = TRUE),
              sum(!is.na(w$old)), sum(!is.na(w$mds)), sum(!is.na(w$old) & !is.na(w$mds) & abs(w$old - w$mds) > 1e-9)))
  x <- x[!is.na(mds)][, flag := mds <= THR]
  cat("after remapping to canonical numbering:\n")
  row("remapped genes only", x[gene %in% REMAP$gene])
  for (s in c("neither PP3 nor BP4", "BP4", "PP3 Supporting", "PP3 Moderate", "PP3 Strong")) row(s, x[comp == s])
  row("any PP3", x[grepl("^PP3", comp)]); row("no PP3 (neither + BP4)", x[!grepl("^PP3", comp)]); row("all", x)
  REMAP <- NULL
}
if (!is.null(am)) {
  d[, amp := has_am(gene, p_notation)]
  cat(sprintf("\nAlphaMissense score in the published table: %d present, %d missing\n", sum(d$amp), sum(!d$amp)))
  row("AlphaMissense present", d[amp == TRUE]); row("AlphaMissense missing", d[amp == FALSE])
  cat("missing by engine category:\n"); print(d[amp == FALSE, .N, by = .(comp, cls)][order(comp, cls)])
  cat("missing by gene (top 15):\n"); print(head(d[amp == FALSE, .N, by = gene][order(-N)], 15))
}
cat("done\n")
