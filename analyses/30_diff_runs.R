#!/usr/bin/env Rscript
# What moved between two harness runs of the same variants: tags, PM1 pathway and
# the final call in each pass, for the genes present in both runs.
# usage: Rscript analyses/30_diff_runs.R <old_run_dir> <new_run_dir> [universe.tsv]
#   universe.tsv (gene, p_notation, label) adds the truth label to the moved calls
suppressMessages(library(data.table))
a <- commandArgs(trailingOnly = TRUE); stopifnot(length(a) >= 2)
rd <- function(d, genes = NULL) { f <- list.files(file.path(d, "classifications"), "__dual\\.tsv$", full.names = TRUE)
  if (!is.null(genes)) f <- f[sub("__dual\\.tsv$", "", basename(f)) %in% genes]
  rbindlist(lapply(f, fread, sep = "\t", quote = "", colClasses = "character", na.strings = NULL)) }
new <- rd(a[2]); old <- rd(a[1], unique(new$gene))
norm <- function(x) vapply(strsplit(gsub(" ", "", x), ","), function(t) paste(sort(t), collapse = ","), "")
for (d in list(old, new)) for (c in c("tags_full", "tags_blind")) set(d, j = c, value = norm(d[[c]]))
stopifnot(!anyDuplicated(old[, .(gene, p_notation)]), !anyDuplicated(new[, .(gene, p_notation)]))
m <- merge(old, new, by = c("gene", "p_notation"), suffixes = c(".old", ".new"))
cat(sprintf("old rows %d, new rows %d, matched %d (genes %d)\n", nrow(old), nrow(new), nrow(m), uniqueN(m$gene)))
stopifnot(nrow(m) == nrow(new), nrow(m) == nrow(old))
ch <- function(c) m[[paste0(c, ".old")]] != m[[paste0(c, ".new")]]
cols <- c("pm1_pathway", "tags_full", "tags_blind", "varviz_pts_full", "varviz_pts_blind",
          "varviz_classification_full", "varviz_classification_blind")
cat("\nvariants changed, by field and gene:\n")
print(m[, c(list(n = .N), lapply(setNames(cols, cols), function(c) sum(ch(c)[.I]))), by = gene][order(gene)])
cat("total:\n"); print(m[, c(list(n = .N), lapply(setNames(cols, cols), function(c) sum(ch(c))))])
if (length(a) >= 3) { u <- unique(fread(a[3], sep = "\t", quote = "", colClasses = "character")[, .(gene, p_notation, label)])
  m <- merge(m, u, by = c("gene", "p_notation"), all.x = TRUE) } else m[, label := ""]
for (p in c("full", "blind")) { c <- paste0("varviz_classification_", p); x <- m[ch(c)]
  cat(sprintf("\ncalls moved, %s pass: %d\n", p, nrow(x)))
  if (nrow(x)) print(x[, .N, by = c(paste0(c, ".old"), paste0(c, ".new"))][order(-N)])
  if (nrow(x) && any(nzchar(x$label))) { cat("by truth label:\n"); print(x[, .N, by = c("label", paste0(c, ".old"), paste0(c, ".new"))][order(label, -N)]) } }
x <- m[ch("pm1_pathway")]
cat(sprintf("\nPM1 pathway changed: %d\n", nrow(x))); if (nrow(x)) print(head(x[, .N, by = .(pm1_pathway.old, pm1_pathway.new)][order(-N)], 25))
pm1 <- function(t) fifelse(grepl("PM1_strong", t), "PM1_strong", fifelse(grepl("PM1_supporting", t), "PM1_supporting", fifelse(grepl("(^|,)PM1(,|$)", t), "PM1", "none")))
cat("\nPM1 strength, full pass (old -> new):\n"); print(table(old = pm1(m$tags_full.old), new = pm1(m$tags_full.new)))
