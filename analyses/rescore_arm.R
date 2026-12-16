# Re-score a finished ps_final_harness run under different scoring options,
# from its stored per-variant master tables, without re-running the engine.
#
#   VARVIZ_PM2_POINTS=2 Rscript analyses/rescore_arm.R <reference_run_dir> <out_dir>
#   Rscript analyses/rescore_arm.R <reference_run_dir> --check
#
# Options are read from the same environment variables as the harness, by
# evaluating the harness's own preamble, so an arm is requested the same way
# and cannot be configured differently from a full run.
#
# What it can change: PM2 weight and every PP3/BP4 option (VARVIZ_PP3_3PT,
# VARVIZ_AM_CALIBRATED, VARVIZ_AM_HYBRID, VARVIZ_AM_PP3_SUPPORTING,
# VARVIZ_META_CONSENSUS, VARVIZ_PP3_PROXY). What it cannot: anything that
# changes PM1, PM5, PS1 or the frequency criteria (MDS, hotspot window, ClinVar
# snapshot). Those read neighbouring variants that a per-variant row does not
# hold; they need a full run.
#
# No scoring logic is copied here. The PP3/BP4 block is cut out of server.R by
# its anchors and evaluated on the stored scores, and the rules that follow it
# (curated_rules, vcep_cap, cap_am_pathogenic, classify_acmg, acmg_blind) are
# the engine's own functions.
#
# Every variant is first re-scored under the reference run's own options. A
# variant whose stored call cannot be reproduced from the stored fields is kept
# at its reference call and counted; --check only reports that count.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("usage: Rscript analyses/rescore_arm.R <reference_run_dir> <out_dir | --check>")
ref_dir <- args[1]
check   <- identical(args[2], "--check")
out_dir <- if (check) NA_character_ else args[2]

# The harness preamble: sources server.R and sets every option from the
# environment. This evaluates trusted code only: this repository's own harness
# (up to where it starts reading the variant universe) and, below, a block of
# this repository's own server.R. No external input is evaluated.
harness <- readLines("analyses/ps_final_harness.R", warn = FALSE)
eval(parse(text = harness[seq_len(grep("^UNIVERSE_IN\\s*<-", harness)[1] - 1)]))

# The engine's PP3/BP4 block, from its first helper to the last frequency strip.
srv   <- readLines("server.R", warn = FALSE)
first <- grep("^    pp3_level <- function\\(tags\\) \\{", srv)
last  <- grep("^    if \\(bs1_sup_fires && !bs1_fires && !ba1_fires\\)", srv)
if (length(first) != 1 || length(last) != 1 || last <= first)
  stop("server.R: PP3 block anchors not found exactly once; the engine moved, update the anchors")
pp3_block <- parse(text = srv[first:(last - 1)])

num  <- function(x) suppressWarnings(as.numeric(x))
pred <- function(v) if (identical(v, "damaging")) "D" else if (identical(v, "benign")) "T" else NA_character_
split_tags <- function(s) if (!is.na(s) && nzchar(s)) trimws(strsplit(s, ",")[[1]]) else character(0)

# Two inputs of the PP3 block are not stored as such and are recovered from the
# reference call itself (see solve_hidden): whether conservation was already
# spent on PM1, and scores that were rounded for display onto a threshold.
has_exact <- function(r) "ACMG_Cons_Used_PM1" %in% names(r)

rescore_row <- function(r, cons_used, nudge) {
  stored <- split_tags(r$ACMG_Tags)
  sc <- function(x) { v <- num(x); if (nudge && !is.na(v)) v - 0.5 * 10^-nchar(sub("^[^.]*\\.?", "", x)) else v }
  env <- new.env(parent = globalenv())
  env$acmg_tags  <- stored[!grepl("^PP3|^BP4", stored)]
  env$ba1_fires  <- "BA1" %in% stored
  env$bs1_fires  <- "BS1" %in% stored
  # From engine 1.2.22 the table carries the exact inputs; older tables carry
  # only the displayed (rounded) scores, and solve_hidden recovers the rest.
  exact <- has_exact(r)
  raw <- function(col, shown) if (exact) num(r[[col]]) else sc(shown)
  env$revel_sc   <- raw("Raw_REVEL", r$REVEL_Score); env$cadd_sc <- raw("Raw_CADD", r$CADD_Score)
  env$dann_sc    <- raw("Raw_DANN", r$DANN_Score);   env$am_sc   <- raw("Raw_AM", r$AM_Score)
  env$metasvm_pd <- pred(r$MetaSVM_V); env$metalr_pd <- pred(r$MetaLR_V)
  env$metarnn_pd <- pred(r$MetaRNN_V)
  env$consurf_grade <- r$ConSurf_Grade; env$scorecons_val <- r$ScoreCons
  env$dbnsfp <- list(has_data = TRUE, conservation = list(
    PhyloP_100V = raw("Raw_PhyloP_100V", r$PhyloP_100V), PhastCons_100V = raw("Raw_PhastCons", r$PhastCons),
    GERP_RS = raw("Raw_GERP_RS", r$GERP_RS)))
  # Published loss-of-function mutagenesis at the residue blocks the PS3 proxy.
  env$uniprot_mutagen   <- if (exact) r$UniProt_Mutagenesis else
    if (identical(r$PTM_ACMG, "PS3_supporting")) "published" else ""
  env$cons_used_for_pm1 <- cons_used
  env$mut_str <- r$Variant; env$mut <- r$Variant
  env$pos <- num(r$Position); env$uniprot_data <- NULL
  env$safe_sc <- function(x) { x <- num(x[[1]]); if (!length(x) || is.nan(x)) NA_real_ else x }
  eval(pp3_block, env)

  tags <- unique(env$acmg_tags)
  tags <- curated_rules(tags, r$gene, env$pos, env$revel_sc)
  tags <- vcep_cap(tags, r$gene)
  pp3_of <- function(t) { p <- t[grepl("^PP3", t)]; if (length(p)) p[1] else "" }
  precap <- pp3_of(tags)
  tags <- vcep_cap(cap_am_pathogenic(tags, env$.am_raised_from), r$gene)
  precap <- if (!is.na(env$.am_raised_from) && !identical(precap, pp3_of(tags))) precap else ""

  full  <- classify_acmg(tags)
  blind <- acmg_blind(tags, r$ACMG_PM1_Pathway, precap, env$.am_raised_from, r$gene)
  data.frame(
    gene = r$gene, p_notation = r$Variant, pm1_pathway = r$ACMG_PM1_Pathway,
    tags_full = paste(tags, collapse = ", "), tags_blind = paste(blind$tags, collapse = ","),
    varviz_classification_full = as.character(full$classification), varviz_pts_full = full$pts,
    varviz_rule_full = full$rule,
    varviz_classification_blind = as.character(blind$classification), varviz_pts_blind = blind$pts,
    varviz_rule_blind = blind$rule, stringsAsFactors = FALSE)
}

same_tags <- function(a, b) setequal(split_tags(a), split_tags(b))
reproduces <- function(res, r)
  same_tags(res$tags_full, r$tags_full) && same_tags(res$tags_blind, r$tags_blind) &&
  res$varviz_pts_full == num(r$varviz_pts_full) && res$varviz_pts_blind == num(r$varviz_pts_blind)

# Under the reference run's own options, find the hidden inputs that give back
# the stored call. The derivation text says when conservation was spent on PM1,
# but MDS corroboration and VCEP scope overwrite that text, so the other value
# is tried too; then the same pair with scores moved off a rounded threshold.
# NULL when nothing reproduces the stored call.
solve_hidden <- function(r) {
  if (has_exact(r)) {   # nothing hidden: the table says it
    h <- list(cons_used = identical(r$ACMG_Cons_Used_PM1, "TRUE"), nudge = FALSE)
    return(if (reproduces(rescore_row(r, h$cons_used, FALSE), r)) h else NULL)
  }
  told <- grepl("conservation corroborated PM1", r$PM1_Derivation, fixed = TRUE)
  for (nudge in c(FALSE, TRUE)) for (cons_used in c(told, !told))
    if (reproduces(rescore_row(r, cons_used, nudge), r)) return(list(cons_used = cons_used, nudge = nudge))
  NULL
}

stored_row <- function(r) data.frame(
  gene = r$gene, p_notation = r$Variant, pm1_pathway = r$ACMG_PM1_Pathway,
  tags_full = r$tags_full, tags_blind = r$tags_blind,
  varviz_classification_full = r$varviz_classification_full, varviz_pts_full = num(r$varviz_pts_full),
  varviz_rule_full = r$varviz_rule_full,
  varviz_classification_blind = r$varviz_classification_blind, varviz_pts_blind = num(r$varviz_pts_blind),
  varviz_rule_blind = r$varviz_rule_blind, stringsAsFactors = FALSE)

files <- list.files(file.path(ref_dir, "master"), "__master\\.tsv$", full.names = TRUE)
if (!length(files)) stop("no master tables under ", ref_dir, "/master; the reference run must be made with VARVIZ_MASTER_DIR set")

# The reference run's options, from its manifest; the arm's, from this process.
ref_opts <- jsonlite::fromJSON(sub("__master\\.tsv$", "__manifest.json", files[1]))$flags
arm_opts <- lapply(setNames(names(ref_opts), names(ref_opts)), function(o) {
  # An option nobody set takes the engine default in both runs, which is the
  # value the reference manifest recorded.
  v <- getOption(o); if (is.null(v)) ref_opts[[o]] else v
})
RESCORABLE <- c("varviz.pm2_points", "varviz.pp3_3pt", "varviz.am_calibrated", "varviz.am_hybrid",
                "varviz.am_pp3_supporting", "varviz.am_no_override", "varviz.pp3_meta_consensus",
                "varviz.pp3_ps3_proxy")
changed <- names(ref_opts)[!mapply(function(a, b) isTRUE(all.equal(a, b)), ref_opts, arm_opts)]
if (length(setdiff(changed, RESCORABLE)))
  stop("these options differ from the reference run and cannot be rescored, they need a full run: ",
       paste(setdiff(changed, RESCORABLE), collapse = ", "))
cat("options changed from the reference:", if (length(changed)) paste(changed, collapse = ", ") else "none", "\n")

unsolved <- 0L; moved <- 0L; total <- 0L
for (f in files) {
  m <- read.delim(f, quote = "", stringsAsFactors = FALSE, colClasses = "character", na.strings = character(0))
  m <- m[!duplicated(m[, c("gene", "Variant")]), , drop = FALSE]
  res <- suppressMessages(lapply(seq_len(nrow(m)), function(i) {
    r <- m[i, ]
    options(ref_opts); h <- solve_hidden(r); options(arm_opts)
    if (is.null(h)) return(cbind(stored_row(r), solved = FALSE))
    cbind(if (length(changed)) rescore_row(r, h$cons_used, h$nudge) else stored_row(r), solved = TRUE)
  }))
  res <- do.call(rbind, res)
  n_moved <- sum(res$varviz_pts_full != num(m$varviz_pts_full) | res$varviz_pts_blind != num(m$varviz_pts_blind))
  cat(sprintf("%-10s %6d variants, %5d not reproducible (kept at the reference call), %6d change points\n",
              m$gene[1], nrow(m), sum(!res$solved), n_moved))
  if (any(!res$solved)) cat(sprintf("    not reproducible: %s\n", paste(head(m$Variant[!res$solved], 10), collapse = ", ")))
  unsolved <- unsolved + sum(!res$solved); moved <- moved + n_moved; total <- total + nrow(m)
  if (!check) {
    dir.create(file.path(out_dir, "classifications"), recursive = TRUE, showWarnings = FALSE)
    write.table(res[, setdiff(names(res), "solved")],
                file.path(out_dir, "classifications", paste0(m$gene[1], "__dual.tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)
  }
}
cat(sprintf("total %d variants, %d not reproducible from stored fields, %d change points\n", total, unsolved, moved))
if (!check)
  writeLines(c(paste("rescored from:", normalizePath(ref_dir)),
               paste("engine version:", trimws(readLines("VERSION", warn = FALSE)[1])),
               paste("date:", format(Sys.time(), "%Y-%m-%d %H:%M")),
               paste("options changed:", paste(sprintf("%s=%s", changed, arm_opts[changed]), collapse = "; ")),
               paste("variants not reproducible from stored fields, kept at the reference call:", unsolved),
               "method: analyses/rescore_arm.R (stored fields, engine PP3 block and scoring functions)"),
             file.path(out_dir, "RESCORED.txt"))
