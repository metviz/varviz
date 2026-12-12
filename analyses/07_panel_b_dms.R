# Phase 3.2 — Panel B: MaveDB DMS concordance across BENCHMARK_GENES.
#
# DMS truth is functional and orthogonal to ClinVar circularity, so this is a
# single-pass analysis (Pass-Full only). For each MaveDB study URN, score_raw
# is collapsed into a binary functional truth (LOF -> "Pathogenic",
# WT-like -> "Benign"). Variants in the middle 50% per study are excluded
# from the binary metric calc but counted in the descriptive bin plot.
#
# Threshold scheme (deviation from plan):
# The plan listed paper-specific thresholds keyed by paper-name strings
# (giacomelli_2018, findlay_2018, ...), but our universe carries MaveDB
# scoreset URN suffixes (e.g. 00000003-a-2) — there is no URN -> paper
# mapping in the ingest yet. Until that mapping is added, we use a
# data-driven per-study quartile split: bottom quartile = LOF, top quartile
# = WT-like, middle 50% = Partial. Convention: lower score = more damaging,
# the dominant convention across MaveDB function/fitness assays. Inverted
# assays (e.g. abundance-as-stability where higher = more stable) would
# require per-URN sign correction.
#
# Run from project root: `Rscript analyses/07_panel_b_dms.R`

suppressMessages({
  library(dplyr); library(readr); library(ggplot2); library(tidyr)
})
source("analyses/lib/metric_suite.R")
source("analyses/lib/dms_polarity.R")
source("analyses/lib/run_inputs.R")
DMS_POL <- load_dms_polarity()
DMS_OFF <- load_dms_offsets()

DMS_ELIG <- load_dms_eligibility()
`%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a

# Resolved rather than hardcoded: the consolidated default was six months
# stale with a matching row count, which is what made it dangerous. The
# resolver keeps that default and warns when a newer run exists.
.cls_in        <- resolve_classifications(tag = "panel_b")
CLASS_SUMMARY  <- .cls_in$path
CHECKPOINT_DIR <- resolve_checkpoint_dir()
UNIVERSE       <- "analyses/derived/variant_universe.tsv"
FIG_OUT        <- "analyses/figures/panel_b_dms.pdf"
HTML_OUT       <- "analyses/reports/panel_b.html"
dir.create(dirname(FIG_OUT),  recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(HTML_OUT), recursive = TRUE, showWarnings = FALSE)

# Load classifications: prefer summary, fall back to per-gene checkpoints.
cls <- if (file.exists(CLASS_SUMMARY)) {
  cat(sprintf("[panel_b] Reading summary %s\n", CLASS_SUMMARY))
  read_tsv(CLASS_SUMMARY, show_col_types = FALSE)
} else {
  ckpt_files <- list.files(CHECKPOINT_DIR, pattern = "__dual\\.tsv$", full.names = TRUE)
  if (length(ckpt_files) == 0L) stop("No classification output yet — run 05_classify_harness.R first.")
  cat(sprintf("[panel_b] Reading %d per-gene checkpoints\n", length(ckpt_files)))
  bind_rows(lapply(ckpt_files, read_tsv, show_col_types = FALSE))
}
univ <- read_tsv(UNIVERSE, show_col_types = FALSE)

# Restrict to MaveDB rows (have score_raw populated) and join with classifications.
mavedb <- univ |> filter(source == "MaveDB", !is.na(score_raw))
# One classification per variant before the join. Panel B's unit of analysis is
# (variant, scoreset), and `mavedb` supplies the per-scoreset rows; the
# classifications side must not also fan out, or a variant in three scoresets is
# counted nine times. panel_b_dms_reval.R already did this; Panels A and C carried
# the same defect.
cls <- cls |> distinct(gene, p_notation, .keep_all = TRUE)
joined <- mavedb |> inner_join(cls, by = c("gene", "p_notation"))
cat(sprintf("[panel_b] MaveDB variants with classifications: %d (over %d studies)\n",
            nrow(joined), n_distinct(joined$study)))

# Per-study quartile-based binning. score column is named score_raw.x in the
# universe-side of the join (universe.tsv has score_raw and the cls has none).
score_col <- if ("score_raw" %in% names(joined)) {
  "score_raw"
} else if ("score_raw.x" %in% names(joined)) {
  "score_raw.x"
} else {
  stop("No score_raw column found after join")
}
joined$score_dms <- joined[[score_col]]

# Which tail is damaging is a property of each assay, not a constant. The
# direction per scoreset comes from analyses/lib/dms_polarity.R; a scoreset the
# table does not list keeps the documented lower-is-damaging default, so this is
# byte-unchanged for the twelve scoresets that were already right.
# Drop scoresets numbered on a different sequence: their variants were classified
# at the wrong residues, so no sign convention makes the result interpretable.
# Kept in one place with the polarity rule for the same reason the polarity rule is
# there: this file used to be one of three copies.
# Scoresets whose axis does not measure pathogenicity cannot serve as truth however
# correctly they are read. Recorded per scoreset with its reason in
# analyses/derived/mavedb_scoreset_polarity.tsv; see analyses/lib/dms_polarity.R.
joined$dms_inelig <- vapply(as.character(joined$study),
                      function(s) dms_ineligible_reason(DMS_ELIG, s), character(1))
inelig <- sort(unique(joined$study[nzchar(joined$dms_inelig)]))
if (length(inelig)) {
  # One message per distinct reason: six identical paragraphs is noise, and the
  # scoreset list is the part a reader needs alongside it.
  for (r in unique(vapply(inelig, function(s) dms_ineligible_reason(DMS_ELIG, s),
                          character(1)))) {
    grp <- inelig[vapply(inelig, function(s) identical(dms_ineligible_reason(DMS_ELIG, s), r),
                         logical(1))]
    cat(sprintf("[panel_b] EXCLUDED %d scoreset(s): %s\n", length(grp),
                paste(grp, collapse = ", ")))
    cat(sprintf("[panel_b]   reason: %s\n", r))
  }
  joined <- joined[!nzchar(joined$dms_inelig), , drop = FALSE]
}

joined$dms_off <- dms_pending_offset(joined)
shifted <- sort(unique(joined$study[joined$dms_off != 0L]))
if (length(shifted)) {
  cat(sprintf("[panel_b] EXCLUDED, numbered on a different sequence: %s\n",
              paste(shifted, collapse = ", ")))
  joined <- joined[joined$dms_off == 0L, , drop = FALSE]
}

joined$dms_dir <- vapply(as.character(joined$study),
                         function(s) dms_direction_for(DMS_POL, s), character(1))

# Missense only. The universe also holds nonsense and synonymous rows (MaveDB scores
# them), and the engine, which has no rule for either, scores them as if missense.
# PANEL_ALL_CONSEQUENCES=1 keeps every row (the pre-2026-12-08 behaviour).
if (!identical(Sys.getenv("PANEL_ALL_CONSEQUENCES"), "1")) {
  .m <- regmatches(joined$p_notation, regexec("^p\\.([A-Z])[0-9]+([A-Z])$", joined$p_notation))
  .mis <- vapply(.m, function(x) length(x) == 3L && x[2] != x[3], logical(1))
  cat(sprintf("[%s] missense only: kept %d of %d rows\n", "panel_b", sum(.mis), length(.mis)))
  joined <- joined[.mis, , drop = FALSE]
}

joined <- joined |>
  group_by(study) |>
  mutate(
    q25      = quantile(score_dms, 0.25, na.rm = TRUE),
    q75      = quantile(score_dms, 0.75, na.rm = TRUE),
    dms_bin  = dms_bin_label(score_dms, q25, q75, dms_dir),
    truth_dms = case_when(
      dms_bin == "LOF"     ~ "Pathogenic",
      dms_bin == "WT-like" ~ "Benign",
      TRUE                 ~ NA_character_
    )
  ) |> ungroup() |>
  mutate(dms_bin = factor(dms_bin, levels = c("LOF", "Partial", "WT-like")))

cat("\n[panel_b] DMS bin counts (per-study quartile split):\n")
print(joined |> count(dms_bin, useNA = "ifany"))

# --- Metric suite: per-study + pooled ---
metrics_per_study <- joined |>
  group_by(gene, study) |>
  group_modify(~ compute_metric_suite(
    truth      = .x$truth_dms,
    pred_class = .x$varviz_classification_full,
    pred_score = .x$varviz_pts_full
  )) |> ungroup()

metrics_pooled <- compute_metric_suite(
  truth      = joined$truth_dms,
  pred_class = joined$varviz_classification_full,
  pred_score = joined$varviz_pts_full
)

cat("\n--- Panel B per-study metrics ---\n"); print(metrics_per_study, n = Inf)
cat("\n--- Panel B pooled metrics ---\n");    print(metrics_pooled)

# --- Descriptive bar plot: per-bin VarViz Pathogenic-call rate ---
joined <- joined |> mutate(
  varviz_path = varviz_classification_full %in% c("Pathogenic", "Likely Pathogenic")
)

summary_df <- joined |>
  filter(!is.na(dms_bin)) |>
  group_by(gene, study, dms_bin) |>
  summarize(n      = n(),
            n_path = sum(varviz_path),
            pct_path = if (n > 0) n_path / n else NA_real_,
            .groups = "drop")

cat("\n[panel_b] Per-study, per-bin VarViz P-call rate:\n")
print(summary_df, n = Inf)

# Headline pooled metrics for the figure subtitle
auc_row  <- metrics_pooled[metrics_pooled$metric == "AUROC", ]
sens_row <- metrics_pooled[metrics_pooled$metric == "Sensitivity", ]
spec_row <- metrics_pooled[metrics_pooled$metric == "Specificity", ]

subtitle <- if (nrow(metrics_pooled) > 0 && !is.na(auc_row$estimate %||% NA)) {
  sprintf("Pooled AUROC=%.3f (95%% CI %.3f-%.3f) | Sens=%.3f | Spec=%.3f",
          auc_row$estimate, auc_row$lower, auc_row$upper,
          sens_row$estimate %||% NA, spec_row$estimate %||% NA)
} else {
  "Awaiting more harness output (need >=1 LOF + >=1 WT-like with non-VUS classification)"
}

if (nrow(summary_df) > 0) {
  p <- ggplot(summary_df, aes(dms_bin, pct_path, fill = dms_bin)) +
    geom_col() +
    geom_text(aes(label = sprintf("%d/%d", n_path, n)), vjust = -0.3, size = 3) +
    facet_wrap(~ gene + study, ncol = 4, labeller = label_both) +
    scale_fill_manual(values = c("LOF" = "#ef4444", "Partial" = "#f59e0b", "WT-like" = "#10b981")) +
    scale_y_continuous(labels = scales::percent_format(), limits = c(0, 1.10)) +
    labs(title = NULL, subtitle = NULL,
         x        = "DMS bin (per-study quartile split)",
         y        = "VarViz P / LP (%)") +
    theme_minimal(base_size = 11) +
    theme(legend.position = "none",
          strip.text = element_text(size = 8))

  n_studies <- n_distinct(summary_df$study)
  fig_h <- min(14, 2 + 1.6 * ceiling(n_studies / 4))
  ggsave(FIG_OUT, p, width = 14, height = fig_h, units = "in", limitsize = FALSE)
  ggsave(sub("\\.pdf$", ".png", FIG_OUT), p, width = 14, height = fig_h, units = "in", dpi = 300, limitsize = FALSE)
} else {
  cat("[panel_b] No MaveDB rows in classifications yet — skipping figure.\n")
}

# HTML companion report
htmltools::save_html(
  htmltools::tagList(
    htmltools::h2("Panel B - MaveDB DMS concordance (multi-study)"),
    htmltools::p(sprintf("Studies: %d   Variants joined to classifications: %d",
                         n_distinct(joined$study), nrow(joined))),
    htmltools::h3("Pooled metric suite"),
    htmltools::tags$pre(paste(capture.output(print(metrics_pooled)),    collapse = "\n")),
    htmltools::h3("Per-study metric suite"),
    htmltools::tags$pre(paste(capture.output(print(metrics_per_study, n = Inf)), collapse = "\n")),
    htmltools::h3("Per-study, per-bin VarViz P-call rate"),
    htmltools::tags$pre(paste(capture.output(print(summary_df, n = Inf)), collapse = "\n")),
    run_provenance_html(extra = dms_exclusion_lines(DMS_ELIG))
  ),
  HTML_OUT
)

cat(sprintf("\n[panel_b] Wrote %s and %s\n", FIG_OUT, HTML_OUT))
