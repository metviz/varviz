# Phase 3.3b — Panel C: CAPS analysis (orthogonal population-genetic track).
#
# Restrict to gnomAD-present variants from the universe; bin each by VarViz
# classification (both Pass-Full and Pass-Blind for symmetry); compute
# observed singleton proportion + Wilson 95% CI per bin; CAPS =
# (observed - expected) / expected. Spearman rho between ordinal bin rank
# and CAPS tests whether the classifier is monotonic with negative
# selection signal.
#
# Deviation from plan: plan called for Gudkov 2025 published per-consequence
# expected proportions. Their GitHub repo (mgudVCCRI/PopGenVariantFiltering)
# provides the Snakemake pipeline that DERIVES these from gnomAD VCFs but
# does not ship pre-computed values. Running the pipeline requires gnomAD
# VCFs (~TB) — out of scope. Pragmatic substitute: use the pooled baseline
# singleton fraction across all gnomAD-present universe variants as the
# "expected". Same interpretation: per-bin enrichment vs. an
# annotation-agnostic background. The CAPS sign and Spearman monotonicity
# remain meaningful; only the absolute CAPS magnitude shifts under a
# different baseline.
#
# Run from project root: `Rscript analyses/08_panel_c_caps.R`

suppressMessages({
  library(dplyr); library(readr); library(ggplot2); library(tidyr)
})
source("analyses/lib/caps_compute.R")
source("analyses/lib/run_inputs.R")

`%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a

# Resolved rather than hardcoded: the consolidated default was six months
# stale with a matching row count, which is what made it dangerous. The
# resolver keeps that default and warns when a newer run exists.
.cls_in        <- resolve_classifications(tag = "panel_c")
CLASS_SUMMARY  <- .cls_in$path
CHECKPOINT_DIR <- resolve_checkpoint_dir()
GNOMAD_IN      <- "analyses/derived/variant_universe_gnomad.tsv"
FIG_OUT        <- "analyses/figures/panel_c_caps.pdf"
HTML_OUT       <- "analyses/reports/panel_c.html"
dir.create(dirname(FIG_OUT),  recursive = TRUE, showWarnings = FALSE)
dir.create(dirname(HTML_OUT), recursive = TRUE, showWarnings = FALSE)

# Load classifications (prefer summary, fall back to checkpoints).
# One row per variant. The classifications table is keyed to universe rows, so a
# variant present in three MaveDB scoresets appears three times; counting it three
# times in a per-variant correlation weights it triple for no reason. This is what
# made panel_c.html read 0.847/0.991 over 4,905 distinct variants while this script
# read 0.811/0.883 over 15,303 rows on the same run.
cls <- if (file.exists(CLASS_SUMMARY)) {
  cat(sprintf("[panel_c] Reading summary %s\n", CLASS_SUMMARY))
  read_tsv(CLASS_SUMMARY, show_col_types = FALSE)
} else {
  ckpt_files <- list.files(CHECKPOINT_DIR, pattern = "__dual\\.tsv$", full.names = TRUE)
  if (length(ckpt_files) == 0L) stop("No classification output yet — run 05_classify_harness.R first.")
  cat(sprintf("[panel_c] Reading %d per-gene checkpoints\n", length(ckpt_files)))
  bind_rows(lapply(ckpt_files, read_tsv, show_col_types = FALSE))
}
gn <- read_tsv(GNOMAD_IN, show_col_types = FALSE)

cls <- dplyr::distinct(cls, gene, p_notation, .keep_all = TRUE)
gn  <- dplyr::distinct(gn,  gene, p_notation, .keep_all = TRUE)

# Restrict to gnomAD-present variants joined with both passes.
joined <- cls |>
  inner_join(
    gn |> select(gene, p_notation, gnomad_present, gnomad_singleton),
    by = c("gene", "p_notation")
  ) |>
  filter(gnomad_present)

# Missense only. The universe also holds nonsense and synonymous rows (MaveDB scores
# them), and the engine, which has no rule for either, scores them as if missense.
# PANEL_ALL_CONSEQUENCES=1 keeps every row (the pre-2026-12-08 behaviour).
if (!identical(Sys.getenv("PANEL_ALL_CONSEQUENCES"), "1")) {
  .m <- regmatches(joined$p_notation, regexec("^p\\.([A-Z])[0-9]+([A-Z])$", joined$p_notation))
  .mis <- vapply(.m, function(x) length(x) == 3L && x[2] != x[3], logical(1))
  cat(sprintf("[%s] missense only: kept %d of %d rows\n", "panel_c", sum(.mis), length(.mis)))
  joined <- joined[.mis, , drop = FALSE]
}

cat(sprintf("[panel_c] gnomAD-present variants with classifications: %d\n", nrow(joined)))
cat(sprintf("  Singletons in pool: %d (%.1f%%)\n",
            sum(joined$gnomad_singleton, na.rm = TRUE),
            100 * mean(joined$gnomad_singleton, na.rm = TRUE)))

bin_order <- c("Benign", "Likely Benign", "VUS-Low", "VUS-Mid", "VUS-High",
               "Likely Pathogenic", "Pathogenic")

# Pooled baseline = overall singleton fraction across all gnomAD-present
# variants in the analysis (annotation-agnostic). Documented deviation
# from Gudkov 2025 per-consequence baselines.
baseline <- if (nrow(joined) > 0) {
  mean(joined$gnomad_singleton, na.rm = TRUE)
} else NA_real_
cat(sprintf("[panel_c] Pooled-baseline expected singleton fraction: %.4f\n", baseline %||% NA))

# Helper: compute_caps_table for one classification pass.
caps_for_pass <- function(class_col_name, pass_label) {
  if (is.na(baseline)) return(NULL)
  df <- joined |>
    mutate(bin = .data[[class_col_name]]) |>
    filter(!is.na(bin), bin %in% bin_order)
  if (nrow(df) == 0) return(NULL)
  expected_per_bin <- setNames(rep(baseline, length(bin_order)), bin_order)
  tab <- compute_caps_table(
    df               = df,
    bin_col          = "bin",
    singleton_col    = "gnomad_singleton",
    expected_per_bin = expected_per_bin
  )
  tab$bin <- factor(tab$bin, levels = bin_order)
  tab <- tab[!is.na(tab$bin), , drop = FALSE]
  tab <- tab[order(tab$bin), , drop = FALSE]
  tab$pass <- pass_label
  tab
}

caps_full  <- caps_for_pass("varviz_classification_full",  "Full")
caps_blind <- caps_for_pass("varviz_classification_blind", "Blind")

if (is.null(caps_full) && is.null(caps_blind)) {
  cat("[panel_c] No gnomAD-present classifications available yet — skipping figure.\n")
  htmltools::save_html(
    htmltools::tagList(
      htmltools::h2("Panel C — CAPS analysis"),
      htmltools::p("Awaiting harness output. No gnomAD-present rows in classifications yet."),
      run_provenance_html()
    ),
    HTML_OUT
  )
  cat(sprintf("[panel_c] Wrote %s (placeholder)\n", HTML_OUT))
  quit(save = "no")
}

cat("\n--- Panel C CAPS table (Pass-Full) ---\n");  if (!is.null(caps_full))  print(caps_full)
cat("\n--- Panel C CAPS table (Pass-Blind) ---\n"); if (!is.null(caps_blind)) print(caps_blind)

# Spearman rho per pass: ordinal bin rank vs CAPS
spearman_rho <- function(tab) {
  if (is.null(tab) || nrow(tab) < 3) return(NA_real_)
  ranks <- as.integer(tab$bin)
  caps_vals <- tab$caps
  if (sum(!is.na(caps_vals)) < 3) return(NA_real_)
  suppressWarnings(cor(ranks, caps_vals, method = "spearman", use = "complete.obs"))
}
rho_full  <- spearman_rho(caps_full)
rho_blind <- spearman_rho(caps_blind)
cat(sprintf("\n[panel_c] Spearman rho (bin rank vs CAPS): Full=%.3f  Blind=%.3f\n",
            rho_full %||% NA, rho_blind %||% NA))

# Per-gene baseline. The pooled baseline assumes one singleton rate for every gene;
# rates differ by gene (depth, length, ancestry mix), so a tier dominated by one gene
# inherits that gene's rate. Here each variant's expectation is its own gene's
# singleton fraction, and the tier's expectation is the mean over its variants.
# Text table only: the figure and the pooled numbers above are unchanged.
gene_rate <- tapply(joined$gnomad_singleton, joined$gene, mean, na.rm = TRUE)
caps_gene_base <- function(class_col_name) {
  df <- joined[!is.na(joined[[class_col_name]]) & joined[[class_col_name]] %in% bin_order &
               !is.na(joined$gnomad_singleton), ]
  if (!nrow(df)) return(NULL)
  bin <- factor(df[[class_col_name]], levels = bin_order)
  n <- tapply(df$gnomad_singleton, bin, length); k <- tapply(df$gnomad_singleton, bin, sum)
  e <- tapply(gene_rate[df$gene], bin, mean)
  ok <- !is.na(n)
  ci <- t(mapply(function(k, n) stats::prop.test(k, n, correct = FALSE)$conf.int, k[ok], n[ok]))
  data.frame(bin = factor(bin_order[ok], levels = bin_order), n = n[ok], p_observed = k[ok] / n[ok],
             p_expected = e[ok], caps = (k[ok] / n[ok] - e[ok]) / e[ok],
             ci_lower = (ci[, 1] - e[ok]) / e[ok], ci_upper = (ci[, 2] - e[ok]) / e[ok], row.names = NULL)
}
gb_full <- caps_gene_base("varviz_classification_full"); gb_blind <- caps_gene_base("varviz_classification_blind")
cat("\n--- Panel C CAPS, per-gene baseline (Pass-Full) ---\n");  print(gb_full)
cat("\n--- Panel C CAPS, per-gene baseline (Pass-Blind) ---\n"); print(gb_blind)
cat(sprintf("\n[panel_c] Spearman rho, per-gene baseline: Full=%.3f  Blind=%.3f\n",
            spearman_rho(gb_full) %||% NA, spearman_rho(gb_blind) %||% NA))

# Combined plot: side-by-side dual-pass
both <- bind_rows(caps_full, caps_blind)
both$pass <- factor(both$pass, levels = c("Full", "Blind"),
                    labels = c("Pass-Full", "Pass-Blind"))

n_total_full  <- if (!is.null(caps_full))  sum(caps_full$n)  else 0
n_total_blind <- if (!is.null(caps_blind)) sum(caps_blind$n) else 0

p <- ggplot(both, aes(bin, caps, fill = bin)) +
  geom_col() +
  geom_errorbar(aes(ymin = (ci_lower - p_expected) / p_expected,
                    ymax = (ci_upper - p_expected) / p_expected),
                width = 0.3, linewidth = 0.4, color = "gray30") +
  geom_text(aes(label = sprintf("n=%d", n), y = pmax(caps, 0, na.rm = TRUE) + 0.05),
            size = 2.8, na.rm = TRUE) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  facet_wrap(~ pass, ncol = 2) +
  scale_fill_manual(values = c(
    "Benign"            = "#10b981",
    "Likely Benign"     = "#34d399",
    "VUS-Low"           = "#a3e635",
    "VUS-Mid"           = "#facc15",
    "VUS-High"          = "#f97316",
    "Likely Pathogenic" = "#f43f5e",
    "Pathogenic"        = "#dc2626"
  )) +
  labs(title = NULL, subtitle = NULL,
       x = "VarViz classification (Benign -> Pathogenic)",
       y = "CAPS = (observed - baseline) / baseline") +
  theme_minimal(base_size = 11) +
  theme(legend.position = "none",
        axis.text.x = element_text(angle = 30, hjust = 1, size = 8),
        strip.text = element_text(face = "bold"))

ggsave(FIG_OUT, p, width = 11, height = 5, units = "in")
ggsave(sub("\\.pdf$", ".png", FIG_OUT), p, width = 11, height = 5, units = "in", dpi = 300)

htmltools::save_html(
  htmltools::tagList(
    htmltools::h2("Panel C - CAPS by VarViz classification bin (gnomAD-present)"),
    htmltools::p(sprintf("Pooled baseline singleton fraction: %.4f", baseline %||% NA)),
    htmltools::p(sprintf("Pass-Full Spearman rho: %.3f  |  Pass-Blind Spearman rho: %.3f",
                         rho_full %||% NA, rho_blind %||% NA)),
    htmltools::h3("Pass-Full"),
    htmltools::tags$pre(paste(capture.output(print(caps_full %||% "")),  collapse = "\n")),
    htmltools::h3("Pass-Blind"),
    htmltools::tags$pre(paste(capture.output(print(caps_blind %||% "")), collapse = "\n")),
    run_provenance_html()
  ),
  HTML_OUT
)

cat(sprintf("\n[panel_c] Wrote %s and %s\n", FIG_OUT, HTML_OUT))
