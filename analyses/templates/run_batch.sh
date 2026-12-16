#!/usr/bin/env bash
# Batch-classify a variant universe with the shipping dual-pass harness.
#
#   analyses/templates/run_batch.sh <universe.tsv> <out_dir> [extra VARVIZ_* env passes through]
#
# Example:
#   analyses/templates/run_batch.sh analyses/templates/universe_template.tsv /data/varviz_runs/test1
#   VARVIZ_GENES=BRCA1 analyses/templates/run_batch.sh my.tsv /data/varviz_runs/brca1
#
# Format: see universe_template.tsv. Required columns gene + p_notation (one-letter
# missense, p.R1699W). Optional per-gene: inh_param, af_cutoff, prevalence_1_in_n,
# allelic_het, genetic_het, penetrance.
#
# Why the pre-check: ps_final_harness.R silently drops any p_notation its regex
# cannot parse (three-letter codes, indels, frameshifts), so this script refuses
# to start if any row would be lost.
#
# Output: <out_dir>/summary.tsv (one row per variant, Pass-Full + Pass-Blind),
#         <out_dir>/classifications/ (per-gene checkpoints; reruns resume from them).
set -euo pipefail

if [ $# -ne 2 ]; then
  sed -n '2,8p' "$0" >&2
  exit 2
fi
universe=$(realpath "$1")
out_dir=$(realpath -m "$2")

root=$(cd "$(dirname "$0")/../.." && pwd)
cd "$root"   # harness sources server.R and analyses/lib/* by relative path

case "$out_dir" in
  "$root"/analyses/ps_*) echo "run_batch.sh: refusing to write into a published run dir: $out_dir" >&2; exit 2 ;;
esac

Rscript --vanilla - "$universe" <<'EOF'
args <- commandArgs(trailingOnly = TRUE)
u <- readr::read_tsv(args[1], show_col_types = FALSE, col_types = readr::cols(.default = "c"))
miss <- setdiff(c("gene", "p_notation"), names(u))
if (length(miss)) stop("missing required column(s): ", paste(miss, collapse = ", "))
bad <- is.na(u$gene) | !nzchar(u$gene) | !grepl("^p\\.[A-Z*][0-9]+[A-Z*]$", u$p_notation)
if (any(bad)) {
  cat("Rows the harness would silently drop (need one-letter missense, e.g. p.R1699W):\n")
  print(as.data.frame(u[bad, c("gene", "p_notation")]), row.names = FALSE)
  quit(status = 1)
}
if ("inh_param" %in% names(u)) {
  ih <- u$inh_param[!is.na(u$inh_param) & nzchar(u$inh_param)]
  odd <- setdiff(unique(ih), c("monoallelic", "biallelic"))
  if (length(odd)) stop("inh_param must be monoallelic or biallelic, got: ", paste(odd, collapse = ", "))
}
dup <- sum(duplicated(u[, c("gene", "p_notation")]))
if (dup) cat(sprintf("warning: %d duplicate gene+p_notation row(s)\n", dup))
cat(sprintf("universe OK: %d variants, %d genes\n", nrow(u), length(unique(u$gene))))
EOF

mkdir -p "$out_dir"
log="$out_dir/harness_$(date +%Y%m%d_%H%M%S).log"
echo "running harness -> $out_dir (log: $log)"
VARVIZ_UNIVERSE="$universe" VARVIZ_OUT_DIR="$out_dir" \
  Rscript analyses/ps_final_harness.R 2>&1 | tee "$log"
echo "done: $out_dir/summary.tsv"
