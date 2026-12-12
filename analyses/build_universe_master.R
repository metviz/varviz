# One table for a whole benchmark run: every variant once, with every field the engine
# exported (raw predictor scores, population frequencies, ClinVar fields, domain and
# conservation annotations, analysis parameters), the tags of each pass, how those tags
# were scored, and the final call. Built from the per-gene master tables a harness run
# leaves behind, so nothing is fetched again.
#
# It also rescores the stored tags with the shipped classify_acmg() under one alternative
# combining rule: PP2 counted beside PM1 (the PM1 + PP3 cap of 4 points stays on).
#
# usage: Rscript analyses/build_universe_master.R <run_dir> <own_record_run_dir> <out_dir>
#   e.g. Rscript analyses/build_universe_master.R analyses/ps_final_v1220 \
#          analyses/ps_final_v1220_ownrecord analyses/ps_final_v1220_universe
suppressPackageStartupMessages({ library(data.table); library(jsonlite) })
a <- commandArgs(TRUE); stopifnot(length(a) == 3)
run <- a[1]; run_own <- a[2]; out <- a[3]; dir.create(file.path(out, "classifications"), recursive = TRUE, showWarnings = FALSE)

# The shipped scoring function and its constants, taken from server.R without starting the app.
# eval() here runs four named definitions from this repository's own server.R, nothing external.
ex <- parse("server.R")
nm <- vapply(ex, function(e) if (is.call(e) && as.character(e[[1]])[1] %in% c("<-", "=")) deparse(e[[2]])[1] else "", "")
for (n in c("PP1_PP4_CAP", "PM1_PP3_CAP", "ACMG_TAG_PTS", "classify_acmg")) eval(ex[[which(nm == n)[1]]])

read_run <- function(d) {
  m <- unique(rbindlist(lapply(Sys.glob(file.path(d, "master", "*__master.tsv")), fread, sep = "\t", quote = "",
                               colClasses = "character", na.strings = NULL), fill = TRUE))
  stopifnot(!anyDuplicated(m[, .(gene, Variant)]))
  man <- lapply(Sys.glob(file.path(d, "master", "*__manifest.json")), fromJSON)
  same <- function(f) { v <- unique(lapply(man, f)); stopifnot(length(v) == 1); v[[1]] }
  list(m = m, version = same(function(x) x$varviz_version), commit = same(function(x) x$git_commit),
       universe = same(function(x) x$universe), universe_sha256 = same(function(x) x$universe_sha256),
       flags = same(function(x) x$flags[order(names(x$flags))]))
}
ref <- read_run(run); own <- read_run(run_own); m <- ref$m
stopifnot(identical(ref$version, own$version), identical(ref$universe_sha256, own$universe_sha256),
          isFALSE(ref$flags$varviz.ps1_own_record), isTRUE(own$flags$varviz.ps1_own_record))

# Own record admitted: same variants, same Pass-Blind; only Pass-Full can differ.
o <- own$m[m, on = .(gene, Variant)]; stopifnot(nrow(o) == nrow(m), !anyNA(o$tags_full))
stopifnot(all(o$varviz_pts_blind == m$varviz_pts_blind))
m[, `:=`(tags_full_own_on = o$tags_full, varviz_classification_full_own_on = o$varviz_classification_full,
         varviz_pts_full_own_on = o$varviz_pts_full)]

# Score each distinct tag string once.
sp <- function(s) { t <- trimws(strsplit(s, ",")[[1]]); t[nzchar(t)] }
score <- function(strings, raised) {
  key <- unique(data.table(s = strings, r = raised))
  res <- rbindlist(lapply(seq_len(nrow(key)), function(i) {
    t <- sp(key$s[i]); now <- classify_acmg(t); alt <- classify_acmg(t, pm1_pp2_excl = FALSE)
    # The engine withholds an AlphaMissense raise that alone carries a call to Pathogenic.
    # Counting PP2 can create that crossing, so the same rule is applied to the rescore.
    am_withheld <- FALSE
    if (identical(alt$classification, "Pathogenic") && nzchar(key$r[i])) {
      rv <- unname(c("1" = "PP3", "2" = "PP3_moderate", "3" = "PP3_moderate_plus", "4" = "PP3_strong")[key$r[i]])
      if (!is.na(rv)) { w <- classify_acmg(unique(c(t[!grepl("^PP3", t)], rv)), pm1_pp2_excl = FALSE)
        if (!identical(w$classification, "Pathogenic")) { alt <- w; am_withheld <- TRUE } }
    }
    pm1 <- sum(ACMG_TAG_PTS[intersect(t, c("PM1", "PM1_strong", "PM1_supporting"))])
    pp3 <- max(c(0, ACMG_TAG_PTS[t[grepl("^PP3", t)]]), na.rm = TRUE)
    data.table(pts = now$pts, cls = now$classification,
               raw_sum = sum(ACMG_TAG_PTS[intersect(t, names(ACMG_TAG_PTS))]),
               pm1_pp3_cap_loss = max(0, pm1 + pp3 - PM1_PP3_CAP),
               pp2_unscored = "PP2" %in% t && alt$pts > now$pts && !am_withheld,
               pts_pp2 = alt$pts, cls_pp2 = alt$classification, am_raise_withheld_pp2 = am_withheld)
  }))
  cbind(key, res)[data.table(s = strings, r = raised), on = .(s, r)]
}
for (p in c("full", "blind", "full_own_on")) {
  tg <- m[[paste0("tags_", p)]]; x <- score(tg, m$ACMG_AM_Raised_From)
  stored <- as.numeric(m[[paste0("varviz_pts_", p)]])
  if (any(x$pts != stored)) stop(p, ": shipped rule does not reproduce ", sum(x$pts != stored), " stored scores")
  stopifnot(all(x$cls == m[[paste0("varviz_classification_", p)]]))
  set(m, j = paste0("raw_tag_sum_", p), value = x$raw_sum)
  set(m, j = paste0("pm1_pp3_cap_loss_", p), value = x$pm1_pp3_cap_loss)
  set(m, j = paste0("pp2_unscored_", p), value = x$pp2_unscored)
  set(m, j = paste0("pp2restored_pts_", p), value = x$pts_pp2)
  set(m, j = paste0("pp2restored_classification_", p), value = x$cls_pp2)
  set(m, j = paste0("pp2restored_am_raise_withheld_", p), value = x$am_raise_withheld_pp2)
}
m[, `:=`(engine_version = ref$version, engine_git_commit = ref$commit, universe_file = ref$universe,
         universe_sha256 = ref$universe_sha256, source_run = run, source_run_own_record = run_own)]
setorder(m, gene, Position, Variant)

f <- file.path(out, sprintf("universe_master_v%s.tsv.gz", ref$version))
fwrite(m, f, sep = "\t", quote = FALSE, na = "")
write_json(list(table = basename(f), sha256 = unname(tools::sha256sum(f)), rows = nrow(m), columns = ncol(m),
                built_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), engine_version = ref$version,
                engine_git_commit = ref$commit, universe = ref$universe, universe_sha256 = ref$universe_sha256,
                source_run = run, source_run_own_record = run_own, flags = ref$flags,
                rescore = "pp2restored_*: PP2 counted beside PM1; PM1 + PP3 cap of 4 points kept",
                column_names = names(m)),
           file.path(out, "universe_master_manifest.json"), pretty = TRUE, auto_unbox = TRUE)

# The rescore in the layout the panel scripts read (REVAL_DIR=<out>/classifications).
cl <- m[, .(gene, p_notation = Variant, pm1_pathway, tags_full, tags_blind,
            varviz_classification_full = pp2restored_classification_full, varviz_pts_full = pp2restored_pts_full,
            varviz_rule_full = ifelse(grepl("BA1", tags_full), "BA1 (stand-alone)", paste0("score ", pp2restored_pts_full, " pts")),
            varviz_classification_blind = pp2restored_classification_blind, varviz_pts_blind = pp2restored_pts_blind,
            varviz_rule_blind = ifelse(grepl("BA1", tags_blind), "BA1 (stand-alone)", paste0("score ", pp2restored_pts_blind, " pts")))]
for (g in unique(cl$gene)) fwrite(cl[gene == g], file.path(out, "classifications", paste0(g, "__dual.tsv")), sep = "\t", quote = FALSE)

cat(sprintf("wrote %s: %d variants, %d columns\n", f, nrow(m), ncol(m)))
lv <- c("Pathogenic", "Likely Pathogenic", "VUS-High", "VUS-Mid", "VUS-Low", "Likely Benign", "Benign")
for (p in c("full", "blind", "full_own_on")) {
  cat("\n==", p, "| rows: shipped rule, columns: PP2 restored ==\n")
  print(table(factor(m[[paste0("varviz_classification_", p)]], lv), factor(m[[paste0("pp2restored_classification_", p)]], lv)))
  cat("AM raise withheld by the rescore:", sum(m[[paste0("pp2restored_am_raise_withheld_", p)]]), "\n")
}
