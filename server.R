# server.R — VarViz app engine. Ported 2026-12-02 from server_20261128_freq.R, the
# benchmark-validated chain server_20261111 -> ... -> server_20261128_freq (see the
# copy headers below). Changes vs the
# 2026-10-23 release (backup: backup/server.R.bak-20261202-pre-port):
#  * PP2 missense-constraint gate (mis_z > 3.09, GeVIR < 10 fallback), PM1/PP2 gate,
#    AlphaMissense Pathogenic-boundary cap, PM1 + PP3 <= Strong, ClinGen VCEP max strength.
#  * PS1/PM5 self-match fix: the variant's own ClinVar record no longer scores PS1/PM5.
#  * Frequency fix + ClinGen frequency exception list, ON by default in the app.
#  * Opt-in (OFF): PP5, true PS1, REVEL-only PP3, curated VCEP rules, TP53 PM1/PM5 scope,
#    CADD Pejaver cutoffs, recessive BS1 at af_cutoff.
# Rule tables default to data/vcep/ and data/cancerhotspots_20261128/ (relative to the app
# directory); each VARVIZ_*_TSV environment variable overrides its default.
# 1.2.10: the variant's own ClinVar record. Any starred P/LP own record adds PS1
# (Pathogenic) / PS1_moderate (LP) to Pass-Full; >= 2 stars (P/LP/B/LB, no conflict)
# is also reported as the established Pass-Full call. Pass-Blind never uses it.
# Off in the benchmark harnesses, which score computed evidence.
# 1.2.15: the VCEP PM1/PM5 scope rules (data/vcep/scope_rules_20261128.tsv: TP53, GCK)
# are ON when unset.
for (.o in c("varviz.freq_fix", "varviz.freq_exceptions", "varviz.clinvar_established", "varviz.ps1_own_record", "varviz.vcep_scope"))
  if (is.null(getOption(.o))) do.call(options, setNames(list(TRUE), .o))
rm(.o)
# Three reference tables come from third parties and are not distributed with VarViz:
# gnomAD missense constraint (PP2 gate), Grantham distances and cancerhotspots.org TP53
# counts (expert-panel PM5 and PM1 rules). Stop at start-up when one is absent: without
# them PP2, PM5 and TP53 PM1 would be scored differently and nothing would say so.
local({
  need <- Sys.getenv("VARVIZ_MISZ_TSV", "data/vcep/gnomad_v4_misz.tsv")
  sr <- Sys.getenv("VARVIZ_SCOPE_RULES_TSV", "data/vcep/scope_rules_20261128.tsv")
  if (isTRUE(getOption("varviz.vcep_scope")) && file.exists(sr)) {
    v <- read.delim(sr, stringsAsFactors = FALSE)$value
    need <- c(need, file.path(dirname(sr), unique(v[grepl("\\.tsv$", v)])))
  }
  miss <- need[!file.exists(need)]
  if (length(miss)) stop("VarViz reference table(s) not found: ", paste(miss, collapse = ", "),
                         ". They are not distributed with the code. Run: python3 analyses/fetch_third_party_tables.py",
                         call. = FALSE)
})
#
# server_20261128_freq.R — copy of server_20261117_curated.R plus two opt-in
# frequency flags (both default FALSE, so the default run equals the curated copy):
#  * options(varviz.freq_fix = TRUE):
#    - gnomAD exome AND genome are read; PM2 and VCEP `af` rules use the pooled
#      exome+genome AF (AC sum / AN sum) when both cover the site, else the one that does,
#      BA1/BS1 use the joint (exome+genome) grpmax FAF95 over continental groups
#      afr/amr/eas/nfe/sas with AN >= 2000 and AC >= 2 (founder groups ignored);
#      falls back to max AF when no group qualifies.
#    - biallelic genes: PM2 below the gene's af_cutoff (was a fixed 1 %); BS1 stays
#      at 5 % unless options(varviz.freq_bs1_cutoff = TRUE), which puts BS1 at
#      af_cutoff too. Monoallelic thresholds unchanged. PM2 never fires with BA1/BS1.
#    - genes in VARVIZ_FREQ_RULES_TSV (data/vcep/freq_rules_20261210.tsv)
#      use their VCEP PM2/BS1/BS1_supporting/BA1 rules instead (all rows of a
#      criterion must hold).
#  * options(varviz.freq_exceptions = TRUE): variants in VARVIZ_FREQ_EXCEPTIONS_TSV
#    (freq_exceptions/frequency_exceptions_merged.tsv: ClinGen SVI BA1 exception
#    list + VCEP exceptions) have the criteria in its `blocks` column (BA1/BS1/BS2)
#    suppressed. Matched on gene + protein change, else gene + c. change.
#  * options(varviz.vcep_scope = TRUE): per-gene VCEP PM1 residue list and PM5
#    reference rules from VARVIZ_SCOPE_RULES_TSV (cspec_20261112/scope_rules_20261128.tsv;
#    TP53 only; PM1 also from cancerhotspots.org counts). PM5_strong (4 pts) added; stripped by BA1/BS1 and in the blind pass.
#  * options(varviz.cadd_pejaver = TRUE): CADD PP3 in the default cascade at
#    Pejaver 2022 cutoffs (Supporting >= 25.3, Moderate >= 28.1) instead of 28.1 / 35.
#
# server_20261117_curated.R — copy of server_20261117_flags.R plus:
#  * options(varviz.curated_vcep = TRUE): gene-specific ClinGen VCEP missense
#    rules from VARVIZ_CURATED_RULES_TSV (cspec_20261112/curated_rules_20261117.tsv):
#    not_applicable_missense drops PM1/PP2/PP3/BP4; pm1_residues restricts PM1 to
#    listed residues at the listed strength; revel_min/revel_max set PP3/BP4 from
#    the gene's REVEL cutoffs. Rows typed "other" are not applied. Applied before
#    the VCEP max-strength cap, never adds pathogenic evidence once BA1/BS1 fired.
#  * PP3_moderate_plus added to the BA1/BS1 strip lists (latent; 3-pt rung is off).
#
# server_20261117_flags.R — copy of server_20261116_ps1self.R plus two opt-in
# flags (both default FALSE, so the default run equals server_20261116_ps1self.R):
#  * options(varviz.ps1_nucleotide = TRUE): true PS1. Needs the variant's
#    c. change (highlight_df$hgvs_c, "NM_x.y:c.123A>G"). PS1 fires when ClinVar
#    has the same amino-acid change from a DIFFERENT c. change on the same
#    transcript accession (version ignored): Pathogenic -> PS1, LP -> PS1_moderate.
#    ClinVar entries on another transcript cannot be compared and are ignored.
#    PM5 is not added when PS1 fires.
#  * options(varviz.pp3_revel_only = TRUE): PP3/BP4 from REVEL alone at the
#    Pejaver 2022 (AJHG 109:2163, PMID 36413997, Table 2) thresholds, CADD only
#    when REVEL is missing; graded BP4 (BP4_moderate -2, BP4_strong -4).
#    No meta-predictor, DANN, AlphaMissense or conservation PP3.
#
# server_20261116_ps1self.R — copy of server_20261112_vcep.R with one change:
# a variant's OWN ClinVar entry no longer scores PS1 or PM5 (self-match fix).
#  * PS1 needs a different nucleotide change giving the same amino acid; the
#    engine has only the protein change, so an exact-AA match cannot be told
#    apart from the variant itself and PS1 is not awarded from it.
#  * PM5 now comes only from a DIFFERENT missense at the same codon, and is
#    evaluated even when the variant itself is in ClinVar.
#  * options(varviz.pp5_self = TRUE) scores the own entry as PP5 (1 pt,
#    retired criterion; for tool-comparison runs only). Default FALSE.
suppressMessages(library(dplyr))
suppressMessages(library(stringr))
suppressMessages(library(shiny))
suppressMessages(library(shinyjs))
suppressMessages(library(data.table))
suppressMessages(library(jsonlite))
suppressMessages(library(grid))
suppressMessages(library(cowplot))
suppressMessages(library(ggplot2))
suppressMessages(library(plotly))
suppressMessages(library(httr))
# UniProt entry JSON as text. Retries connection failures and the transient
# statuses 429/503 (five tries, exponential backoff capped at 60 s); any other
# HTTP error stops at once. Connection-level retry is load-bearing: those are
# the failures these fetches actually hit.
uniprot_get_text <- function(uniprotID, fields = NULL) {
  resp <- httr::RETRY("GET", paste0("https://rest.uniprot.org/uniprotkb/", uniprotID, ".json"),
                      query = if (!is.null(fields)) list(fields = fields),
                      httr::timeout(180), times = 5, pause_base = 5, pause_cap = 60,
                      terminate_on = setdiff(400:599, c(429L, 503L)), quiet = TRUE)
  if (httr::http_error(resp))
    stop("Error: ", httr::status_code(resp), " ", httr::http_status(resp)$reason)
  httr::content(resp, as = "text", encoding = "UTF-8")
}
suppressMessages(library(wordcloud))
# trackViewer/GenomicRanges/IRanges no longer needed — lollipops drawn natively in ggplot
theme_set(theme_cowplot(font_size=12))

# AlphaFold EBI answers 403 to download.file()'s default libcurl user-agent and
# 200 once one is sent. Set unconditionally: R ships a non-empty default that
# download.file() never puts on the wire, so an `if unset` guard never fires and
# the option is never assigned. Without this the AlphaMissense substitutions CSV
# can silently fail to load and the engine falls back to MyVariant/dbNSFP, whose
# scores differ enough to change a call.
options(HTTPUserAgent = sprintf(
  "VarViz/%s R/%s",
  tryCatch(readLines("VERSION", warn = FALSE)[1], error = function(e) "dev"),
  getRversion()))

# --- Unified VarViz plot theme for consistent axis fonts ---
# Typography tiers (vv_base_font / vv_big / vv_medium / vv_small) live in
# typography.R so they can be unit-tested without sourcing the full server.
source("typography.R", local = FALSE)

# DOLPHIN client — retired as the live PM1 Path 4 (the API's TLS cert lapsed and
# it is unreachable) but kept sourced for the validation scripts that compare MDS
# against its historical deltas. The runtime pathway is now MDS, below.
source("analyses/lib/dolphin.R", local = FALSE)

# Missense Disfavor Score (MDS) — offline PM1 Path 4. Reads a prebuilt Pfam
# PSSM table instead of the (now unreachable) DOLPHIN API; reproduces its deltas.
source("analyses/lib/pssm_lookup.R", local = FALSE)
# strip_clinvar_tags(): withholds the ClinVar-derived criteria so the same tag
# vector can be scored a second time without them. Written for the dual-pass
# benchmark; the application now reports both passes per variant.
source("analyses/lib/clinvar_blind.R", local = FALSE)
PM1_TAGS_ALL <- union(PM1_TAGS_ALL, "PM1_supporting")  # VCEP cap can emit it
# Loaded once at startup (~50 MB on disk / ~600 MB RAM). NULL if absent, in which
# case Path 4 is simply skipped.
# MANE -> UniProt canonical residue map (gene, mane_pos, canon_pos, aa), for genes
# whose two proteins number residues differently (1.2.23: on by default). An empty
# VARVIZ_MANE_MAP_TSV switches it off; every position is then used as given.
MANE_MAP <- local({
  f <- Sys.getenv("VARVIZ_MANE_MAP_TSV", "data/mane_canonical_map.tsv")
  if (!nzchar(f)) return(NULL)
  stopifnot(file.exists(f))
  m <- read.delim(f, stringsAsFactors = FALSE)
  stopifnot(all(c("gene", "mane_pos", "canon_pos", "aa") %in% colnames(m)))
  message("[numbering] MANE->canonical map loaded: ", length(unique(m$gene)), " genes")
  split(m, m$gene)
})
canonical_pos <- function(gene, pos, mut) {
  m <- MANE_MAP[[as.character(gene)]]
  if (is.null(m) || is.na(pos)) return(pos)
  wt <- tryCatch(substr(sub("^p\\.", "", aa3to1(mut)), 1, 1), error = function(e) "")
  r <- m[m$mane_pos == pos, , drop = FALSE]
  if (!nrow(r)) return(-1L)                 # MANE-only residue
  if (!identical(r$aa[1], wt)) return(pos)  # not MANE-numbered: leave as given
  as.integer(r$canon_pos[1])
}
MDS_TABLE <- tryCatch(pssm_table_load("data/pfam_pssm_human.rds"),
                      error = function(e) { message("[MDS] table not loaded: ", e$message); NULL })
# PM1 fires when the substitution is clearly disfavoured at its aligned column.
# Calibrated on VariBench (analyses/21_assess_mds.R): over 8,901 domain-resident
# missense (4,604 path / 4,297 benign) MDS separates the classes at AUC 0.785,
# and the -4 cutoff delivers LR+ 5.0 (sens 51%, spec 90%) — Moderate evidence by
# the ClinGen/Pejaver scale, matching PM1's own Moderate weight. Stricter cutoffs
# raise LR+ (>=11 at -8) but shed sensitivity; -4 is the balance point.
MDS_PM1_THRESHOLD <- -4
# Optional Strong tier, OFF by default (the shipped configuration is
# Moderate-only MDS); enable the exploratory tier with
# options(varviz.mds_tiered = TRUE). Two tiers only, matching the Tavtigian
# point scale (Moderate 2, Strong 4) — there is no half-step in ACMG/AMP, so
# the former "Moderate-plus" (+3) at MDS <= -8 was retired 2026-09-06: its LR+
# lands between Moderate (4.33) and Strong (18.7) on every benign arm tested
# (9.2 - 13.4) and is therefore reported as a confident Moderate.
# MDS <= -12 gives LR+ 17.0 (95% CI 10.8-26.7) on 33,190 genome-wide ClinVar
# 2-star missense (18,630 P / 14,560 B), below the 18.7 Strong cut-point, and
# 26.9 on 1-star-only variants (23.0 vs the ClinVar-benign arm of Kwon et al.
# 2026). It does NOT replicate against common population variants in genes with
# no disease association, where domain constraint does not imply gene constraint.
MDS_PM1_STRONG_THRESHOLD  <- -12   # PM1_strong (+4), LR+ ~17

# AlphaMissense supporting rung. The Bergquist 2025 ClinGen SVI calibration puts
# the developer threshold of 0.564 inside the indeterminate interval and begins
# supporting evidence at 0.792, so awarding a point at 0.564 credits a score the
# cited calibration treats as uninformative. Override with
# options(varviz.am_pp3_supporting = 0.564) to reproduce runs made before this
# moved.
AM_PP3_SUPPORTING <- 0.792
#
# Evidence-overlap constraint (one signal, one criterion):
#   * MDS is counted ONCE, under PM1 only. It never feeds PP3 and is never
#     summed with a pathway PM1: where both fire, the stronger is taken.
#   * Position conservation (PhyloP / PhastCons / GERP / ConSurf) that was
#     spent to reach PM1_strong (cons_used_for_pm1) is withheld from the PP3
#     conservation tier, so the same alignment signal is not scored twice.
#   * Sequence predictors (REVEL / CADD / AlphaMissense / meta-predictors) are
#     one evidence line, PP3, at the Pejaver-calibrated strength; agreement
#     among them never upgrades PP3 and never stands in for PS3.
#   * PP1 + PP4 (locus evidence) are capped jointly at PP1_PP4_CAP points.

# Gene-specific calibration stats core (OddsPath/LR+, ClinVar hgvsp parsing,
# gene_calibration assembly). Pure, no network — unit-tested standalone.
source("gene_calib_stats.R", local = FALSE)

theme_vv <- function() {
  theme(
    text         = element_text(family = "Helvetica"),
    axis.title   = element_text(size = vv_medium, face = "bold", family = "Helvetica"),
    axis.text    = element_text(size = vv_small, family = "Helvetica"),
    plot.margin  = unit(c(0.15, 0.3, 0.15, 0.3), "cm"),
    legend.position = "none"
  )
}

# Helper: add variant dotted lines to a plot (filtered to x-range)
add_variant_vlines <- function(p, highlight, xmax = Inf, xmin = 0, ymax = NULL) {
  if (is.null(highlight) || nrow(highlight) == 0 || !"prot_pos" %in% colnames(highlight)) return(p)
  h <- highlight[highlight$prot_pos >= xmin & highlight$prot_pos <= xmax, , drop = FALSE]
  if (nrow(h) == 0) return(p)
  p <- p + geom_vline(data = h, aes(xintercept = prot_pos),
                       linetype = "dashed", color = "black", linewidth = 0.45, alpha = 0.7)
  p
}

current_directory <- getwd()

# Single source of truth for the release, read from VERSION so the number cannot
# drift between the UI, the export header and the git tag. Exports carry it so a
# result can be tied to the code that produced it, which matters once
# classifications change between releases.
VARVIZ_VERSION <- tryCatch(trimws(readLines("VERSION", warn = FALSE)[1]),
                           error = function(e) "unknown")

# Runtime scratch. Downloads and debug dumps used to land in the app directory,
# which accumulates one <ACC>-F1-aa-substitutions.csv per gene visited plus a
# clinvar_debug_raw.json that is overwritten but never cleaned up. tempdir() is
# per-session and the OS reclaims it; set options(varviz.tmp_dir=) to keep the
# AlphaMissense CSVs across runs (worth it for the benchmark harness, which
# re-visits the same accessions).
VARVIZ_TMP_DIR <- getOption("varviz.tmp_dir", file.path(tempdir(), "varviz"))
dir.create(VARVIZ_TMP_DIR, recursive = TRUE, showWarnings = FALSE)
varviz_tmp <- function(...) file.path(VARVIZ_TMP_DIR, ...)

# AlphaMissense per-substitution CSV. The benchmark harnesses read this file
# back by path after get_mean_pathogenicity() downloads it, so resolution has to
# be shared rather than duplicated: an existing copy in the app directory (what
# every run before this wrote) wins, otherwise the scratch dir.
am_csv_path <- function(uid) {
  f <- paste0(uid, "-F1-aa-substitutions.csv")
  legacy <- file.path(current_directory, f)
  if (file.exists(legacy)) legacy else varviz_tmp(f)
}

load("data/VarViz.RData")
gene_list <- sort(gene_data$gene_name)  # safety sort; run presort_gene_data.R once to pre-sort in RData

# CCRS lazy store. The full ccrs_data table is ~431 MB in RAM (10.7M rows) but is
# only ever queried one gene at a time, so on the cloud we ship it as an indexed
# SQLite (data/ccrs.sqlite, built by analyses/26_build_varviz_sqlite.R) and load
# only the queried gene's rows. When the store is present we drop the in-memory
# table to reclaim the RAM; when it is absent (local dev / tests) ccrs_data from
# VarViz.RData is used instead. All CCRS access goes through ccrs_slice() below.
CCRS_DB <- tryCatch({
  if (file.exists("data/ccrs.sqlite")) {
    suppressMessages({ library(DBI); library(RSQLite) })
    DBI::dbConnect(RSQLite::SQLite(), "data/ccrs.sqlite", flags = RSQLite::SQLITE_RO)
  } else NULL
}, error = function(e) { message("[CCRS] sqlite open failed: ", e$message); NULL })
if (!is.null(CCRS_DB) && exists("ccrs_data")) rm(ccrs_data)  # reclaim ~431 MB

# One gene's CCRS rows, from the SQLite store if present else the in-memory table.
# Returns the same columns either way (ensembl_gene_name, uniprotAcc, aac_pos,
# aac_weighted_pct, ...), so all downstream code is backend-agnostic.
ccrs_slice <- function(gene_symbol, uniprot_id = NULL) {
  if (!is.null(CCRS_DB)) {
    r <- DBI::dbGetQuery(CCRS_DB, "SELECT * FROM ccrs WHERE ensembl_gene_name = :g",
                         params = list(g = gene_symbol))
    if (nrow(r) == 0 && !is.null(uniprot_id))
      r <- DBI::dbGetQuery(CCRS_DB,
             "SELECT * FROM ccrs WHERE uniprotAcc = :a OR uniprotAcc = :a1",
             params = list(a = uniprot_id, a1 = paste0(uniprot_id, "-1")))
    return(r)
  }
  if (exists("ccrs_data")) {
    r <- ccrs_data[ccrs_data$ensembl_gene_name == gene_symbol, ]
    if (nrow(r) == 0 && !is.null(uniprot_id))
      r <- ccrs_data[ccrs_data$uniprotAcc == uniprot_id |
                     ccrs_data$uniprotAcc == paste0(uniprot_id, "-1"), ]
    return(r)
  }
  data.frame()
}

# GeVIR percentiles — merged into gene_data by add_gevir_to_rdata.R
# GeVIR_pct: low = missense intolerant (supports PP2), high = missense tolerant (supports BP1)
# Falls back to NA gracefully if column absent (old RData without GeVIR merge)
if (!"GeVIR_pct" %in% colnames(gene_data)) {
  gene_data$GeVIR_pct <- NA_real_
  message("[GeVIR] Column not found in gene_data — run add_gevir_to_rdata.R to enable BP1/PP2 GeVIR support")
}

# ---- API Response Cache ----
# Caches API responses in memory so re-querying the same gene is instant.
# Each cache is a named list keyed by gene_name or uniprotID.
# Cache persists for the lifetime of the R session (cleared on app restart).
api_cache <- new.env(hash = TRUE, parent = emptyenv())
api_cache$pfam        <- list()   # uniprotID -> pfam data
api_cache$uniprot_ft  <- list()   # uniprotID -> uniprot feature data
api_cache$gnomad_api  <- list()   # gene_name -> gnomAD API JSON
api_cache$gnomad_data <- list()   # gene_name -> parsed gnomAD data (for density)
api_cache$clinvar     <- list()   # gene_name -> clinvar data
api_cache$alphafold   <- list()   # uniprotID -> alphafold CSV data
api_cache$af_plddt    <- list()   # uniprotID -> alphafold pLDDT JSON
api_cache$gene_info   <- list()   # gene_name -> UniProt gene info
api_cache$ncbi_summary <- list()  # gene_name -> NCBI gene summary text
api_cache$ccrs         <- list()  # gene_name -> CCRS protein-level data
api_cache$clingen      <- list()  # gene_name -> ClinGen gene validity (classification, MOI, disease)
api_cache$dbnsfp       <- list()  # gene:variant -> dbNSFP MyVariant.info data
api_cache$consurf      <- list()  # uniprotID -> ConSurf-DB parsed data.frame
api_cache$ucsc_cons    <- list()  # gene_name -> data.frame of per-AA conservation scores (PhyloP/PhastCons)
api_cache$orphadata_prev <- list()  # OMIM id -> Orphadata prevalence display string
api_cache$clinvar_hotspot <- list() # gene@af_cutoff@L -> logical vector: permutation-significant ClinVar hotspot per residue
api_cache$gene_calib   <- list()  # gene_name -> scored ClinVar arms for gene calibration

cache_get <- function(cache_name, key) {
  if (key %in% names(api_cache[[cache_name]])) {
    message("[Cache HIT] ", cache_name, " : ", key)
    return(api_cache[[cache_name]][[key]])
  }
  return(NULL)
}

cache_set <- function(cache_name, key, value) {
  api_cache[[cache_name]][[key]] <- value
  invisible(value)
}

# Out-of-band UniProt payloads. rest.uniprot.org intermittently serves large
# entries (Q12809/KCNH2 is ~200KB) at a few KB/s, which no client-side timeout
# can rescue -- and a failed fetch silently drops the domain/site PM1 pathways.
# Dropping <ACCESSION>.json here makes that gene's run reproducible offline.
UNIPROT_OVERRIDE_DIR <- getOption("varviz.uniprot_override_dir",
                                  "analyses/cache/uniprot")
ENSEMBL_OVERRIDE_DIR <- getOption("varviz.ensembl_override_dir",
                                  "analyses/cache/ensembl")
CLINVAR_OVERRIDE_DIR <- getOption("varviz.clinvar_override_dir",
                                  Sys.getenv("VARVIZ_CLINVAR_DIR",
                                             "analyses/cache/clinvar"))

# --- Orphadata prevalence lookup (OMIM -> ORPHAcode -> prevalence) -----------
# Enriches the UniProt "Involvement in Disease" table. Best-effort only: any
# failure, timeout, or missing mapping returns "—" so gene-info never blocks.
# Two-step chain matches api.orphadata.com/rd-cross-referencing + rd-epidemiology.
fetch_orphadata_prevalence <- function(omim_id) {
  omim_id <- trimws(gsub("MIM:", "", as.character(omim_id)))
  if (length(omim_id) == 0 || is.na(omim_id) || omim_id == "" || omim_id == "—")
    return("—")

  cached <- cache_get("orphadata_prev", omim_id)
  if (!is.null(cached)) return(cached)

  result <- tryCatch({
    r1 <- httr::GET(paste0("https://api.orphadata.com/rd-cross-referencing/omims/", omim_id),
                    httr::timeout(8), httr::accept("application/json"))
    if (httr::status_code(r1) != 200) return("—")
    j1 <- jsonlite::fromJSON(httr::content(r1, "text", encoding = "UTF-8"),
                             simplifyVector = FALSE)
    results <- j1$data$results
    if (is.null(results) || length(results) == 0) return("—")

    # Rank candidate ORPHAcodes: exact-OMIM subtype first (carries prevalence),
    # then any exact-OMIM match, else remainder.
    rank_one <- function(x) {
      refs <- vapply(x$ExternalReference, function(e) {
        if (!is.null(e$Source) && e$Source == "OMIM") as.character(e$Reference)
        else NA_character_
      }, character(1))
      exact   <- any(refs == omim_id, na.rm = TRUE)
      subtype <- grepl("subtype", tolower(if (is.null(x$Typology)) "" else x$Typology))
      if (exact && subtype) 1L else if (exact) 2L else 3L
    }
    best  <- results[[which.min(vapply(results, rank_one, integer(1)))]]
    orpha <- best$ORPHAcode
    if (is.null(orpha)) return("—")

    r2 <- httr::GET(paste0("https://api.orphadata.com/rd-epidemiology/orphacodes/", orpha),
                    httr::timeout(8), httr::accept("application/json"))
    if (httr::status_code(r2) != 200) return("—")
    j2 <- jsonlite::fromJSON(httr::content(r2, "text", encoding = "UTF-8"),
                             simplifyVector = FALSE)
    prev <- j2$data$results$Prevalence
    if (is.null(prev) || length(prev) == 0) return("—")

    # Collapse to one estimate per geography (prefer point prevalence).
    by_geo <- list(); geo_order <- character(0)
    for (p in prev) {
      cls <- if (is.null(p$PrevalenceClass)) "" else p$PrevalenceClass
      if (cls == "") next
      geo <- if (is.null(p$PrevalenceGeographic) || p$PrevalenceGeographic == "")
               "?" else p$PrevalenceGeographic
      is_point <- !is.null(p$PrevalenceType) && grepl("point", tolower(p$PrevalenceType))
      if (is.null(by_geo[[geo]])) geo_order <- c(geo_order, geo)
      if (is.null(by_geo[[geo]]) || (is_point && !isTRUE(by_geo[[geo]]$point)))
        by_geo[[geo]] <- list(cls = cls, point = is_point)
    }
    if (length(by_geo) == 0) return("—")
    lbl <- function(g) if (g == "United States") "US" else g

    # If both US and Worldwide are present, show only those two; otherwise
    # (either missing) show whatever geographies exist, US/Worldwide first.
    if (!is.null(by_geo[["United States"]]) && !is.null(by_geo[["Worldwide"]])) {
      return(paste0("US: ", by_geo[["United States"]]$cls,
                    "; Worldwide: ", by_geo[["Worldwide"]]$cls))
    }
    prio        <- c("United States", "Worldwide")
    ordered_geo <- c(intersect(prio, geo_order), setdiff(geo_order, prio))
    entries <- vapply(ordered_geo,
                      function(g) paste0(lbl(g), ": ", by_geo[[g]]$cls), character(1))
    if (length(entries) > 4)
      entries <- c(entries[1:4], paste0("+", length(entries) - 4, " more"))
    paste(entries, collapse = "; ")
  }, error = function(e) {
    message("[Orphadata] prevalence lookup failed for OMIM ", omim_id, ": ", e$message)
    "—"
  })

  cache_set("orphadata_prev", omim_id, result)
  result
}
#curl.cainfo = "/data/cacert.pem"

#function to extract the protein position
extract_protein_position <- function(uniprotID){ as.numeric(lapply(regmatches(uniprotID , gregexpr("[[:digit:]]+", uniprotID)), `[`, 1)) }

# Wild-type residue check. Nothing downstream looks at the reference letter --
# extract_protein_position() takes the digits and every track (domain, CCRS,
# conservation, MDS, AlphaMissense) is read at that position -- so p.I554N on a
# protein carrying V at 554 scores a residue the user did not mean, silently.
# The cause is usually numbering from a different isoform or transcript, or a
# typo; both need the user to see it rather than a plausible-looking result.
AA3_TO_1 <- c(Ala="A",Arg="R",Asn="N",Asp="D",Cys="C",Gln="Q",Glu="E",Gly="G",
              His="H",Ile="I",Leu="L",Lys="K",Met="M",Phe="F",Pro="P",Ser="S",
              Thr="T",Trp="W",Tyr="Y",Val="V",Ter="*",Sec="U")

parse_protein_sub <- function(v) {
  b  <- sub("^p\\.", "", as.character(v))
  m3 <- regmatches(b, regexec("^([A-Za-z]{3})([0-9]+)([A-Za-z]{3}|Ter|\\*)$", b))[[1]]
  if (length(m3) == 4) {
    return(list(ref = unname(AA3_TO_1[m3[2]]), pos = as.integer(m3[3]),
                alt = if (m3[4] %in% c("Ter", "*")) "*" else unname(AA3_TO_1[m3[4]])))
  }
  m1 <- regmatches(b, regexec("^([A-Za-z])([0-9]+)([A-Za-z*])$", b))[[1]]
  if (length(m1) == 4) {
    return(list(ref = toupper(m1[2]), pos = as.integer(m1[3]), alt = toupper(m1[4])))
  }
  list(ref = NA_character_, pos = NA_integer_, alt = NA_character_)
}

# Returns the mismatching variants, or NULL when every one agrees with the
# canonical sequence. A variant whose reference letter cannot be parsed is left
# alone: this check is about disagreement, not about re-validating notation.
# A variant numbered on the MANE Select protein is not a mismatch either: when
# the map carries the stated residue at that MANE position, canonical_pos()
# moves it to the canonical residue before any track is read.
check_reference_residues <- function(muts, seq, gene = NULL) {
  if (is.null(seq) || !nzchar(seq)) return(NULL)
  mane <- if (is.null(gene)) NULL else MANE_MAP[[as.character(gene)]]
  rows <- lapply(muts, function(v) {
    pr <- parse_protein_sub(v)
    if (is.na(pr$ref) || is.na(pr$pos)) return(NULL)
    if (!is.null(mane) && any(mane$mane_pos == pr$pos & mane$aa == pr$ref)) return(NULL)
    obs <- if (pr$pos >= 1 && pr$pos <= nchar(seq)) substr(seq, pr$pos, pr$pos) else NA_character_
    if (!is.na(obs) && obs == pr$ref) return(NULL)
    data.frame(variant = as.character(v), pos = pr$pos, stated = pr$ref,
               found = if (is.na(obs)) paste0("nothing - the protein is ", nchar(seq), " aa") else obs,
               stringsAsFactors = FALSE)
  })
  rows <- do.call(rbind, rows)
  if (is.null(rows) || !nrow(rows)) NULL else rows
}

# Only missense input is scored. Synonymous (p.Pro72Pro, p.P72=) is assessed on
# splicing and nonsense (p.Arg5Ter, p.R5*, p.R5X) on PVS1, neither of which this
# tool models; scoring them gave missense criteria (PM1, PM5, PP2) to variants
# they do not apply to. Returns "synonymous", "nonsense" or NA (missense) per
# variant. Callers skip the non-NA ones and say so.
non_missense_class <- function(muts) {
  vapply(muts, function(v) {
    v <- as.character(v)
    if (grepl("^(p\\.)?[A-Za-z]{1,3}[0-9]+=$", v)) return("synonymous")
    pr <- parse_protein_sub(v)
    if (is.na(pr$ref) || is.na(pr$alt)) return(NA_character_)
    if (pr$alt %in% c("*", "X")) return("nonsense")
    if (pr$ref == pr$alt) "synonymous" else NA_character_
  }, character(1), USE.NAMES = FALSE)
}

# VarViz is protein-level: every coordinate (AlphaFold, AlphaMissense, UniProt
# features, Pfam) is on the UniProt canonical isoform. Coding or genomic HGVS
# must be REFUSED rather than coerced. The "p." prefix was previously prepended
# to whatever the user typed, so "c.289C>T" became "p.c.289C>T" and
# extract_protein_position() -- which takes the first digit run -- returned 289,
# scoring an unrelated residue with no error. "NM_000388.4:c.2968G>A" returned
# 388, the transcript version. Silent wrong answers, so parse strictly.
split_variant_input <- function(txt) {
  raw <- trimws(strsplit(txt, "[,\n;]")[[1]])
  raw <- raw[nzchar(raw)]
  # A protein accession prefix is legitimate (NP_000379.2:p.Arg334Trp); drop it
  # so it cannot be mistaken for the position. Any other prefix stays put and
  # falls through to the reject below.
  raw <- sub("^[A-Za-z0-9_.]+:(?=[Pp]\\.)", "", raw, perl = TRUE)
  ok <- grepl("^(p\\.)?[A-Za-z]{1,3}[0-9]+[A-Za-z]{1,3}$", raw)
  list(ok  = ifelse(grepl("^p\\.", raw[ok], ignore.case = TRUE),
                    raw[ok], paste0("p.", raw[ok])),
       bad = raw[!ok])
}

# Function to fetch UniProt features for a given UniProt ID
extract_pfam <- function(uniprotID) {
  cached <- cache_get("pfam", uniprotID)
  if (!is.null(cached)) {
    message("[Pfam] Cache hit for: ", uniprotID)
    return(cached)
  }
  tryCatch({
    # Build the request
    # This is the load-bearing UniProt call: it supplies prot_len and the domain
    # architecture, so a failure here yields pfam_data = NULL, which in turn
    # strips the domain PM1 pathway, leaves mds_entry_name unresolved (so MDS
    # cannot score) and crashes pfamplot() on `-prot_len`. It previously ran on
    # the default timeout while the lighter gene-info call below allowed 30s;
    # rest.uniprot.org routinely takes ~9s for a full feature payload, so give it
    # the same headroom and retry the transient failures.
    # Parse Uniprot JSON response
    pfam_data <- fromJSON(uniprot_get_text(uniprotID, "accession,id,protein_name,gene_primary,ft_repeat,ft_region,ft_domain,ft_compbias,ft_coiled,ft_motif,ft_zn_fing,ft_transmem,ft_topo_dom,ft_intramem,length,sequence"))
    # Define pfam domain color palette
    color_palette <- c("#2dcf00", "#ff5353", "#5b5bff", "#ebd61d", "#ba21e0",
                       "#ff9c42", "#ff7dff", "#b9264f", "#baba21", "#c48484",
                       "#1f88a7", "#cafeb8", "#4a9586", "#ceb86c", "#0e180f")
    # Create a list to store used colors for each feature type
    used_colors <- list()

    # Function to process features of a each type
    process_feature_type <- function(features, feature_type) {
      type_features <- features[features$type == feature_type, ]
      if (nrow(type_features) == 0) return(NULL)
      
      # Get available colors (excluding those used by other types)
      available_colors <- setdiff(color_palette, unlist(used_colors))
      
      # If we've used all colors, reset the available colors
      if (length(available_colors) == 0) {
        available_colors <- color_palette
      }
      
      # Assign colors, cycling through the available colors if needed
      colors <- rep_len(available_colors, nrow(type_features))
      
      # Update the used colors for this feature type
      used_colors[[feature_type]] <<- unique(colors)

      data.frame(
        type = type_features$type,
        description = type_features$description,
        start = type_features$location$start$value,
        end = type_features$location$end$value,
        color = colors,
        stringsAsFactors = FALSE
      )
    }
    
    # Get unique feature types
    feature_types <- unique(pfam_data$features$type)
    
    # Process each feature type and add to pfam_data
    for (feature_type in feature_types) {
      processed_df <- process_feature_type(pfam_data$features, feature_type)
      if (!is.null(processed_df)) {
        pfam_data[[feature_type]] <- processed_df
      }
    }
    #protein Length
    pfam_data$length <- pfam_data$sequence$length
    cache_set("pfam", uniprotID, pfam_data)
    return(pfam_data)
  }, error = function(e) {
    message("[Pfam] FAILED for ", uniprotID, ": ", e$message)
    # Load-bearing, per the comment above: a NULL here strips the domain PM1
    # pathway and leaves MDS unable to score, while row counts stay correct.
    # NULL still lets the app degrade gracefully; the sentinel lets the
    # benchmark harness refuse to cache a gene that lost this payload.
    options(varviz.uniprot_failed =
              union(getOption("varviz.uniprot_failed", character(0)), uniprotID))
    return(NULL) # Return NULL on error
  })
}


# --- Gene Info from UniProt (for GeneInfo tab) ----#
extract_gene_info_uniprot <- function(uniprotID, gene_name) {
  cached <- cache_get("gene_info", uniprotID)
  if (!is.null(cached)) {
    message("[GeneInfo] Cache hit for: ", uniprotID)
    return(cached)
  }
  tryCatch({
    ov <- file.path(UNIPROT_OVERRIDE_DIR, paste0(uniprotID, ".json"))
    raw_json <- if (file.exists(ov)) {
      message("[GeneInfo] Using local UniProt payload: ", ov)
      paste(readLines(ov, warn = FALSE), collapse = "")
    } else {
      message("[GeneInfo] Fetching UniProt data for: ", uniprotID)
      uniprot_get_text(uniprotID)
    }
    jdata <- fromJSON(raw_json, simplifyVector = FALSE)
    
    message("[GeneInfo] JSON parsed successfully. Top-level keys: ", 
            paste(names(jdata), collapse = ", "))
    
    # --- Gene Name ---
    primary_gene <- tryCatch({
      g <- jdata$genes[[1]]$geneName$value
      if (is.null(g)) gene_name else g
    }, error = function(e) gene_name)
    
    message("[GeneInfo] Gene: ", primary_gene)
    
    # --- Synonyms ---
    synonyms <- tryCatch({
      syns <- jdata$genes[[1]]$synonyms
      if (!is.null(syns) && length(syns) > 0) {
        paste(sapply(syns, function(s) s$value), collapse = ", ")
      } else {
        # Also check alternative names in protein description
        alt <- jdata$proteinDescription$alternativeNames
        if (!is.null(alt) && length(alt) > 0) {
          paste(sapply(alt, function(a) {
            if (!is.null(a$fullName$value)) a$fullName$value else ""
          }), collapse = ", ")
        } else "—"
      }
    }, error = function(e) "—")
    
    # --- Protein Name ---
    protein_name <- tryCatch({
      rec <- jdata$proteinDescription$recommendedName$fullName$value
      if (is.null(rec)) {
        # Fallback to submitted name
        sub <- jdata$proteinDescription$submissionNames[[1]]$fullName$value
        if (is.null(sub)) "Unknown protein" else sub
      } else rec
    }, error = function(e) "Unknown protein")
    
    # --- Protein Length ---
    prot_length <- tryCatch({
      l <- jdata$sequence$length
      if (is.null(l)) "—" else as.character(l)
    }, error = function(e) "—")
    
    # --- Function ---
    func_text <- tryCatch({
      comments <- jdata$comments
      if (is.null(comments) || length(comments) == 0) return("No function annotation available.")
      
      func_comments <- Filter(function(c) {
        !is.null(c$commentType) && c$commentType == "FUNCTION"
      }, comments)
      
      if (length(func_comments) > 0) {
        all_texts <- lapply(func_comments, function(fc) {
          if (!is.null(fc$texts) && length(fc$texts) > 0) {
            paste(sapply(fc$texts, function(t) {
              if (!is.null(t$value)) t$value else ""
            }), collapse = " ")
          } else ""
        })
        result <- paste(unlist(all_texts), collapse = " ")
        if (nchar(trimws(result)) == 0) "No function annotation available." else trimws(result)
      } else "No function annotation available."
    }, error = function(e) {
      message("[GeneInfo] Function extraction error: ", e$message)
      "No function annotation available."
    })
    
    message("[GeneInfo] Function text length: ", nchar(func_text))
    
    # --- Disease Involvement ---
    disease_info <- tryCatch({
      comments <- jdata$comments
      if (is.null(comments) || length(comments) == 0) {
        return(data.frame(Disease = character(), Description = character(),
                          MIM = character(), Notes = character(), stringsAsFactors = FALSE))
      }
      
      disease_comments <- Filter(function(c) {
        !is.null(c$commentType) && c$commentType == "DISEASE"
      }, comments)
      
      message("[GeneInfo] Found ", length(disease_comments), " disease comments")
      
      if (length(disease_comments) > 0) {
        disease_rows <- lapply(disease_comments, function(dc) {
          d_name <- tryCatch({
            v <- dc$disease$diseaseId
            if (is.null(v)) "—" else v
          }, error = function(e) "—")
          
          d_desc <- tryCatch({
            v <- dc$disease$description
            if (is.null(v)) "—" else v
          }, error = function(e) "—")
          
          d_mim <- tryCatch({
            ref <- dc$disease$diseaseCrossReference
            if (!is.null(ref) && !is.null(ref$database) && ref$database == "MIM") {
              ref$id
            } else "—"
          }, error = function(e) "—")
          
          d_note <- tryCatch({
            if (!is.null(dc$texts) && length(dc$texts) > 0) {
              paste(sapply(dc$texts, function(t) {
                if (!is.null(t$value)) t$value else ""
              }), collapse = " ")
            } else if (!is.null(dc$note) && !is.null(dc$note$texts) && length(dc$note$texts) > 0) {
              paste(sapply(dc$note$texts, function(t) {
                if (!is.null(t$value)) t$value else ""
              }), collapse = " ")
            } else "—"
          }, error = function(e) "—")
          
          data.frame(Disease = d_name, Description = d_desc,
                     MIM = d_mim, Prevalence = fetch_orphadata_prevalence(d_mim),
                     Notes = d_note, stringsAsFactors = FALSE)
        })
        do.call(rbind, disease_rows)
      } else {
        data.frame(Disease = character(), Description = character(),
                   MIM = character(), Notes = character(), stringsAsFactors = FALSE)
      }
    }, error = function(e) {
      message("[GeneInfo] Disease extraction error: ", e$message)
      data.frame(Disease = character(), Description = character(),
                 MIM = character(), Notes = character(), stringsAsFactors = FALSE)
    })
    
    # --- Cross-references (OMIM, Ensembl, HGNC) ---
    xrefs <- tryCatch({
      x <- jdata$uniProtKBCrossReferences
      if (is.null(x)) list() else x
    }, error = function(e) list())
    
    extract_xref_ids <- function(xrefs, db_name) {
      hits <- Filter(function(x) !is.null(x$database) && x$database == db_name, xrefs)
      if (length(hits) > 0) {
        paste(sapply(hits, function(h) h$id), collapse = ", ")
      } else NULL
    }
    
    omim_ids    <- extract_xref_ids(xrefs, "MIM")
    ensembl_ids <- extract_xref_ids(xrefs, "Ensembl")
    hgnc_ids    <- extract_xref_ids(xrefs, "HGNC")
    
    message("[GeneInfo] OMIM: ", omim_ids, " | Ensembl: ", 
            if(is.null(ensembl_ids)) "NULL" else substr(ensembl_ids, 1, 30),
            " | HGNC: ", hgnc_ids)
    
    # --- Build external links as list of list(name, url, label) ---
    links <- list()
    
    # DECIPHER
    links[[length(links)+1]] <- list(
      name = "DECIPHER",
      url  = paste0("https://www.deciphergenomics.org/gene/", primary_gene, "/overview"),
      label = primary_gene
    )
    
    # AlphaFold
    links[[length(links)+1]] <- list(
      name = "AlphaFold",
      url  = paste0("https://alphafold.ebi.ac.uk/search/text/", uniprotID),
      label = uniprotID
    )
    
    # OMIM
    if (!is.null(omim_ids)) {
      omim_first <- trimws(strsplit(omim_ids, ",")[[1]][1])
      links[[length(links)+1]] <- list(
        name = "OMIM",
        url  = paste0("https://www.omim.org/entry/", omim_first),
        label = omim_first
      )
    }
    
    # Ensembl
    if (!is.null(ensembl_ids)) {
      ens_first <- trimws(strsplit(ensembl_ids, ",")[[1]][1])
      links[[length(links)+1]] <- list(
        name = "Ensembl",
        url  = paste0("https://www.ensembl.org/Homo_sapiens/Transcript/Summary?t=", ens_first),
        label = ens_first
      )
    }
    
    # HGNC
    if (!is.null(hgnc_ids)) {
      hgnc_first <- trimws(strsplit(hgnc_ids, ",")[[1]][1])
      hgnc_num <- gsub("HGNC:", "", hgnc_first)
      links[[length(links)+1]] <- list(
        name = "HGNC",
        url  = paste0("https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/", hgnc_first),
        label = hgnc_first
      )
    }
    
    # UniProt
    links[[length(links)+1]] <- list(
      name = "UniProt",
      url  = paste0("https://www.uniprot.org/uniprotkb/", uniprotID, "/entry"),
      label = uniprotID
    )
    
    # PanelApp
    links[[length(links)+1]] <- list(
      name = "PanelApp",
      url  = paste0("https://panelapp.genomicsengland.co.uk/panels/entities/", primary_gene),
      label = primary_gene
    )
    
    # GenCC
    if (!is.null(hgnc_ids)) {
      hgnc_first <- trimws(strsplit(hgnc_ids, ",")[[1]][1])
      links[[length(links)+1]] <- list(
        name = "GenCC",
        url  = paste0("https://search.thegencc.org/genes/", hgnc_first),
        label = primary_gene
      )
    }
    
    # ClinGen
    if (!is.null(hgnc_ids)) {
      hgnc_first <- trimws(strsplit(hgnc_ids, ",")[[1]][1])
      links[[length(links)+1]] <- list(
        name = "ClinGen",
        url  = paste0("https://search.clinicalgenome.org/kb/genes/", hgnc_first),
        label = primary_gene
      )
    }
    
    # Medline
    links[[length(links)+1]] <- list(
      name = "Medline",
      url  = paste0("https://medlineplus.gov/genetics/gene/", tolower(primary_gene), "/"),
      label = primary_gene
    )
    
    # TRAP-Score
    links[[length(links)+1]] <- list(
      name = "TRAP-Score",
      url  = paste0("https://trap-score.org/Search?query=", primary_gene),
      label = primary_gene
    )
    
    # Gene2Phenotype
    links[[length(links)+1]] <- list(
      name = "Gene2Phenotype",
      url  = paste0("https://www.ebi.ac.uk/gene2phenotype/gene/", primary_gene),
      label = primary_gene
    )
    
    # GTEx
    links[[length(links)+1]] <- list(
      name = "GTEx",
      url  = paste0("https://gtexportal.org/home/gene/", primary_gene),
      label = primary_gene
    )
    
    # ConSurf-DB
    links[[length(links)+1]] <- list(
      name = "ConSurf-DB",
      url  = paste0("https://consurfdb.tau.ac.il/scripts/display_db.cgi?pdb_ID=", uniprotID, "&view_chain=A"),
      label = uniprotID
    )
    
    # Allele Frequency App (Ware et al.)
    links[[length(links)+1]] <- list(
      name = "AF Calculator",
      url  = "https://cardiodb.org/allelefrequencyapp/",
      label = "CardioDB"
    )
    
    result <- list(
      gene_name    = primary_gene,
      uniprot_id   = uniprotID,
      synonyms     = synonyms,
      protein_name = protein_name,
      length       = prot_length,
      function_text = func_text,
      diseases     = disease_info,
      links        = links,
      hgnc_id      = if (!is.null(hgnc_ids)) trimws(strsplit(hgnc_ids, ",")[[1]][1]) else NULL
    )
    
    message("[GeneInfo] Successfully extracted gene info for ", primary_gene)
    cache_set("gene_info", uniprotID, result)
    return(result)
    
  }, error = function(e) {
    message("[GeneInfo] FAILED for ", uniprotID, ": ", e$message)
    # NULL is right for the app -- the page degrades gracefully. It is NOT right
    # for the benchmark harness, where a missing UniProt payload silently drops
    # the domain/site PM1 pathways and corrupts the gene's numbers while row
    # counts stay correct. Record the failure so callers that cannot tolerate it
    # (analyses/*_harness.R) can refuse to write a checkpoint.
    options(varviz.uniprot_failed =
              union(getOption("varviz.uniprot_failed", character(0)), uniprotID))
    return(NULL)
  })
}

# --- Alphafold ----#
# --- Confidence Assignment ---
confidence_colors <- c(
  "Very low (pLDDT 0-50)" = "orange",
  "Low (pLDDT 50-70)" = "yellow",
  "Confident (pLDDT 70-90)" = "lightblue",
  "Very high (pLDDT 90-100)" = "blue"
)

# Function to classify confidence
classify_confidence <- function(pLDDT) {
  sapply(pLDDT, function(x) {
    if (x >= 90) {
      return("Very high (pLDDT 90-100)")
    } else if (x >= 70) {
      return("Confident (pLDDT 70-90)")
    } else if (x >= 50) {
      return("Low (pLDDT 50-70)")
    } else {
      return("Very low (pLDDT 0-50)")
    }
  })
}

extract_alphafold_plddt <- function(uniprotID) {
  cached <- cache_get("af_plddt", uniprotID)
  if (!is.null(cached)) { message("[AlphaFold pLDDT] Cache hit for: ", uniprotID); return(cached) }
  
  # Try multiple AlphaFold versions (v6 newest → v2 oldest)
  # Also try fragment suffixes (-F1, -F2) for multi-fragment predictions
  versions <- c("v6", "v4", "v3", "v2")
  json_raw <- NULL
  
  for (ver in versions) {
    url <- paste0("https://alphafold.ebi.ac.uk/files/AF-", uniprotID, "-F1-confidence_", ver, ".json")
    message("[AlphaFold pLDDT] Trying: ", url)
    
    json_raw <- tryCatch({
      lines <- readLines(url, warn = FALSE)
      if (length(lines) > 0 && nchar(paste(lines, collapse = "")) > 10) lines else NULL
    }, error = function(e) NULL)
    
    if (!is.null(json_raw)) {
      message("[AlphaFold pLDDT] Found data with version ", ver)
      break
    }
  }
  
  # If all versions failed, return NULL
  if (is.null(json_raw) || length(json_raw) == 0) {
    message("[AlphaFold pLDDT] No data for ", uniprotID, " across versions ", paste(versions, collapse=", "))
    return(NULL)
  }
  
  # Try to parse JSON safely
  json_data <- tryCatch({
    fromJSON(paste(json_raw, collapse = ""))
  }, error = function(e) {
    message("[AlphaFold pLDDT] JSON parsing failed. Skipping.")
    return(NULL)
  })
  
  # Validate required fields
  if (is.null(json_data$residueNumber) ||
      is.null(json_data$confidenceScore) ||
      length(json_data$residueNumber) == 0) {
    
    message("[AlphaFold pLDDT] Missing or empty fields. Skipping.")
    return(NULL)
  }
  
  # Build dataframe
  af <- data.frame(
    residueNumber = json_data$residueNumber,
    confidenceScore = ifelse(is.na(json_data$confidenceScore), 0, json_data$confidenceScore)
  )
  
  # Confidence category
  af$confidenceCategory <- classify_confidence(af$confidenceScore)
  
  # Factor matching your colors
  af$Confidence_Level <- factor(
    af$confidenceCategory,
    levels = names(confidence_colors)
  )
  
  cache_set("af_plddt", uniprotID, af)
  return(af)
}


# Function to create the AlphaFold plot
plot_pLDDT <- function(af, highlight = data.frame(), prot_length = NULL) {
  if (is.null(af) || nrow(af) == 0) {
    p <- ggplot() + 
      ggplot2::annotate(geom = "text", x = 0.5, y = 0.5, 
                        label = "AlphaFold pLDDT data not available for this protein", 
                        size = 4.5, color = "#94a3b8", fontface = "italic") +
      labs(y = "AlphaFold\npLDDT") +
      theme_bw(base_size = vv_medium) + theme_vv() +
      theme(axis.title.x = element_blank(),
            axis.text = element_blank(), axis.ticks = element_blank(),
            panel.grid = element_blank())
    return(p)
  }
  xmax <- if (!is.null(prot_length) && prot_length > 0) prot_length else max(af$residueNumber, na.rm = TRUE)
  
  # Define confidence colors
  confidence_colors <- c(
    "Very low (pLDDT 0-50)" = "orange",
    "Low (pLDDT 50-70)" = "yellow", 
    "Confident (pLDDT 70-90)" = "lightblue",
    "Very high (pLDDT 90-100)" = "blue"
  )
  
  # Create the plot
  p <- ggplot(af, aes(x = residueNumber, y = confidenceScore)) +
    geom_bar(aes(fill = Confidence_Level), stat = "identity", width = 1) +
    scale_fill_manual(values = confidence_colors) +
    geom_hline(yintercept = 50, colour = "#BB0000", linetype = "dashed", alpha = 0.7) +
    labs(x = "", y = "AlphaFold\npLDDT") +
    scale_x_continuous(limits = c(-xmax * 0.01, xmax + xmax * 0.01), expand = c(0,0)) +
    theme_minimal(base_size = vv_medium) +
    theme_vv()
  
  p <- add_variant_vlines(p, highlight, xmax = xmax)
  
  return(p)
}

# Function to get mean pathogenicity data
get_mean_pathogenicity <- function(uniprotID) {
  cached <- cache_get("alphafold", uniprotID)
  if (!is.null(cached)) { message("[AlphaFold Path] Cache hit for: ", uniprotID); return(cached) }
  
  destination_path <- am_csv_path(uniprotID)
  
  # Try multiple filename patterns (AlphaMissense data)
  urls <- c(
    paste0("https://alphafold.ebi.ac.uk/files/AF-", uniprotID, "-F1-aa-substitutions.csv"),
    paste0("https://alphafold.ebi.ac.uk/files/AF-", uniprotID, "-F1-aa-substitutions-v1.csv")
  )
  
  ok <- FALSE
  for (url in urls) {
    message("[AlphaFold] Trying: ", url)
    ok <- tryCatch({
      download.file(url, destination_path, mode = "wb", quiet = TRUE)
      file.exists(destination_path) && file.size(destination_path) > 0
    }, error = function(e) FALSE, warning = function(w) FALSE)
    if (ok) {
      message("[AlphaFold] Found substitution data at: ", url)
      break
    }
  }
  
  # If all downloads failed or file is empty, skip
  if (!ok) {
    message("[AlphaFold] No substitution data found for ", uniprotID, ". Skipping.")
    return(NULL)
  }
  
  # Read CSV safely
  afs_data <- tryCatch({
    fread(destination_path)
  }, error = function(e) {
    message("[AlphaFold] Could not read CSV. Skipping.")
    return(NULL)
  })
  
  if (is.null(afs_data) || nrow(afs_data) == 0) {
    message("[AlphaFold] File contained no rows. Skipping.")
    return(NULL)
  }
  
  # Compute mean pathogenicity
  mean_data <- afs_data %>%
    mutate(Position = as.numeric(substr(protein_variant, 2, nchar(protein_variant) - 1))) %>%
    group_by(Position) %>%
    summarise(
      mean_pathogenicity = mean(am_pathogenicity, na.rm = TRUE),
      variants = paste(protein_variant[am_pathogenicity >= 0.564], collapse = ", ")
    ) %>%
    mutate(
      category = case_when(
        mean_pathogenicity < 0.34 ~ "Benign",
        mean_pathogenicity < 0.564 ~ "Uncertain",
        TRUE ~ "Pathogenic"
      )
    )
  
  cache_set("alphafold", uniprotID, mean_data)
  return(mean_data)
}


# Function to create the mean Path scores plot
plot_afmps <- function(mean_data, highlight = data.frame(), prot_length = NULL) {
  if (is.null(mean_data) || nrow(mean_data) == 0) {
    p <- ggplot() + 
      ggplot2::annotate(geom = "text", x = 0.5, y = 0.5, 
                        label = "AlphaFold Mean Pathogenicity data not available for this protein", 
                        size = 4.5, color = "#94a3b8", fontface = "italic") +
      labs(y = "AF Mean\nPathogenicity") +
      theme_bw(base_size = vv_medium) + theme_vv() +
      theme(axis.title.x = element_blank(),
            axis.text = element_blank(), axis.ticks = element_blank(),
            panel.grid = element_blank())
    return(p)
  }
  xmax <- if (!is.null(prot_length) && prot_length > 0) prot_length else max(mean_data$Position, na.rm = TRUE)
  
  # Define color scale matching the image
  color_scale <- c(
    "Benign" = "#1E90FF",      # Dodger blue
    "Uncertain" = "#FFD700",   # Gold
    "Pathogenic" = "#FF4500"   # OrangeRed
  )

  # Create bar chart with gradient coloring
  p <- ggplot(mean_data, aes(x = Position, y = mean_pathogenicity, fill = category,
                                   text = paste("Position:", Position,
                                                "<br>AF Mean Pathogenicity:", round(mean_pathogenicity, 3),
                                                "<br>Category:", category,
                                                "<br>Pathogenic Variants:", variants))) +
    geom_col(width = 0.8) +
    scale_fill_manual(values = color_scale) +
    geom_hline(yintercept = 0.34, linetype = "dashed", color = "gray50") +
    geom_hline(yintercept = 0.564, linetype = "dashed", color = "gray50") +
    ggplot2::annotate(geom = "text", x = xmax * 0.05, y = 0.17, label = "Benign", color = "gray30", size = 3) +
    ggplot2::annotate(geom = "text", x = xmax * 0.05, y = 0.45, label = "Uncertain", color = "gray30", size = 3) +
    ggplot2::annotate(geom = "text", x = xmax * 0.05, y = 0.78, label = "Pathogenic", color = "gray30", size = 3) +
    labs(x = "", y = "AF Mean\nPathogenicity") +
    scale_x_continuous(limits = c(-xmax * 0.01, xmax + xmax * 0.01), expand = c(0,0)) +
    theme_minimal(base_size = vv_medium) +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor.x = element_blank()) +
    theme_vv()

  p <- add_variant_vlines(p, highlight, xmax = xmax)

  return(p)
}

 #Extract Clinvar data
 # --- ClinVar data via NCBI E-utilities API ----#
 # A record is missense only when its title carries a protein substitution to a
 # different residue, e.g. "(p.Val491Ile)". The typing below defaults to missense,
 # so intronic and other records with no protein change (c.2398+7G>C) were counted
 # as missense in the hotspot window and its benign-ratio check. Applied on every
 # return path because primed and cached tables hold the old label.
 clinvar_fix_type <- function(d) {
   if (!is.data.frame(d) || !nrow(d) || !all(c("name", "type") %in% names(d))) return(d)
   m <- regmatches(d$name, regexec("\\(p\\.([A-Z][a-z]{2})[0-9]+([A-Z][a-z]{2})\\)", d$name))
   sub_ok <- vapply(m, function(x) length(x) == 3 && x[2] != x[3] && x[3] != "Ter", logical(1))
   d$type[d$type %in% "missense_variant" & !sub_ok] <- "lof_variant"   # "lof_variant" = every non-missense
   d
 }

 extract_clinvar <- function(gene_name, clinsig = c("path", "benign")){
   clinsig <- match.arg(clinsig)
   ck <- paste0(gene_name, ":", clinsig)
   cached <- cache_get("clinvar", ck)
   if (!is.null(cached)) { message("[ClinVar] Cache hit for: ", ck); return(clinvar_fix_type(cached)) }

   # A primed copy stands in for the API. eutils truncates under concurrent load
   # rather than erroring: a gene comes back with a fraction of its records and
   # the run continues, so PM5 and PS1 thin out and the ClinVar density feeding
   # the PM1 hotspot pathway collapses with the row count intact. Six concurrent
   # runs produced five different record counts for PTEN. Priming once and
   # reading from disk also pins every run to one ClinVar snapshot, which is
   # what makes two runs comparable at all.
   ov <- file.path(CLINVAR_OVERRIDE_DIR, paste0(gene_name, "_", clinsig, ".rds"))
   if (file.exists(ov)) {
     got <- tryCatch(readRDS(ov), error = function(e) NULL)
     if (!is.null(got) && nrow(got) > 0) {
       got <- clinvar_fix_type(got)
       message("[ClinVar] Using primed table: ", ov, " (", nrow(got), " rows)")
       cache_set("clinvar", ck, got)
       return(got)
     }
     message("[ClinVar] Primed table unreadable or empty, falling back to API: ", ov)
   }
   tryCatch({
     message("[ClinVar] Fetching variants for gene: ", gene_name, " (", clinsig, ")")

     # Step 1: Search ClinVar for pathogenic/likely pathogenic (or benign/likely benign) variants in this gene
     # Try multiple search strategies since ClinVar search syntax varies
     ids <- NULL

     # Strategy 1: Standard clinical significance filter
     search_queries <- if (clinsig == "benign") c(
       paste0(gene_name, '[gene] AND ("benign"[clinsig] OR "likely benign"[clinsig]) AND "homo sapiens"[orgn]'),
       paste0(gene_name, '[gene] AND (benign[clinsig]) AND human[orgn]')
     ) else c(
       paste0(gene_name, '[gene] AND ("pathogenic"[clinsig] OR "likely pathogenic"[clinsig]) AND "homo sapiens"[orgn]'),
       paste0(gene_name, '[gene] AND (pathogenic[clinsig]) AND human[orgn]'),
       paste0(gene_name, '[gene] AND "clinsig pathogenic"[Properties]'),
       paste0(gene_name, '[gene]')
     )
     
     for (qi in seq_along(search_queries)) {
       search_term <- URLencode(search_queries[qi])
       search_url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term=",
                            search_term, "&retmax=5000&retmode=json")
       
       search_resp <- httr::GET(search_url)
       search_json <- jsonlite::fromJSON(httr::content(search_resp, "text", encoding = "UTF-8"))
       
       ids <- search_json$esearchresult$idlist
       if (!is.null(ids) && length(ids) > 0) {
         message("[ClinVar] Query ", qi, " returned ", length(ids), " IDs: ", substr(search_queries[qi], 1, 80))
         break
       }
       message("[ClinVar] Query ", qi, " returned 0 results, trying next...")
       Sys.sleep(0.35)
     }
     
     if (is.null(ids) || length(ids) == 0) {
       message("[ClinVar] No variants found for ", gene_name)
       return(data.frame(chr = character(), pos = numeric(), prot_pos = numeric(),
                         name = character(), genename = character(), type = character(),
                         ClinicalSignificance = character(), clinvar_goldstar = character(),
                         stringsAsFactors = FALSE))
     }
     
     message("[ClinVar] Found ", length(ids), " variant IDs, fetching summaries...")
     
     # Step 2: Fetch summaries in batches, splitting any batch NCBI refuses.
     all_rows <- list()
     batch_size <- 200

     # Work queue of ID vectors rather than a fixed stride, so a refused batch
     # can be split and re-queued instead of dropped.
     queue <- unname(split(ids, ceiling(seq_along(ids) / batch_size)))
     first_batch <- TRUE

     while (length(queue)) {
       batch_ids <- queue[[1]]
       queue <- queue[-1]
       id_str <- paste(batch_ids, collapse = ",")

       summary_url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id=",
                             id_str, "&retmode=json")
       # Two unrelated failures both answer HTTP 200 with no $result:
       #   1. Rate limit -- NCBI caps unauthenticated eutils at 3 req/s. A
       #      backoff clears it. The original bare `next` dropped a whole
       #      200-ID batch silently; that is how LDLR extracted 203 of 1731.
       #   2. Payload cap -- "Input XML size is N bytes ... the max size is
       #      10MB". Deterministic: EDA's third batch is 12.15MB, so all four
       #      retries fail identically. Only splitting the batch helps.
       # Retry first (covers 1), then split (covers 2), and record a loss only
       # when a single ID still fails.
       summary_json <- NULL
       for (attempt in seq_len(4L)) {
         summary_resp <- tryCatch(httr::GET(summary_url), error = function(e) NULL)
         if (!is.null(summary_resp) && httr::status_code(summary_resp) == 200L) {
           summary_json <- tryCatch(
             jsonlite::fromJSON(httr::content(summary_resp, "text", encoding = "UTF-8"),
                                simplifyVector = FALSE),
             error = function(e) NULL)
           if (!is.null(summary_json$result)) break
           summary_json <- NULL
         }
         Sys.sleep(min(30, 2^attempt))
       }
       results <- if (is.null(summary_json)) NULL else summary_json$result
       uid_list <- if (is.null(results)) NULL else results$uids
       if (is.null(results) || is.null(uid_list)) {
         if (length(batch_ids) > 1L) {
           mid <- length(batch_ids) %/% 2L
           message("[ClinVar] batch of ", length(batch_ids), " refused for ", gene_name,
                   "; splitting into ", mid, " + ", length(batch_ids) - mid)
           queue <- c(list(batch_ids[seq_len(mid)],
                           batch_ids[(mid + 1L):length(batch_ids)]), queue)
           next
         }
         message("[ClinVar] BATCH FAILED for ", gene_name, " (id ", batch_ids,
                 " of ", length(ids), " total)")
         options(varviz.clinvar_batch_failed =
                   union(getOption("varviz.clinvar_batch_failed", character(0)), gene_name))
         next
       }
       
       # Debug: save raw API response for first batch
       if (first_batch) {
         first_batch <- FALSE
         tryCatch({
           debug_file <- varviz_tmp("clinvar_debug_raw.json")
           writeLines(httr::content(summary_resp, "text", encoding = "UTF-8"), debug_file)
           message("[ClinVar DEBUG] Raw API response saved to: ", debug_file)
         }, error = function(e) message("[ClinVar DEBUG] Could not save debug file: ", e$message))
       }
       
       for (uid in uid_list) {
         rec <- results[[uid]]
         if (is.null(rec)) next
         
         # Debug: dump first record structure
         if (length(all_rows) == 0 && uid == uid_list[1]) {
           message("[ClinVar DEBUG] First record keys: ", paste(names(rec), collapse = ", "))
           message("[ClinVar DEBUG] title: ", rec$title)
           message("[ClinVar DEBUG] obj_type: ", rec$obj_type)
           message("[ClinVar DEBUG] protein_change class: ", class(rec$protein_change), 
                   " length: ", length(rec$protein_change),
                   " value: ", paste(unlist(rec$protein_change), collapse="|"))
           # Dump clinical_significance structure
           cs <- rec$clinical_significance
           if (!is.null(cs)) {
             if (is.list(cs)) {
               message("[ClinVar DEBUG] clinical_significance keys: ", paste(names(cs), collapse = ", "))
               message("[ClinVar DEBUG] clinical_significance$description: ", cs$description)
             } else {
               message("[ClinVar DEBUG] clinical_significance (non-list): ", cs)
             }
           } else {
             message("[ClinVar DEBUG] clinical_significance is NULL")
             # Try alternative field names
             gc_desc <- tryCatch(rec$germline_classification$description, error = function(e) "ERROR")
             message("[ClinVar DEBUG] germline_classification$description: ", gc_desc)
           }
         }
         
         # Extract clinical significance — handle multiple possible structures
         clin_sig <- tryCatch({
           # Try standard path first
           desc <- rec$clinical_significance$description
           if (!is.null(desc) && desc != "") desc else {
             # Try germline_classification (newer ClinVar API format)
             gc <- rec$germline_classification$description
             if (!is.null(gc) && gc != "") gc else {
               # Try top-level description
               d2 <- rec$description
               if (!is.null(d2) && d2 != "") d2 else "NA"
             }
           }
         }, error = function(e) "NA")
         
         # Track filtering stats
         if (!exists("debug_counts", inherits = FALSE)) {
           debug_counts <- list(total = 0, skip_not_pathogenic = 0, skip_conflicting = 0, 
                                skip_no_prot_pos = 0, added = 0)
         }
         debug_counts$total <- debug_counts$total + 1
         
         # Skip if not the target arm's clinical significance (path: pathogenic/likely
         # pathogenic; benign: benign/likely benign)
         sig_term <- if (clinsig == "benign") "benign" else "pathogenic"
         if (!grepl(sig_term, clin_sig, ignore.case = TRUE)) {
           debug_counts$skip_not_pathogenic <- debug_counts$skip_not_pathogenic + 1
           if (debug_counts$skip_not_pathogenic <= 3) {
             message("[ClinVar SKIP] uid=", uid, " not ", sig_term, ": '", clin_sig, "'")
           }
           next
         }
         # Skip conflicting
         if (grepl("conflicting", clin_sig, ignore.case = TRUE)) {
           debug_counts$skip_conflicting <- debug_counts$skip_conflicting + 1
           next
         }
         
         # Extract review status — handle multiple possible structures
         review_status <- tryCatch({
           rs <- rec$clinical_significance$review_status
           if (!is.null(rs) && rs != "") rs else {
             rs2 <- rec$germline_classification$review_status
             if (!is.null(rs2) && rs2 != "") rs2 else "no assertion criteria provided"
           }
         }, error = function(e) "no assertion criteria provided")
         
         gold_star <- if (grepl("practice guideline", review_status, ignore.case = TRUE)) "4" else if (grepl("expert panel", review_status, ignore.case = TRUE)) "3" else if (grepl("multiple submitters", review_status, ignore.case = TRUE)) "2" else if (grepl("single submitter|criteria provided", review_status, ignore.case = TRUE)) "1" else "0"
         
         # Extract variant title/name
         var_title <- tryCatch({
           t <- rec$title
           if (is.null(t)) "NA" else t
         }, error = function(e) "NA")
         
         # Use protein_change field first (most reliable), fallback to title
         prot_change <- tryCatch({
           pc <- rec$protein_change
           if (is.null(pc) || (is.character(pc) && all(nchar(pc) == 0))) {
             # Try extracting from genes list
             genes_list <- rec$genes
             if (!is.null(genes_list) && length(genes_list) > 0) {
               for (g in genes_list) {
                 gpc <- g$protein_change
                 if (!is.null(gpc) && is.character(gpc) && any(nchar(gpc) > 0)) {
                   pc <- gpc
                   break
                 }
               }
             }
           }
           if (is.null(pc)) { NULL } else {
             # protein_change can be a list of strings (one per transcript)
             if (is.list(pc)) pc <- unlist(pc)
             if (is.character(pc)) pc <- pc[!is.na(pc) & nchar(pc) > 0]
             if (length(pc) == 0) NULL else pc[1]
           }
         }, error = function(e) NULL)
         
         prot_pos <- NA
         var_type <- "other"
         
         # Source for amino acid change. The title's parenthetical (p.Xxx###Yyy)
         # is the single canonical change on the RefSeq transcript ClinVar names
         # (e.g. NM_000162.5(GCK):c.230T>C (p.Leu77Pro)) and is what we store as
         # `name`. The `protein_change` field is instead a comma-separated list
         # of the SAME change across every overlapping isoform
         # ("L76P, L77P, L78P"), so taking its first number picks an arbitrary
         # isoform's coordinate — e.g. p.Asp78Gly carries "D77G, D78G, D79G" and
         # would be filed at residue 77, colliding with a real codon-77 query and
         # mis-firing PS1/PM5. Parse the canonical title first; fall back to
         # protein_change only when the title carries no p. notation.
         aa_source <- NULL
         if (grepl("\\(p\\.", var_title)) {
           aa_source <- sub(".*\\(p\\.([^)]+)\\).*", "\\1", var_title)
         } else if (grepl("p\\.", var_title)) {
           aa_source <- sub(".*p\\.([^ ,;]+).*", "\\1", var_title)
         } else if (!is.null(prot_change) && nchar(prot_change) > 0) {
           # Multi-isoform list — take the first token only, not the whole string,
           # so the position regex below reads one coordinate rather than the first
           # of several. This path is a last resort (title had no p. change).
           aa_source <- trimws(strsplit(prot_change, ",")[[1]][1])
         } else {
           # Try variation_set_name
           vsn <- tryCatch(rec$variation_set_name, error = function(e) NULL)
           if (!is.null(vsn) && grepl("p\\.", vsn)) {
             aa_source <- sub(".*p\\.([^ ,;)]+).*", "\\1", vsn)
           }
         }
         
         if (!is.null(aa_source) && nchar(aa_source) > 0) {
           # Extract numeric position from the amino acid change
           pos_match <- regmatches(aa_source, regexpr("\\d+", aa_source))
           if (length(pos_match) > 0) {
             prot_pos <- as.numeric(pos_match)
           }
           
           # Classify variant type
           if (grepl("(del|ins|dup|fs|Ter|\\*|=)", aa_source, ignore.case = TRUE)) {
             var_type <- "lof_variant"
           } else {
             var_type <- "missense_variant"
           }
         }
         
         # Also check molecular_consequence_list for variant type
         mc <- tryCatch(rec$molecular_consequence_list, error = function(e) NULL)
         if (!is.null(mc) && length(mc) > 0) {
           mc_str <- paste(unlist(mc), collapse = " ")
           if (grepl("missense", mc_str, ignore.case = TRUE)) var_type <- "missense_variant" else if (grepl("frameshift|nonsense|splice|stop_gained", mc_str, ignore.case = TRUE)) var_type <- "lof_variant"
         }
         
         # Debug first few records
         if (length(all_rows) < 5) {
           message("[ClinVar DEBUG] uid=", uid, " title=", substr(var_title, 1, 60),
                   " clin_sig=", clin_sig, " prot_pos=", prot_pos, " type=", var_type,
                   " protein_change=", if(!is.null(prot_change)) prot_change else "NULL",
                   " aa_source=", if(!is.null(aa_source)) aa_source else "NULL")
         }
         
         # Extract chromosomal location
         chr_val <- "NA"
         pos_val <- NA
         
         variation_set <- tryCatch(rec$variation_set, error = function(e) NULL)
         if (!is.null(variation_set) && length(variation_set) > 0) {
           vs <- variation_set[[1]]
           if (!is.null(vs$variation_loc)) {
             locs <- vs$variation_loc
             for (loc in locs) {
               if (!is.null(loc$assembly_name) && grepl("GRCh37", loc$assembly_name)) {
                 chr_val <- if (!is.null(loc$chr)) loc$chr else "NA"
                 pos_val <- if (!is.null(loc$start)) as.numeric(loc$start) else NA
                 break
               }
             }
           }
         }
         
         # Extract VCV accession (e.g. VCV000017865)
         vcv_id <- tryCatch({
           v <- rec$accession
           if (!is.null(v) && nchar(v) > 0) v else {
             v2 <- rec$variation_set[[1]]$variation_name
             if (!is.null(v2)) paste0("uid:", uid) else paste0("uid:", uid)
           }
         }, error = function(e) paste0("uid:", uid))

         # Extract trait / disease name
         trait_name <- tryCatch({
           # Try trait_set → trait → name
           ts <- rec$trait_set
           if (!is.null(ts) && length(ts) > 0) {
             names_vec <- unlist(lapply(ts, function(t) {
               lapply(t$trait, function(tr) {
                 nl <- tr$name
                 if (!is.null(nl)) {
                   for (n in nl) {
                     if (!is.null(n$`element-value`) && nchar(n$`element-value`) > 0)
                       return(n$`element-value`)
                   }
                 }
                 NULL
               })
             }))
             names_vec <- names_vec[!sapply(names_vec, is.null)]
             if (length(names_vec) > 0) names_vec[[1]] else ""
           } else {
             # Fallback: the text before the gene symbol, for the few records
             # whose title is "Condition, NM_...(GENE):c...". Guard it: on the
             # ordinary "NM_003042.4(SLC6A1):c.914C>T" shape, [A-Z0-9]+\\( matches
             # only the "4(", so the capture returns the accession stem
             # "NM_003042." and it reached the card as the trait name.
             t2 <- trimws(sub("^(.*?)\\s*[A-Z0-9]+\\(.*$", "\\1", var_title))
             # Drop a trailing accession stem the capture may have swept up:
             # "Noonan syndrome, NM_002834." -> "Noonan syndrome".
             t2 <- trimws(sub("[,;]?\\s*(NM_|NP_|NG_|NC_|NR_|XM_|XP_|ENST|ENSG|ENSP|LRG_)[0-9._]*$", "", t2))
             if (nchar(t2) > 0 && t2 != var_title &&
                 !grepl("^(NM_|NP_|NG_|NC_|NR_|XM_|XP_|ENST|ENSG|ENSP|LRG_|chr)", t2) &&
                 grepl("[A-Za-z]{4}", t2)) t2 else ""
           }
         }, error = function(e) "")

         if (!is.na(prot_pos)) {
           all_rows[[length(all_rows) + 1]] <- data.frame(
             chr = chr_val,
             pos = pos_val,
             prot_pos = prot_pos,
             name = var_title,
             genename = gene_name,
             type = var_type,
             ClinicalSignificance = clin_sig,
             clinvar_goldstar = gold_star,
             vcv_id = vcv_id,
             trait_name = trait_name,
             stringsAsFactors = FALSE
           )
           if (exists("debug_counts", inherits = FALSE)) debug_counts$added <- debug_counts$added + 1
         } else {
           if (exists("debug_counts", inherits = FALSE)) {
             debug_counts$skip_no_prot_pos <- debug_counts$skip_no_prot_pos + 1
             if (debug_counts$skip_no_prot_pos <= 5) {
               message("[ClinVar SKIP] uid=", uid, " no prot_pos. title=", substr(var_title, 1, 60),
                       " protein_change=", if(!is.null(prot_change)) prot_change else "NULL",
                       " aa_source=", if(!is.null(aa_source)) aa_source else "NULL")
             }
           }
         }
       }
       
       # Rate limit: NCBI allows 3 requests/sec without API key
       Sys.sleep(0.35)
     }
     
     # Debug: print filtering stats
     if (exists("debug_counts", inherits = FALSE)) {
       message("[ClinVar STATS] Total records: ", debug_counts$total,
               " | Skipped (not pathogenic): ", debug_counts$skip_not_pathogenic,
               " | Skipped (conflicting): ", debug_counts$skip_conflicting,
               " | Skipped (no prot_pos): ", debug_counts$skip_no_prot_pos,
               " | Added: ", debug_counts$added)
     }
     
     if (length(all_rows) == 0) {
       message("[ClinVar] No parsed variants for ", gene_name)
       return(data.frame(chr = character(), pos = numeric(), prot_pos = numeric(),
                         name = character(), genename = character(), type = character(),
                         ClinicalSignificance = character(), clinvar_goldstar = character(),
                         vcv_id = character(), trait_name = character(),
                         stringsAsFactors = FALSE))
     }
     
     result <- do.call(rbind, all_rows)
     result$prot_pos <- as.numeric(result$prot_pos)
     result$clinvar_goldstar <- as.character(result$clinvar_goldstar)
     result <- clinvar_fix_type(result)
     
     message("[ClinVar] Extracted ", nrow(result), " variants (",
             sum(result$type == "missense_variant"), " missense, ",
             sum(result$type == "lof_variant"), " LoF)")
     cache_set("clinvar", ck, result)
     return(result)
     
   }, error = function(e) {
     message("[ClinVar] Error: ", e$message)
     data.frame(chr = character(), pos = numeric(), prot_pos = numeric(),
                name = character(), genename = character(), type = character(),
                ClinicalSignificance = character(), clinvar_goldstar = character(),
                vcv_id = character(), trait_name = character(),
                stringsAsFactors = FALSE)
   })
 }

 #Extract Uniprot feature data
# Extracted from extract_uniprot_feature_data() so the disk-cached path and the
# fetch path share one parser instead of one of them re-deriving the shape.
parse_uniprot_features <- function(features, uniprotID) {

  if (is.null(features) || length(features) == 0) {
    message("[UniProt Features] No features found")
    return(data.frame(uniprot_id = character(), type = character(),
                      start = numeric(), end = numeric(), description = character(), mod_res_group = character(), alt_aa = character(),
                      stringsAsFactors = FALSE))
  }

  # Map UniProt feature type names to short codes used by pfamplot
  type_map <- c(
    "Signal peptide"    = "signal",
    "Disulfide bond"    = "disulfid",
    "Modified residue"  = "mod_res",
    "Active site"       = "act_site",
    "Binding site"      = "binding",
    "Site"              = "site",
    "Mutagenesis"       = "mutagen",
    "Lipidation"        = "lipid",
    "Glycosylation"     = "carbohyd",
    "Cross-link"        = "crosslnk",
    "Transmembrane"     = "transmem",
    "Topological domain" = "topo_dom",
    "Intramembrane"     = "intramem"
  )

  rows <- lapply(features, function(f) {
    ftype <- type_map[f$type]
    if (is.na(ftype)) return(NULL)

    loc_start <- f$location$start$value
    loc_end   <- f$location$end$value
    if (is.null(loc_start)) return(NULL)

    # Classify mod_res_group from description
    desc <- if (!is.null(f$description)) f$description else ""
    # Binding sites carry the ligand in a separate field, not in description.
    if (ftype == "binding" && nchar(desc) == 0 && !is.null(f$ligand$name)) {
      desc <- paste("Binds", f$ligand$name)
    }
    mod_group <- if (ftype == "mod_res") {
      if (grepl("Phospho", desc, ignore.case = TRUE)) "Phosphorylation" else if (grepl("Acetyl", desc, ignore.case = TRUE)) "Acetylation" else if (grepl("Methyl", desc, ignore.case = TRUE)) "Methylation" else if (grepl("Ubiquitin", desc, ignore.case = TRUE)) "Ubiquitination" else if (grepl("Hydroxy", desc, ignore.case = TRUE)) "Hydroxylation" else if (grepl("Glycyl", desc, ignore.case = TRUE)) "Glycylation" else "Other modification"
    } else NA_character_

    # Mutagenesis features name the substitution that was assayed
    # (alternativeSequence: S -> A/E). Kept so PS3 can require that the
    # queried variant IS the tested one, not merely at the same residue.
    alt_aa <- if (!is.null(f$alternativeSequence$alternativeSequences))
      paste(unlist(f$alternativeSequence$alternativeSequences), collapse = "/") else ""
    data.frame(
      uniprot_id = uniprotID,
      type = ftype,
      start = as.numeric(loc_start),
      end = as.numeric(ifelse(is.null(loc_end), loc_start, loc_end)),
      description = if (!is.null(desc)) desc else "",
      mod_res_group = mod_group,
      alt_aa = alt_aa,
      stringsAsFactors = FALSE
    )
  })

  result <- do.call(rbind, Filter(Negate(is.null), rows))
  if (is.null(result) || nrow(result) == 0) {
    return(data.frame(uniprot_id = character(), type = character(),
                      start = numeric(), end = numeric(), description = character(), mod_res_group = character(), alt_aa = character(),
                      stringsAsFactors = FALSE))
  }

  message("[UniProt Features] Found: ",
          sum(result$type == "signal"), " signal, ",
          sum(result$type == "disulfid"), " disulfid, ",
          sum(result$type == "mod_res"), " mod_res, ",
          sum(result$type == "act_site"), " act_site, ",
          sum(result$type == "binding"), " binding, ",
          sum(result$type == "site"), " site, ",
          sum(result$type == "mutagen"), " mutagen, ",
          sum(result$type == "transmem"), " transmem, ",
          sum(result$type == "topo_dom"), " topo_dom")
  result
}


 # Extract UniProt feature data via API (replaces local uniprot_feature_data)
 extract_uniprot_feature_data <- function(uniprotID) {
   cached <- cache_get("uniprot_ft", uniprotID)
   if (!is.null(cached)) { message("[UniProt Features] Cache hit for: ", uniprotID); return(cached) }
   # Disk payload before the network. These features feed the uniprot_site and
   # uniprot_domain PM1 pathways plus the PTM and transmembrane tracks, so a run
   # that refetches them is not reproducible against the ones it scored with.
   .ft_disk <- if (payload_cache_refresh()) NULL else payload_cache_read_text("uniprot_ft", uniprotID)
   if (!is.null(.ft_disk)) {
     .ft_parsed <- tryCatch(fromJSON(.ft_disk, simplifyVector = FALSE), error = function(e) NULL)
     if (!is.null(.ft_parsed$features)) {
       message("[UniProt Features] Using primed payload: ",
               file.path(payload_cache_dir("uniprot_ft"), paste0(uniprotID, ".json")))
       .ft_out <- parse_uniprot_features(.ft_parsed$features, uniprotID)
       cache_set("uniprot_ft", uniprotID, .ft_out)
       return(.ft_out)
     }
   }
   tryCatch({
     message("[UniProt Features] Fetching for: ", uniprotID)
       # ft_binding / ft_site are residue-level functional annotations (ligand,
       # metal and cofactor contacts, cleavage and interaction residues). They are
       # curated to the same standard as ft_act_site — see Famiglietti et al.
       # Hum Mutat 2019;40:2295-2304 (doi:10.1002/humu.23738) — and feed PM1.
     .ft_text <- uniprot_get_text(uniprotID, "ft_signal,ft_disulfid,ft_mod_res,ft_act_site,ft_binding,ft_site,ft_mutagen,ft_lipid,ft_carbohyd,ft_crosslnk,ft_transmem,ft_topo_dom,ft_intramem")
     jdata <- fromJSON(.ft_text, simplifyVector = FALSE)
     payload_cache_write_text("uniprot_ft", uniprotID, .ft_text,
                              meta = list(url = "https://rest.uniprot.org/uniprotkb/",
                                          accession = uniprotID,
                                          n_features = length(jdata$features)))
      result <- parse_uniprot_features(jdata$features, uniprotID)
     cache_set("uniprot_ft", uniprotID, result)
     return(result)
     
   }, error = function(e) {
     message("[UniProt Features] Error: ", e$message)
     data.frame(uniprot_id = character(), type = character(),
                start = numeric(), end = numeric(), description = character(), mod_res_group = character(), alt_aa = character(),
                stringsAsFactors = FALSE)
   })
 }


#Extract gnomad data
# --- gnomAD data via API (replaces local tabix file) ----#
extract_gnomad <- function(gene_name) {
  cached <- cache_get("gnomad_data", gene_name)
  if (!is.null(cached)) { message("[gnomAD Data] Cache hit for: ", gene_name); return(cached) }
  tryCatch({
    message("[gnomAD] Fetching variant data via API for: ", gene_name)
    json_parsed <- query_gnomad_api(gene_name)
    gnomad_data <- parse_gnomad_variants(json_parsed)
    
    if (is.null(gnomad_data) || nrow(gnomad_data) == 0) {
      message("[gnomAD] No variants returned from API")
      return(data.frame(prot_pos = numeric(), gnomad_allele_count = numeric(),
                        gnomad_allele_freq = numeric(),
                        af_afr = numeric(), af_nfe = numeric(),
                        af_eas = numeric(), af_sas = numeric(),
                        af_fin = numeric(), stringsAsFactors = FALSE))
    }
    
    # Map API columns to legacy column names used by densityplot
    # Also carry through ancestry AFs for the variant table population columns
    anc_cols <- intersect(c("af_afr","af_nfe","af_eas","af_sas","af_amr","af_fin",
                            "genome_af","genome_ac","both_ac","ex_ac","ex_an","ge_ac","ge_an",
                            grep("^ja[cn]_", colnames(gnomad_data), value = TRUE)),
                          colnames(gnomad_data))
    result <- data.frame(
      prot_pos           = gnomad_data$aa_pos,
      aa_ref             = gnomad_data$aa_ref,
      aa_alt             = gnomad_data$aa_alt,
      gnomad_allele_freq = gnomad_data$exome_af,
      gnomad_allele_count = gnomad_data$exome_ac,
      gnomad_data[, anc_cols, drop = FALSE],
      stringsAsFactors = FALSE
    )
    result <- result[!is.na(result$prot_pos), ]
    
    message("[gnomAD] API returned ", nrow(result), " variants with protein positions")
    cache_set("gnomad_data", gene_name, result)
    return(result)
    
  }, error = function(e) {
    message("[gnomAD] API error: ", e$message)
    # Sentinel read by analyses/lib/harness_guard.R; the attribute tells
    # build_variant_table that frequency is unknown, not zero.
    options(varviz.gnomad_failed = union(getOption("varviz.gnomad_failed", character(0)), gene_name))
    structure(data.frame(prot_pos = numeric(), gnomad_allele_count = numeric(),
               gnomad_allele_freq = numeric(),
               af_afr = numeric(), af_nfe = numeric(),
               af_eas = numeric(), af_sas = numeric(),
               af_fin = numeric(), stringsAsFactors = FALSE), fetch_failed = TRUE)
  })
}


# Generic payload cache. gnomad_cache_* below are the text-payload case; UniProt
# features use the same path, and UCSC conservation uses the RDS case because its
# raw form is dozens of per-window responses per gene and what the engine
# consumes is the assembled per-residue table. That table is a derived view, not
# a raw payload, and the sidecar records the windows it was built from so the
# distinction stays visible.
payload_cache_dir <- function(source) {
  root <- getOption("varviz.cache_root", Sys.getenv("VARVIZ_CACHE_ROOT", "analyses/cache"))
  file.path(root, source)
}

payload_cache_write_meta <- function(source, key, rec) {
  d <- payload_cache_dir(source)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  writeLines(as.character(jsonlite::toJSON(rec, auto_unbox = TRUE, pretty = TRUE)),
             file.path(d, paste0(key, ".meta.json")))
}

payload_cache_read_text <- function(source, key) {
  p <- file.path(payload_cache_dir(source), paste0(key, ".json"))
  if (!file.exists(p)) return(NULL)
  n <- file.info(p)$size
  if (is.na(n) || n <= 0) return(NULL)
  con <- file(p, open = "rb"); on.exit(close(con), add = TRUE)
  readChar(con, n, useBytes = TRUE)
}

payload_cache_write_text <- function(source, key, resp_text, meta = list()) {
  d <- payload_cache_dir(source)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  p <- file.path(d, paste0(key, ".json"))
  con <- file(p, open = "wb"); writeChar(resp_text, con, eos = NULL, useBytes = TRUE); close(con)
  sha <- if (requireNamespace("digest", quietly = TRUE))
           digest::digest(resp_text, algo = "sha256", serialize = FALSE) else ""
  payload_cache_write_meta(source, key,
    c(list(key = key, fetched_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
           bytes = nchar(resp_text, type = "bytes"), sha256 = sha,
           storage = "verbatim response text"), meta))
  invisible(p)
}

payload_cache_read_rds <- function(source, key) {
  p <- file.path(payload_cache_dir(source), paste0(key, ".rds"))
  if (!file.exists(p)) return(NULL)
  tryCatch(readRDS(p), error = function(e) NULL)
}

payload_cache_write_rds <- function(source, key, obj, meta = list()) {
  d <- payload_cache_dir(source)
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  p <- file.path(d, paste0(key, ".rds"))
  saveRDS(obj, p)
  payload_cache_write_meta(source, key,
    c(list(key = key, fetched_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
           rows = if (is.data.frame(obj)) nrow(obj) else NA_integer_,
           storage = "derived table, not a raw payload"), meta))
  invisible(p)
}

payload_cache_refresh <- function() {
  isTRUE(getOption("varviz.cache_refresh",
                   identical(toupper(Sys.getenv("VARVIZ_CACHE_REFRESH", "FALSE")), "TRUE")))
}

# ── gnomAD payload cache ────────────────────────────────────────────────────
# gnomAD was the only per-gene source with no disk cache: ClinVar is primed to
# .rds, UniProt is stored as its verbatim payload, Ensembl exons are cached, but
# gnomAD was queried live on every run and kept only in memory for the life of
# the process. Allele frequency drives PM2, BA1, BS1 and BS2 and the
# population-genetic panel is built from gnomAD singletons, so a run could not be
# reproduced against the frequencies it actually used.
#
# The response is stored verbatim rather than as a re-serialised parse, so a
# later fetch can be diffed against it to show whether the source moved. A
# re-serialisation reformats floats, reorders fields and normalises nulls, which
# makes that comparison impossible.
gnomad_cache_dir <- function() {
  getOption("varviz.gnomad_cache_dir",
            Sys.getenv("VARVIZ_GNOMAD_CACHE", "analyses/cache/gnomad"))
}

gnomad_cache_path <- function(gene_name) {
  file.path(gnomad_cache_dir(), paste0(gene_name, ".json"))
}

gnomad_cache_read <- function(gene_name) {
  p <- gnomad_cache_path(gene_name)
  if (!file.exists(p)) return(NULL)
  # readChar over readLines: readLines drops the trailing newline and rewrites
  # CRLF, so the bytes would no longer match what the API returned.
  n <- file.info(p)$size
  if (is.na(n) || n <= 0) return(NULL)
  con <- file(p, open = "rb")
  on.exit(close(con), add = TRUE)
  readChar(con, n, useBytes = TRUE)
}

gnomad_cache_write <- function(gene_name, resp_text, meta = list()) {
  d <- gnomad_cache_dir()
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
  p <- gnomad_cache_path(gene_name)
  con <- file(p, open = "wb")
  writeChar(resp_text, con, eos = NULL, useBytes = TRUE)
  close(con)
  sha <- if (requireNamespace("digest", quietly = TRUE))
           digest::digest(resp_text, algo = "sha256", serialize = FALSE) else ""
  rec <- c(list(gene = gene_name,
                fetched_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
                bytes = nchar(resp_text, type = "bytes"),
                sha256 = sha),
           meta)
  writeLines(as.character(jsonlite::toJSON(rec, auto_unbox = TRUE, pretty = TRUE)),
             file.path(d, paste0(gene_name, ".meta.json")))
  invisible(p)
}

# Extract gnomAD data using embedded GraphQL query
# Function to query gnomAD API with gene symbol
query_gnomad_api <- function(gene_name) {
  cached <- cache_get("gnomad_api", gene_name)
  if (!is.null(cached)) { message("[gnomAD API] Cache hit for: ", gene_name); return(cached) }
  # Disk payload, unless a refresh was asked for. A primed gene never reaches the
  # network, so a run reproduces the frequencies it was built from.
  if (!isTRUE(getOption("varviz.gnomad_refresh",
                        identical(toupper(Sys.getenv("VARVIZ_GNOMAD_REFRESH", "FALSE")), "TRUE")))) {
    disk <- gnomad_cache_read(gene_name)
    if (!is.null(disk)) {
      parsed <- tryCatch(fromJSON(disk, simplifyDataFrame = FALSE), error = function(e) NULL)
      if (!is.null(parsed) && !is.null(parsed$data$gene)) {
        message("[gnomAD] Using primed payload: ", gnomad_cache_path(gene_name),
                " (", length(parsed$data$gene$variants), " variants)")
        cache_set("gnomad_api", gene_name, parsed)
        return(parsed)
      }
      message("[gnomAD] Primed payload unusable, refetching: ", gnomad_cache_path(gene_name))
    }
  }
  gene_symbol=gene_name
  # Query both exome and genome data
  query <- "
  query GeneVariants($geneId: String!, $referenceGenome: ReferenceGenomeId!, $datasetId: DatasetId!) {
    gene(gene_symbol: $geneId, reference_genome: $referenceGenome) {
      variants(dataset: $datasetId) {
        variant_id
        hgvsp
        exome {
          ac
          an
          af
          ac_hom
          populations { id ac an ac_hom }
        }
        genome {
          ac
          an
          af
          ac_hom
          populations { id ac an ac_hom }
        }
      }
    }
  }"
  
  url <- "https://gnomad.broadinstitute.org/api"
  
  # gnomAD v4 only (GRCh38, MANE Select transcript)
  # No v2.1.1 fallback — avoids cross-version transcript numbering discrepancies
  # where the same genomic variant has different residue numbers in old vs new transcripts
  answered <- FALSE   # TRUE once gnomAD returns a usable reply, including "no data for this gene"
  for (attempt in 1:3) {
    message("[gnomAD API] Querying gnomad_r4 for ", gene_name,
            if (attempt > 1) paste0(" (retry ", attempt, ")") else "")
    
    response <- tryCatch({
      POST(
        url = url,
        body = list(
          query = query,
          variables = list(
            geneId = gene_name,
            referenceGenome = "GRCh38",
            datasetId = "gnomad_r4"
          )
        ),
        encode = "json",
        content_type_json(),
        timeout(30)
      )
    }, error = function(e) {
      message("[gnomAD API] Request error: ", e$message)
      return(NULL)
    })
    
    if (is.null(response)) { Sys.sleep(2); next }
    
    resp_text <- httr::content(response, "text", encoding = "UTF-8")
    
    if (status_code(response) != 200) {
      message("[gnomAD API] HTTP ", status_code(response))
      Sys.sleep(2)
      next
    }
    
    json_parsed <- fromJSON(resp_text, simplifyDataFrame = FALSE)
    
    # Check for GraphQL errors — retry if transient
    if (!is.null(json_parsed$errors)) {
      err_msg <- substr(toJSON(json_parsed$errors, auto_unbox = TRUE), 1, 300)
      message("[gnomAD API] GraphQL errors: ", err_msg)
      if (grepl("overloaded|timeout|rate", err_msg, ignore.case = TRUE) && attempt < 3) {
        message("[gnomAD API] Transient error, retrying in 3s...")
        Sys.sleep(3)
        next
      }
      if (grepl("not found", err_msg, ignore.case = TRUE)) answered <- TRUE   # unknown symbol is an answer
      break
    }
    answered <- TRUE
    
    if (is.null(json_parsed$data$gene)) {
      message("[gnomAD API] No gene data in gnomad_r4 for ", gene_name)
      break
    }
    
    n_variants <- length(json_parsed$data$gene$variants)
    message("[gnomAD API] Got ", n_variants, " variants from gnomad_r4")
    
    if (n_variants > 0) {
      gnomad_cache_write(gene_name, resp_text,
                         meta = list(url = url, dataset = "gnomad_r4",
                                     reference_genome = "GRCh38",
                                     http_status = status_code(response),
                                     n_variants = n_variants))
      cache_set("gnomad_api", gene_name, json_parsed)
      return(json_parsed)
    }
    break
  }  # end retry loop
  
  # A request that never got a usable reply is a failure, not an empty gene. Returning the
  # empty list here made every variant read as absent from gnomAD, so PM2 fired on all.
  if (!answered) stop("gnomAD lookup failed for ", gene_name, " (no usable reply after 3 attempts)")
  message("[gnomAD API] No gnomAD v4 data for ", gene_name)
  return(list(data = list(gene = list(variants = list()))))
}

# Function to parse variant JSON data
parse_gnomad_variants <- function(json_parsed) {
  variants <- json_parsed$data$gene$variants
  
  three_to_one <- c(
    Ala = "A", Arg = "R", Asn = "N", Asp = "D", Cys = "C",
    Gln = "Q", Glu = "E", Gly = "G", His = "H", Ile = "I",
    Leu = "L", Lys = "K", Met = "M", Phe = "F", Pro = "P",
    Ser = "S", Thr = "T", Trp = "W", Tyr = "Y", Val = "V",
    Ter = "*", Sec = "U"
  )
  
  parse_hgvsp <- function(hgvsp_string) {
    if (is.null(hgvsp_string) || length(hgvsp_string) == 0 || is.na(hgvsp_string)) {
      return(c(NA, NA, NA))
    }
    
    hgvsp_string <- str_extract(hgvsp_string, "p\\.[^ ]+")
    if (is.na(hgvsp_string) || length(hgvsp_string) == 0) {
      return(c(NA, NA, NA))
    }
    
    if (str_detect(hgvsp_string, "p\\.([A-Za-z]{3})([0-9]+)([A-Za-z]{3}|X|Ter).*")) {
      parts <- str_match(hgvsp_string, "p\\.([A-Za-z]{3})([0-9]+)([A-Za-z]{3}|X|Ter)")
      return(c(
        three_to_one[parts[2]],
        parts[3],
        ifelse(parts[4] %in% c("X", "Ter"), "*", three_to_one[parts[4]])
      ))
    }
    
    if (str_detect(hgvsp_string, "p\\.([A-Za-z]{3})([0-9]+)del")) {
      parts <- str_match(hgvsp_string, "p\\.([A-Za-z]{3})([0-9]+)del")
      return(c(three_to_one[parts[2]], parts[3], "del"))
    }
    
    if (str_detect(hgvsp_string, "p\\.([A-Za-z]{3})([0-9]+)[A-Za-z]{3}?fs")) {
      parts <- str_match(hgvsp_string, "p\\.([A-Za-z]{3})([0-9]+)[A-Za-z]{3}?fs")
      return(c(three_to_one[parts[2]], parts[3], "fs"))
    }
    
    if (str_detect(hgvsp_string, "p\\.Met1\\?")) return(c("M", 1, "?"))
    
    return(c(NA, NA, NA))
  }
  
  
  if (length(variants) == 0) return(data.frame())

  do.call(rbind, lapply(variants, function(v) {
    hgvsp_fields <- tryCatch({
      parsed <- parse_hgvsp(v$hgvsp)
      if (length(parsed) != 3) c(NA, NA, NA) else parsed
    }, error = function(e) c(NA, NA, NA))
    
    # Compute per-population AF = ac/an (gnomAD v4 populations have ac+an but no af)
    pop_af <- function(pops, pop_id) {
      if (is.null(pops) || length(pops) == 0) return(NA_real_)
      for (p in pops) {
        if (identical(p$id, pop_id)) {
          ac <- if (!is.null(p$ac)) as.numeric(p$ac) else 0
          an <- if (!is.null(p$an)) as.numeric(p$an) else 0
          return(if (an > 0) ac / an else NA_real_)
        }
      }
      NA_real_
    }
    pops <- if (!is.null(v$exome$populations)) v$exome$populations else if (!is.null(v$genome$populations)) v$genome$populations else NULL
    # joint exome+genome AC/AN per continental group (freq_fix grpmax)
    pop_acan <- function(pop_id) {
      tot <- c(0, 0)
      for (src in list(v$exome$populations, v$genome$populations)) for (p in src)
        if (identical(p$id, pop_id)) tot <- tot + c(if (!is.null(p$ac)) as.numeric(p$ac) else 0,
                                                   if (!is.null(p$an)) as.numeric(p$an) else 0)
      tot
    }
    jp <- unlist(lapply(c("afr","amr","eas","nfe","sas"), function(g) {
      x <- pop_acan(g); setNames(x, paste0(c("jac_", "jan_"), g)) }))

    data.frame(
      aa_pos = as.integer(hgvsp_fields[2]),
      aa_ref = hgvsp_fields[1],
      aa_alt = hgvsp_fields[3],
      hgvsp = ifelse(is.null(v$hgvsp), NA, v$hgvsp),
      exome_ac = if (!is.null(v$exome$ac)) v$exome$ac else if (!is.null(v$genome$ac)) v$genome$ac else 0,
      exome_an = if (!is.null(v$exome$an)) v$exome$an else if (!is.null(v$genome$an)) v$genome$an else 0,
      exome_af = if (!is.null(v$exome$af)) v$exome$af else if (!is.null(v$genome$af)) v$genome$af else 0,
      exome_ac_hom = if (!is.null(v$exome$ac_hom)) v$exome$ac_hom else if (!is.null(v$genome$ac_hom)) v$genome$ac_hom else 0,
      genome_af = if (!is.null(v$genome$af)) v$genome$af else 0,
      ex_ac = if (!is.null(v$exome$ac)) v$exome$ac else 0,
      ex_an = if (!is.null(v$exome$an)) v$exome$an else 0,
      ge_ac = if (!is.null(v$genome$ac)) v$genome$ac else 0,
      ge_an = if (!is.null(v$genome$an)) v$genome$an else 0,
      genome_ac = if (!is.null(v$genome$ac)) v$genome$ac else 0,
      both_ac = (if (!is.null(v$exome$ac)) v$exome$ac else 0) + (if (!is.null(v$genome$ac)) v$genome$ac else 0),
      as.list(jp),
      af_afr = pop_af(pops, "afr"),
      af_nfe = pop_af(pops, "nfe"),
      af_eas = pop_af(pops, "eas"),
      af_sas = pop_af(pops, "sas"),
      af_amr = pop_af(pops, "amr"),
      af_fin = pop_af(pops, "fin"),
      stringsAsFactors = FALSE
    )
  }))
}


# ── CCRS: Protein-level constraint from CCRStoAAC (Hasenahuer et al., 2022) ──
# Data source: marciaah/CCRStoAAC-output — CCR percentiles pre-mapped to UniProt
# amino acid positions using gnomAD 3.0 (GRCh38). Loaded as ccrs_data in VarViz.RData.
# No BED file, no bedr/tabix, no genomic-to-protein conversion needed.

extract_ccrs <- function(gene_symbol, uniprot_id = NULL) {
  cache_key <- gene_symbol
  cached <- cache_get("ccrs", cache_key)
  if (!is.null(cached)) {
    message("[CCRS] Cache hit for ", cache_key)
    return(cached)
  }
  
  empty_ccrs <- data.frame(prot_pos = integer(0), ccr_percentile = numeric(0),
                           stringsAsFactors = FALSE)
  
  # Check if ccrs_data is loaded from VarViz.RData
  if (is.null(CCRS_DB) && !exists("ccrs_data")) {
    message("[CCRS] no ccrs source — need data/ccrs.sqlite or ccrs_data in VarViz.RData")
    return(empty_ccrs)
  }

  tryCatch({
    # One gene's rows, from the SQLite store or the in-memory table (backend-agnostic).
    result <- ccrs_slice(gene_symbol, uniprot_id)

    if (nrow(result) == 0) {
      message("[CCRS] No CCRStoAAC data for gene: ", gene_symbol)
      return(empty_ccrs)
    }
    
    # Filter to constrained positions (percentile > 0, i.e. not unconstrained or unavailable)
    # Keep all positions ≥ 90th percentile for plotting (matches old threshold)
    constrained <- result[!is.na(result$aac_weighted_pct) & result$aac_weighted_pct >= 90, ]
    
    if (nrow(constrained) == 0) {
      message("[CCRS] Gene ", gene_symbol, " has ", nrow(result), 
              " mapped positions but none ≥ 90th percentile")
      # Return empty but cache the full result for variant table lookups
      cache_set("ccrs", paste0(cache_key, "_full"), result)
      return(empty_ccrs)
    }
    
    # Format for compatibility with existing plotting code (prot_pos column)
    gene_ccrs_data <- data.frame(
      prot_pos = constrained$aac_pos,
      ccr_percentile = constrained$aac_weighted_pct,
      stringsAsFactors = FALSE
    )
    gene_ccrs_data <- unique(gene_ccrs_data)
    gene_ccrs_data <- gene_ccrs_data[order(gene_ccrs_data$prot_pos), ]
    
    message("[CCRS] Found ", nrow(gene_ccrs_data), " constrained positions (≥90th pct) for ", gene_symbol)
    
    # Cache both the plot-ready data AND the full data for variant table
    cache_set("ccrs", cache_key, gene_ccrs_data)
    cache_set("ccrs", paste0(cache_key, "_full"), result)
    
    return(gene_ccrs_data)
  }, error = function(e) {
    message("[CCRS] Error: ", e$message)
    return(empty_ccrs)
  })
}

# Helper: Look up CCRS percentile at a specific amino acid position
# Used by build_variant_table for the CCRS column
lookup_ccrs_at_position <- function(gene_symbol, position) {
  # Try to get full (all positions) data from cache
  full_key <- paste0(gene_symbol, "_full")
  full_data <- cache_get("ccrs", full_key)
  
  if (is.null(full_data)) {
    # If full data not cached, load this gene's slice (SQLite store or in-memory).
    full_data <- ccrs_slice(gene_symbol)
    if (!is.null(full_data) && nrow(full_data) > 0) {
      cache_set("ccrs", full_key, full_data)
    }
  }
  
  if (is.null(full_data) || nrow(full_data) == 0) {
    return(list(in_ccrs = FALSE, percentile = NA, conservation = NA))
  }
  
  row <- full_data[full_data$aac_pos == position, ]
  if (nrow(row) == 0) {
    return(list(in_ccrs = FALSE, percentile = NA, conservation = NA))
  }
  
  row <- row[1, ]  # take first if duplicates
  pct <- row$aac_weighted_pct
  cons <- if ("CONSERVATION_score" %in% names(row)) row$CONSERVATION_score else NA
  
  # Negative percentiles mean "not available" (-1, -2, -3)
  if (is.na(pct) || pct < 0) {
    return(list(in_ccrs = FALSE, percentile = NA, conservation = cons))
  }
  
  return(list(
    in_ccrs = (pct >= 90),
    percentile = round(pct, 1),
    conservation = cons
  ))
}


# ══════════════════════════════════════════════════════════════════════════════
# dbNSFP via MyVariant.info API — pathogenicity scores, ensemble predictors,
# conservation, and population frequencies for each user-input variant
# ══════════════════════════════════════════════════════════════════════════════

# --- Amino acid 3-letter ↔ 1-letter conversion ---
aa3to1_map <- c(
  Ala="A", Arg="R", Asn="N", Asp="D", Cys="C", Gln="Q", Glu="E", Gly="G",
  His="H", Ile="I", Leu="L", Lys="K", Met="M", Phe="F", Pro="P", Ser="S",
  Thr="T", Trp="W", Tyr="Y", Val="V", Ter="*", Xaa="X"
)
aa1to3_map <- setNames(names(aa3to1_map), aa3to1_map)

# Convert p.Leu57Pro → p.L57P (or vice versa)
aa3to1 <- function(hgvsp) {
  # Already 1-letter? (e.g., p.L57P — letters around digits are single uppercase)
  if (grepl("^p\\.[A-Z]\\d+[A-Z*]$", hgvsp)) return(hgvsp)
  s <- hgvsp
  for (aa3 in names(aa3to1_map)) {
    s <- gsub(aa3, aa3to1_map[[aa3]], s)
  }
  s
}

aa1to3 <- function(hgvsp) {
  # Already 3-letter? (e.g., p.Leu57Pro)
  if (grepl("^p\\.[A-Z][a-z]{2}\\d+[A-Z][a-z]{2}$", hgvsp)) return(hgvsp)
  # Extract parts: p.X123Y
  m <- regmatches(hgvsp, regexec("^p\\.([A-Z*])(\\d+)([A-Z*])$", hgvsp))[[1]]
  if (length(m) < 4) return(hgvsp)
  ref_1 <- m[2]; pos <- m[3]; alt_1 <- m[4]
  ref_3 <- if (ref_1 %in% names(aa1to3_map)) aa1to3_map[[ref_1]] else ref_1
  alt_3 <- if (alt_1 %in% names(aa1to3_map)) aa1to3_map[[alt_1]] else alt_1
  paste0("p.", ref_3, pos, alt_3)
}

# Add cache slot for dbNSFP
api_cache$dbnsfp <- list()

# =============================================================================
# ClinGen Gene-Disease Validity
# =============================================================================
# Queries the ClinGen Linked Data Hub (LDH) for gene validity assertions.
# Returns a list with:
#   classification : "Definitive" | "Strong" | "Moderate" | "Limited" |
#                    "Disputed" | "Refuted" | "No Known Disease Relationship"
#   moi            : mode of inheritance string (or "")
#   disease        : curated disease name (or "")
#   source         : "ClinGen LDH"
#
# API endpoint: https://ldh.genome.network/ldh/Gene/id/{HGNC_symbol}/ld
# Returns JSON with ldFor/ld arrays; we extract GeneValidityAssertion entities.
# Requires no authentication. Rate limit is lenient for interactive use.
# =============================================================================

# ── ClinGen gene-disease validity table ─────────────────────────────────────
# The per-gene APIs this used to call are gone: ldh.genome.network 404s for every
# gene (BRCA1 and TP53 included) and thegencc.org/api/v1/validity-prop answers
# {"message": ""}. The curation set is still published whole, as the CSV behind
# search.clinicalgenome.org/kb/gene-validity, so fetch it once per session and
# look genes up locally -- one request instead of three per gene, and no
# dependence on a per-gene endpoint staying up.
#
# Layout: 4 banner lines, a header, a "+++" rule, then the curations. Columns are
# GENE SYMBOL, GENE ID (HGNC), DISEASE LABEL, DISEASE ID (MONDO), MOI, SOP,
# CLASSIFICATION, ONLINE REPORT, CLASSIFICATION DATE, GCEP.
CLINGEN_GV_URL <- getOption("varviz.clingen_gv_url",
                            "https://search.clinicalgenome.org/kb/gene-validity/download")

clingen_gv_table <- function() {
  cached <- cache_get("clingen_gv", "all")
  if (!is.null(cached)) return(cached)
  tbl <- tryCatch({
    resp <- httr::GET(CLINGEN_GV_URL, httr::timeout(30))
    if (httr::status_code(resp) != 200) stop("HTTP ", httr::status_code(resp))
    txt <- httr::content(resp, "text", encoding = "UTF-8")
    df  <- utils::read.csv(text = txt, skip = 4, header = TRUE,
                           check.names = FALSE, stringsAsFactors = FALSE)
    df  <- df[df[[1]] != "+++++++++++", , drop = FALSE]
    if (ncol(df) < 7 || !nrow(df)) stop("unexpected layout: ", ncol(df), " cols, ", nrow(df), " rows")
    out <- data.frame(gene       = trimws(df[[1]]),
                      hgnc_id    = trimws(df[[2]]),
                      disease    = trimws(df[[3]]),
                      moi        = trimws(df[[5]]),
                      classification = trimws(df[[7]]),
                      report     = if (ncol(df) >= 8) trimws(df[[8]]) else "",
                      submitter  = if (ncol(df) >= 10) trimws(df[[10]]) else "ClinGen GCEP",
                      stringsAsFactors = FALSE)
    message("[ClinGen GV] Loaded ", nrow(out), " curations covering ",
            length(unique(out$gene)), " genes")
    out
  }, error = function(e) {
    message("[ClinGen GV] Could not load the validity table: ", e$message)
    NULL
  })
  # Cache the failure too, as an empty frame: without this every gene in the
  # session re-attempts a 30s download when ClinGen is unreachable.
  cache_set("clingen_gv", "all",
            if (is.null(tbl)) data.frame(gene = character(0), hgnc_id = character(0),
                                         disease = character(0), moi = character(0),
                                         classification = character(0),
                                         submitter = character(0),
                                         stringsAsFactors = FALSE) else tbl)
  cache_get("clingen_gv", "all")
}

fetch_clingen_validity <- function(gene_symbol, hgnc_id = NULL) {
  # Use HGNC ID as cache key if available (more stable than symbol)
  cache_key <- if (!is.null(hgnc_id) && nchar(hgnc_id) > 0) hgnc_id else gene_symbol
  cached <- cache_get("clingen", cache_key)
  if (!is.null(cached)) return(cached)

  tier_order <- c("Definitive" = 6, "Strong" = 5, "Moderate" = 4,
                  "Limited" = 3, "Disputed" = 2, "Refuted" = 1,
                  "No Known Disease Relationship" = 0)

  result <- list(
    classification = NA_character_,  # best single tier
    moi            = "",
    disease        = "",             # best single disease name
    source         = "ClinGen LDH",
    all_assertions = NULL            # data.frame: disease, classification, moi, submitter
  )

  # ── Helper: parse tier string ─────────────────────────────────────────────
  match_tier <- function(cls_str) {
    cls_str <- as.character(cls_str)
    matched <- names(tier_order)[sapply(names(tier_order),
                 function(t) grepl(t, cls_str, ignore.case = TRUE))]
    if (length(matched) > 0) matched[1] else NA_character_
  }

  # ── Source 1: the published validity table ────────────────────────────────
  gv <- clingen_gv_table()
  if (!is.null(gv) && nrow(gv) > 0) {
    hit <- if (!is.null(hgnc_id) && nchar(hgnc_id) > 0 && any(gv$hgnc_id == hgnc_id))
             gv[gv$hgnc_id == hgnc_id, , drop = FALSE]
           else gv[gv$gene == gene_symbol, , drop = FALSE]
    if (nrow(hit) > 0) {
      hit$tier <- vapply(hit$classification, match_tier, character(1))
      hit <- hit[!is.na(hit$tier), , drop = FALSE]
      if (nrow(hit) > 0) {
        df <- data.frame(disease = hit$disease, classification = hit$tier,
                         moi = hit$moi, submitter = hit$submitter,
                         report = hit$report, stringsAsFactors = FALSE)
        best <- df[which.max(tier_order[df$classification]), ]
        result$all_assertions <- df
        result$source         <- "ClinGen gene-disease validity"
        result$classification <- best$classification
        result$disease        <- best$disease
        result$moi            <- best$moi
        message("[ClinGen GV] ", gene_symbol, " -> ", best$classification,
                " (", nrow(df), " assertion", if (nrow(df) == 1) "" else "s", ")")
        cache_set("clingen", cache_key, result)
        return(result)
      }
    }
    message("[ClinGen GV] No curation for ", gene_symbol)
  }

  # ── Helper: try LDH URL and return parsed assertions or NULL ──────────────
  try_ldh_url <- function(url_suffix) {
    tryCatch({
      url  <- paste0("https://ldh.genome.network/ldh/Gene/id/",
                     URLencode(url_suffix, reserved = TRUE), "/ld")
      message("[ClinGen LDH] Trying: ", url)
      resp <- httr::GET(url, httr::timeout(12),
                        httr::add_headers(Accept = "application/json"))
      if (httr::status_code(resp) != 200) return(NULL)
      json    <- jsonlite::fromJSON(httr::content(resp, "text", encoding = "UTF-8"),
                                   simplifyVector = FALSE)
      ld_list <- json$ld
      if (is.null(ld_list) || length(ld_list) == 0) return(NULL)
      gva_items <- list()
      for (entry in ld_list) {
        gva <- entry$GeneValidityAssertion
        if (!is.null(gva) && length(gva) > 0) gva_items <- c(gva_items, gva)
      }
      if (length(gva_items) == 0) return(NULL)
      gva_items
    }, error = function(e) { message("[ClinGen LDH] Error: ", e$message); NULL })
  }

  # ── Source 1: ClinGen LDH ─────────────────────────────────────────────────
  # Try HGNC ID first (e.g. "HGNC:950"), then fall back to gene symbol
  # Some genes are indexed by HGNC ID in LDH, not by symbol
  ldh_ok <- tryCatch({
    gva_items <- if (!is.null(hgnc_id) && nchar(hgnc_id) > 0)
                   try_ldh_url(hgnc_id) else NULL
    if (is.null(gva_items))
      gva_items <- try_ldh_url(gene_symbol)
    if (is.null(gva_items)) { message("[ClinGen LDH] No data for: ", gene_symbol); FALSE
    } else {
      rows <- lapply(gva_items, function(item) {
            ec  <- item$entContent
            if (is.null(ec)) return(NULL)
            cls_raw <- if (!is.null(ec$classification)) as.character(ec$classification) else
                       if (!is.null(ec$classificationDescription)) as.character(ec$classificationDescription) else ""
            tier <- match_tier(cls_raw)
            if (is.na(tier)) return(NULL)
            dis <- if (!is.null(ec$disease))     as.character(ec$disease) else
                   if (!is.null(ec$diseaseName)) as.character(ec$diseaseName) else ""
            moi <- if (!is.null(ec$modeOfInheritance)) as.character(ec$modeOfInheritance) else ""
            aff <- if (!is.null(ec$affiliation))  as.character(ec$affiliation)  else
                   if (!is.null(ec$submitter))    as.character(ec$submitter)    else "ClinGen"
            data.frame(disease = dis, classification = tier, moi = moi,
                       submitter = aff, stringsAsFactors = FALSE)
          })
          rows <- Filter(Negate(is.null), rows)

          if (length(rows) > 0) {
            df <- do.call(rbind, rows)
            result$all_assertions <<- df
            df$tier_num <- tier_order[df$classification]
            best <- df[which.max(df$tier_num), ]
            result$classification <<- best$classification
            result$disease        <<- best$disease
            result$moi            <<- best$moi
            message("[ClinGen LDH] ", gene_symbol, " -> ", best$classification,
                    " (", nrow(df), " assertions)")
            TRUE
          } else FALSE
    }
  }, error = function(e) {
    message("[ClinGen LDH] Error for ", gene_symbol, ": ", e$message); FALSE
  })

  # ── Source 2: ClinGen Evidence Repository — removed, it cannot answer this ──
  # fetch_clingen_validity() returns GENE-DISEASE VALIDITY (Definitive ... Refuted).
  # erepo/api/classifications serves VARIANT interpretations (Pathogenic ... Benign)
  # from VCEPs, so match_tier() never matched and the branch could not contribute an
  # assertion. It also queried ?hgnc_id=, which the endpoint silently IGNORES: a CASR
  # request came back with Phenylketonuria VCEP records, and the only reason another
  # gene's calls were never grafted onto this one is that the tier mapping failed. The
  # response is keyed "variantInterpretations", not "results", so the items fallback
  # ran $ over an atomic "@context" string and threw "$ operator is invalid for atomic
  # vectors" on every gene load -- caught, logged, and misread as an API outage.
  # ClinGen curations reach the app through GenCC below, which carries them as a
  # submitter. The correct filter, if a variant-level use is ever wanted, is ?gene=<symbol>.

  # ── Source 3: GenCC API ───────────────────────────────────────────────────
  # https://thegencc.org/api/v1/validity-prop?hgnc_id=HGNC:XXXXX
  # Supplements or replaces ClinGen when no assertions found above
  gencc_hgnc <- if (!is.null(hgnc_id) && nchar(hgnc_id) > 0) hgnc_id else NULL
  if (is.null(result$all_assertions) || is.na(result$classification)) {
    tryCatch({
      # Look up HGNC ID if not provided
      if (is.null(gencc_hgnc)) {
        hj <- tryCatch({
          hr <- httr::GET(
            paste0("https://rest.genenames.org/fetch/symbol/",
                   URLencode(gene_symbol, reserved = TRUE)),
            httr::add_headers(Accept = "application/json"), httr::timeout(8)
          )
          jsonlite::fromJSON(httr::content(hr, "text", encoding = "UTF-8"),
                             simplifyVector = FALSE)
        }, error = function(e) NULL)
        docs <- if (!is.null(hj)) hj$response$docs else NULL
        gencc_hgnc <- if (!is.null(docs) && length(docs) > 0) docs[[1]]$hgnc_id else NULL
      }

      if (!is.null(gencc_hgnc)) {
        hgnc_num <- sub("HGNC:", "", gencc_hgnc)
        gc_resp <- httr::GET(
          paste0("https://thegencc.org/api/v1/validity-prop?hgnc_id=HGNC:", hgnc_num),
          httr::add_headers(Accept = "application/json"), httr::timeout(12)
        )
        if (httr::status_code(gc_resp) == 200) {
          gj <- jsonlite::fromJSON(httr::content(gc_resp, "text", encoding = "UTF-8"),
                                   simplifyVector = FALSE)
          items <- if (!is.null(gj$data)) gj$data else list()
          rows <- lapply(items, function(it) {
            cls_raw <- if (!is.null(it$classification_title)) it$classification_title else
                       if (!is.null(it$classification))       as.character(it$classification) else ""
            # Map GenCC classifications to ClinGen tier names
            tier <- if (grepl("definitive",         cls_raw, ignore.case=TRUE)) "Definitive"   else
                    if (grepl("strong",              cls_raw, ignore.case=TRUE)) "Strong"       else
                    if (grepl("moderate",            cls_raw, ignore.case=TRUE)) "Moderate"     else
                    if (grepl("limited",             cls_raw, ignore.case=TRUE)) "Limited"      else
                    if (grepl("disputed",            cls_raw, ignore.case=TRUE)) "Disputed"     else
                    if (grepl("refuted",             cls_raw, ignore.case=TRUE)) "Refuted"      else
                    if (grepl("no known|animal|cel", cls_raw, ignore.case=TRUE)) "No Known Disease Relationship" else
                    NA_character_
            if (is.na(tier)) return(NULL)
            dis <- if (!is.null(it$disease_title)) it$disease_title else
                   if (!is.null(it$disease))       as.character(it$disease) else ""
            moi <- if (!is.null(it$moi_title)) it$moi_title else ""
            sub <- if (!is.null(it$submitter_title)) it$submitter_title else "GenCC"
            data.frame(disease=dis, classification=tier, moi=moi,
                       submitter=sub, stringsAsFactors=FALSE)
          })
          rows <- Filter(Negate(is.null), rows)
          if (length(rows) > 0) {
            df <- do.call(rbind, rows)
            result$all_assertions <<- df
            result$source <<- "GenCC"
            df$tier_num <- tier_order[df$classification]
            best <- df[which.max(df$tier_num), ]
            result$classification <<- best$classification
            result$disease        <<- best$disease
            result$moi            <<- best$moi
            message("[GenCC] ", gene_symbol, " -> ", best$classification,
                    " (", nrow(df), " submitters)")
          }
        }
      }
    }, error = function(e) {
      message("[GenCC] Error for ", gene_symbol, ": ", e$message)
    })
  }

  # Only cache if we got real data — don't cache failures/unknowns
  if (!is.na(result$classification)) {
    cache_set("clingen", cache_key, result)
    # Also cache under gene symbol as secondary key so symbol-based lookups hit cache too
    if (cache_key != gene_symbol) cache_set("clingen", gene_symbol, result)
  }
  result
}

# --- Fetch dbNSFP data from MyVariant.info ---
fetch_dbnsfp <- function(gene_name, hgvsp) {
  # Clean inputs: trim whitespace, remove leading "p." duplication
  gene_name <- trimws(gene_name)
  hgvsp <- trimws(hgvsp)
  if (nchar(gene_name) == 0 || nchar(hgvsp) == 0) return(NULL)
  
  cache_key <- paste0(gene_name, ":", hgvsp)
  cached <- cache_get("dbnsfp", cache_key)
  if (!is.null(cached)) {
    if (identical(cached, NA)) return(NULL)  # cached miss
    return(cached)
  }
  
  # Try both 3-letter and 1-letter forms
  hgvsp_1 <- aa3to1(hgvsp)
  hgvsp_3 <- aa1to3(hgvsp)
  variants_to_try <- unique(c(hgvsp, hgvsp_3, hgvsp_1))
  
  for (v in variants_to_try) {
    tryCatch({
      # Build the q= parameter as a single string, then encode the whole thing.
      # Escape Lucene metacharacters so an hgvsp like "p.R213*" is matched as a literal
      # term, never parsed as a "*" wildcard (which silently returns a wrong record).
      vv <- trimws(v)
      q_param <- paste0("dbnsfp.genename:", escape_lucene(gene_name),
                        " AND dbnsfp.hgvsp:(", escape_lucene(vv), ")")
      url <- paste0("https://myvariant.info/v1/query?",
                     "q=", URLencode(q_param, reserved = TRUE),
                     "&fields=dbnsfp,clinvar,dbsnp,cadd&size=5")
      message("[dbNSFP] Trying: ", gene_name, " ", v, " -> ", url)
      resp <- httr::GET(url, httr::timeout(15))
      if (httr::status_code(resp) != 200) {
        message("[dbNSFP] HTTP ", httr::status_code(resp), " for ", v)
        next
      }

      json_text <- httr::content(resp, "text", encoding = "UTF-8")
      parsed <- jsonlite::fromJSON(json_text, simplifyVector = FALSE)

      hits <- parsed$hits
      if (!is.null(hits) && length(hits) > 0) {
        # Verify the hit actually carries this hgvsp before trusting it — mirror the
        # intersect-style re-key check in fetch_dbnsfp_batch. Guards against a stray
        # wildcard/near-match record being attributed to the queried protein change.
        for (h in hits) {
          hit_hgvsps <- h$dbnsfp$hgvsp
          if (is.list(hit_hgvsps)) hit_hgvsps <- unlist(hit_hgvsps)
          if (length(hit_hgvsps) > 0 && vv %in% hit_hgvsps) {
            message("[dbNSFP] HIT for ", gene_name, " ", v, " — keys: ",
                    paste(names(h$dbnsfp)[1:min(8, length(names(h$dbnsfp)))], collapse = ", "))
            cache_set("dbnsfp", cache_key, h)
            return(h)
          }
        }
      }
    }, error = function(e) {
      message("[dbNSFP] Error querying ", v, ": ", e$message)
    })
    Sys.sleep(0.2)  # rate limit courtesy
  }
  
  message("[dbNSFP] No hits for ", gene_name, " ", hgvsp)
  cache_set("dbnsfp", cache_key, NA)  # cache miss to avoid re-querying
  return(NULL)
}

# Bulk REVEL/AM/CADD for a set of dbNSFP hgvsps for one gene, via one MyVariant.info GET
# per <=200 hgvsps (Lucene "genename AND hgvsp:(v1 OR v2 OR ...)"), replacing per-variant GETs.
# Returns data.frame(hgvsp, revel, am, cadd); unmatched hgvsps are omitted.
#
# DEVIATION FROM ORIGINAL SPEC (POST /v1/query with scopes="dbnsfp.hgvsp"): live-tested and
# rejected. That batch/scopes endpoint ignores gene_name entirely — hgvsp notation collides
# across many unrelated genes (e.g. "p.R130G" hit ITSN1, NADK2, TNFRSF8, RAB41, ... with REVEL
# ranging 0.04-0.78 across them), and even at size=100 the target gene's row can be pushed out
# of the page entirely (confirmed: SNCA p.A53T returns ZERO hits at size=100 for that endpoint,
# since hundreds of other genes share that generic amino-acid notation and rank higher).
# Also, dbnsfp.revel/alphamissense are {rankscore, score} objects (score = per-transcript list),
# not plain numbers, so `as.numeric(h$dbnsfp$revel %||% NA)` throws "'list' object cannot be
# coerced to type 'double'" — confirmed live.
# Fix: use the GET query endpoint (like fetch_dbnsfp above) with an explicit
# "dbnsfp.genename:<gene> AND dbnsfp.hgvsp:(<v1> OR <v2> OR ...)" clause, so gene-scoping is
# enforced server-side instead of hoped-for client-side. Chunk size 200 (not 1000): URL length
# stress-tested at ~3KB for 200 terms — comfortably under common 8KB proxy/server limits;
# raise it if profiling shows headroom.
# Escape Lucene/query_string metacharacters so an hgvsp/gene value is always matched as a
# literal term, never parsed as a wildcard/prefix/grouping operator (e.g. dbNSFP's "p.R130*"
# nonsense-variant notation must not become a live "*" wildcard query).
escape_lucene <- function(x) {
  gsub('([-+!(){}\\[\\]^"~*?:\\\\&|/])', '\\\\\\1', x, perl = TRUE)
}

fetch_dbnsfp_batch <- function(gene_name, hgvsps) {
  empty_df <- function() data.frame(hgvsp=character(), revel=numeric(),
                                     am=numeric(), cadd=numeric(), stringsAsFactors = FALSE)
  gene_name <- trimws(gene_name)
  hgvsps <- unique(trimws(hgvsps[!is.na(hgvsps)]))
  hgvsps <- hgvsps[nchar(hgvsps) > 0]
  if (length(hgvsps) == 0 || nchar(gene_name) == 0) return(empty_df())

  chunk_size <- 200
  chunks <- split(hgvsps, ceiling(seq_along(hgvsps) / chunk_size))
  rows <- list()
  seen <- character()
  for (ch in chunks) {
    q <- paste0("dbnsfp.genename:", escape_lucene(gene_name),
                " AND dbnsfp.hgvsp:(", paste(escape_lucene(ch), collapse = " OR "), ")")
    url <- paste0("https://myvariant.info/v1/query?",
                  "q=", URLencode(q, reserved = TRUE),
                  "&fields=", URLencode("dbnsfp.genename,dbnsfp.hgvsp,dbnsfp.revel,dbnsfp.alphamissense,cadd.phred",
                                        reserved = TRUE),
                  "&size=1000")  # MyVariant's max page size; gene-scoped result count is always well under it
    resp <- tryCatch(httr::GET(url, httr::timeout(30)), error = function(e) NULL)
    if (is.null(resp) || httr::status_code(resp) != 200) next
    parsed <- tryCatch(
      jsonlite::fromJSON(httr::content(resp, "text", encoding = "UTF-8"), simplifyVector = FALSE),
      error = function(e) NULL)
    if (is.null(parsed)) next  # malformed/non-JSON body on an HTTP-200 (proxy page, truncation, etc) — skip chunk, don't crash
    if (!is.null(parsed$hits) && length(parsed$hits) >= 1000) {
      message("[dbNSFP batch] WARNING: hit count reached the size=1000 cap for gene ", gene_name,
              " — results may be truncated, some requested hgvsps could be silently missing")
    }
    for (h in parsed$hits) {
      hit_genenames <- h$dbnsfp$genename
      if (is.list(hit_genenames)) hit_genenames <- unlist(hit_genenames)
      # A dbnsfp block can span >1 gene (readthrough/fusion/overlapping loci); reject the whole
      # hit unless every gene it names is the one we asked for, so an hgvsp belonging to a
      # different co-listed gene's transcript can never be attributed to gene_name (required
      # correctness invariant — do not relax this to "any() matches").
      if (is.null(hit_genenames) || length(hit_genenames) == 0 ||
          anyNA(hit_genenames) || !all(hit_genenames == gene_name)) next  # fail closed on empty/NA
      hit_hgvsps <- h$dbnsfp$hgvsp
      if (is.list(hit_hgvsps)) hit_hgvsps <- unlist(hit_hgvsps)
      # Required correctness invariant: re-key off the hit's own hgvsp field via intersect()
      # rather than trusting the OR-list position, so scores are only attached to hgvsps this
      # specific hit actually carries. Do not remove in a future refactor.
      matched <- intersect(ch, hit_hgvsps)  # tie hit back to the caller's requested notation(s)
      for (hg in matched) {
        if (hg %in% seen) next  # first matching hit per hgvsp wins
        seen <- c(seen, hg)
        rows[[length(rows) + 1]] <- data.frame(
          hgvsp = hg,
          revel = safe_extract_num(h$dbnsfp, "revel", "score"),
          am    = safe_extract_num_tx(h$dbnsfp, dbnsfp_mane_index(h$dbnsfp),
                                      "alphamissense", "score"),
          cadd  = safe_extract_num(h, "cadd", "phred"),
          stringsAsFactors = FALSE)
      }
    }
    Sys.sleep(0.2)  # rate-limit courtesy, matches existing dbNSFP path
  }
  if (length(rows) == 0) return(empty_df())
  do.call(rbind, rows)
}

# Live gene-specific calibration: fetch both ClinVar arms, score via dbNSFP batch,
# join on hgvsp, then assemble. Caches the scored arms per gene; recomputes stats
# per (query_hgvsp, min_sens) which are cheap.
gene_calibration_live <- function(gene_name, query_hgvsp = NULL, min_sens = 0.90) {
  arms <- cache_get("gene_calib", gene_name)
  if (is.null(arms)) {
    pv <- extract_clinvar(gene_name)             # P/LP arm (default clinsig="path")
    bn <- extract_clinvar(gene_name, "benign")   # LB/B arm
    add_scores <- function(df) {
      if (is.null(df) || !nrow(df)) return(data.frame(hgvsp=character(), revel=numeric(),
                                                      am=numeric(), cadd=numeric()))
      hg <- parse_clinvar_hgvsp(df$name)
      sc <- fetch_dbnsfp_batch(gene_name, hg)
      m <- merge(data.frame(hgvsp = hg, stringsAsFactors = FALSE), sc, by = "hgvsp")
      # Dedup by protein change: >1 ClinVar record can map to the same hgvsp, and the
      # merge would then emit one scored row per record, inflating N and biasing LR+.
      # Keep first occurrence so each protein change counts exactly once per arm.
      m[!duplicated(m$hgvsp), , drop = FALSE]
    }
    arms <- list(path = add_scores(pv), benign = add_scores(bn),
                 n_raw = list(path = if (is.null(pv)) 0 else nrow(pv),
                              benign = if (is.null(bn)) 0 else nrow(bn)))
    cache_set("gene_calib", gene_name, arms)
  }
  res <- gene_calibration(arms$path, arms$benign,
                          query_hgvsp = query_hgvsp, min_sens = min_sens)
  scored <- nrow(arms$path) + nrow(arms$benign)
  raw    <- arms$n_raw$path + arms$n_raw$benign
  res$match_rate <- if (raw > 0) scored / raw else 0
  res$n_raw <- arms$n_raw
  res
}

# =============================================================================
# MULTI-CONSERVATION TRACK — UCSC REST API
# =============================================================================
# Fetches per-base PhyloP 100V, PhyloP 470M, PhastCons 100V
# from the UCSC Genome Browser REST API for the full CDS of a gene.
# Genomic coords are obtained from Ensembl REST API (/lookup/symbol).
# Scores are then mapped back to amino acid positions (codon midpoint).
#
# Track names (hg38):
#   PhyloP 100-way vertebrate : phyloP100wayAll
#   PhyloP 470-way mammalian  : phyloP470way
#   PhastCons 100-way         : phastCons100way
# =============================================================================

#' Get canonical transcript CDS exon structure from Ensembl REST API
#' Returns a data.frame: exon_rank, chr, genomic_start, genomic_end, strand
#' Coordinates are 1-based, inclusive (converted from Ensembl 0-based half-open)
fetch_ensembl_exons <- function(gene_symbol) {
  cache_key <- paste0("exons_", gene_symbol)
  cached <- cache_get("ucsc_cons", cache_key)
  if (!is.null(cached)) return(cached)

  # Out-of-band exon cache. A failure here is not cosmetic: the caller derives
  # chrom_for_gene from it, and a NA chrom silently disables the dbNSFP and
  # REVEL preloads, so conservation reads as GERP=NA and PM1/PP3 collapse with
  # the row count intact. rest.ensembl.org returns sporadic 500s/timeouts even
  # when healthy from curl, so allow a primed copy to stand in.
  ov <- file.path(ENSEMBL_OVERRIDE_DIR, paste0(gene_symbol, "_exons.rds"))
  if (file.exists(ov)) {
    got <- tryCatch(readRDS(ov), error = function(e) NULL)
    if (!is.null(got) && nrow(got) > 0) {
      message("[UCSC Cons] Using local exon table: ", ov)
      cache_set("ucsc_cons", cache_key, got)
      return(got)
    }
  }

  # Ensembl REST is occasionally slow — retry transient timeouts/5xx with
  # backoff (mirrors the gnomAD path) so one slow response doesn't drop the
  # whole conservation track. Returns a 200 response or NULL after 3 tries.
  ens_get <- function(url, what) {
    for (attempt in 1:3) {
      resp <- tryCatch(
        httr::GET(url, httr::timeout(20),
                  httr::add_headers(Accept = "application/json")),
        error = function(e) {
          message("[UCSC Cons] ", what, " attempt ", attempt, " error: ", e$message)
          NULL
        }
      )
      if (!is.null(resp) && httr::status_code(resp) == 200) return(resp)
      if (!is.null(resp))
        message("[UCSC Cons] ", what, " attempt ", attempt,
                " HTTP ", httr::status_code(resp))
      if (attempt < 3) Sys.sleep(2 * attempt)
    }
    NULL
  }

  tryCatch({
    # Step 1: Get canonical transcript ID
    url_gene <- paste0(
      "https://rest.ensembl.org/lookup/symbol/homo_sapiens/", gene_symbol,
      "?content-type=application/json&expand=1"
    )
    resp <- ens_get(url_gene, paste0("gene lookup ", gene_symbol))
    if (is.null(resp)) {
      message("[UCSC Cons] Ensembl lookup failed for ", gene_symbol,
              " after retries")
      return(NULL)
    }
    gene_json <- jsonlite::fromJSON(
      httr::content(resp, "text", encoding = "UTF-8"),
      simplifyVector = FALSE
    )

    # Pick canonical transcript (is_canonical == 1) or longest CDS
    transcripts <- gene_json$Transcript
    if (is.null(transcripts) || length(transcripts) == 0) {
      message("[UCSC Cons] No transcripts found for ", gene_symbol)
      return(NULL)
    }

    canon_tx <- NULL
    for (tx in transcripts) {
      if (!is.null(tx$is_canonical) && tx$is_canonical == 1) {
        canon_tx <- tx
        break
      }
    }
    # Fall back to longest CDS if no canonical flag
    if (is.null(canon_tx)) {
      cds_lengths <- sapply(transcripts, function(tx) {
        if (!is.null(tx$Translation$length)) tx$Translation$length else 0L
      })
      canon_tx <- transcripts[[which.max(cds_lengths)]]
    }

    tx_id  <- canon_tx$id
    strand <- if (!is.null(canon_tx$strand)) canon_tx$strand else 1
    chr    <- if (!is.null(canon_tx$seq_region_name)) canon_tx$seq_region_name else gene_json$seq_region_name

    message("[UCSC Cons] Canonical transcript: ", tx_id, " | chr", chr,
            " | strand: ", strand)

    # Step 2: Get exon structure with CDS phase info
    url_tx <- paste0(
      "https://rest.ensembl.org/lookup/id/", tx_id,
      "?content-type=application/json&expand=1"
    )
    resp2 <- ens_get(url_tx, paste0("transcript lookup ", tx_id))
    if (is.null(resp2)) {
      message("[UCSC Cons] Ensembl transcript lookup failed for ", tx_id,
              " after retries")
      return(NULL)
    }
    tx_json <- jsonlite::fromJSON(
      httr::content(resp2, "text", encoding = "UTF-8"),
      simplifyVector = FALSE
    )

    exons <- tx_json$Exon
    if (is.null(exons) || length(exons) == 0) {
      message("[UCSC Cons] No exons found for ", tx_id)
      return(NULL)
    }

    # Build exon data.frame — convert Ensembl 0-based half-open to 1-based inclusive
    exon_df <- do.call(rbind, lapply(seq_along(exons), function(i) {
      ex <- exons[[i]]
      data.frame(
        exon_rank    = i,
        chr          = as.character(chr),
        genomic_start = as.integer(ex$start),   # Ensembl already 1-based
        genomic_end   = as.integer(ex$end),
        strand        = as.integer(strand),
        stringsAsFactors = FALSE
      )
    }))

    # Sort exons by genomic position on correct strand
    exon_df <- exon_df[order(exon_df$genomic_start), , drop = FALSE]

    # Get CDS start/end from Translation object to trim UTRs
    if (!is.null(tx_json$Translation)) {
      cds_start_genomic <- as.integer(tx_json$Translation$start)
      cds_end_genomic   <- as.integer(tx_json$Translation$end)
      exon_df <- exon_df[
        exon_df$genomic_end   >= cds_start_genomic &
        exon_df$genomic_start <= cds_end_genomic, , drop = FALSE
      ]
      # Trim partial first/last exon to CDS boundary
      exon_df$genomic_start[1] <- max(exon_df$genomic_start[1], cds_start_genomic)
      exon_df$genomic_end[nrow(exon_df)] <- min(
        exon_df$genomic_end[nrow(exon_df)], cds_end_genomic
      )
    }

    # Reverse for minus-strand genes so exons are CDS-order (AA position 1 first)
    if (strand == -1) exon_df <- exon_df[nrow(exon_df):1, , drop = FALSE]
    exon_df$exon_rank <- seq_len(nrow(exon_df))

    message("[UCSC Cons] Exons (CDS trimmed): ", nrow(exon_df),
            " | Total CDS nt: ",
            sum(exon_df$genomic_end - exon_df$genomic_start + 1))

    cache_set("ucsc_cons", cache_key, exon_df)
    return(exon_df)

  }, error = function(e) {
    message("[UCSC Cons] Ensembl exon fetch error: ", e$message)
    return(NULL)
  })
}


#' Convert amino acid position to genomic coordinate (hg38, 1-based)
#' Returns the genomic position of the FIRST base of the codon for aa_pos
#' @param aa_pos  Integer amino acid position (1-based)
#' @param exon_df data.frame from fetch_ensembl_exons()
#' @return integer genomic position, or NA
aa_to_genomic <- function(aa_pos, exon_df) {
  if (is.null(exon_df) || nrow(exon_df) == 0) return(NA_integer_)
  nt_pos <- (as.integer(aa_pos) - 1L) * 3L + 1L  # 1st nt of codon

  strand    <- exon_df$strand[1]
  cumulative <- 0L

  if (strand == 1) {
    for (i in seq_len(nrow(exon_df))) {
      exon_len <- exon_df$genomic_end[i] - exon_df$genomic_start[i] + 1L
      if (cumulative + exon_len >= nt_pos) {
        offset <- nt_pos - cumulative - 1L
        return(as.integer(exon_df$genomic_start[i] + offset))
      }
      cumulative <- cumulative + exon_len
    }
  } else {
    # Minus strand: exon_df already reversed so exon 1 is highest genomic coords
    for (i in seq_len(nrow(exon_df))) {
      exon_len <- exon_df$genomic_end[i] - exon_df$genomic_start[i] + 1L
      if (cumulative + exon_len >= nt_pos) {
        offset <- nt_pos - cumulative - 1L
        return(as.integer(exon_df$genomic_end[i] - offset))
      }
      cumulative <- cumulative + exon_len
    }
  }
  return(NA_integer_)
}


#' Fetch conservation scores from UCSC REST API for a genomic window
#' Returns a list: phylop100, phylop470, phastcons
#' Each element is a named numeric vector: names = genomic positions (as character)

fetch_ucsc_window <- function(chr, start, end) {
  # Ensure chr has "chr" prefix
  chr_ucsc <- if (grepl("^chr", chr)) chr else paste0("chr", chr)

  base_url <- "https://api.genome.ucsc.edu/getData/track"

  # Helper: try a track name, return named numeric vector pos->value or NULL
  fetch_track <- function(track_name) {
    url <- paste0(base_url,
                  "?genome=hg38;track=", track_name,
                  ";chrom=", chr_ucsc,
                  ";start=", start - 1L,   # UCSC REST uses 0-based half-open
                  ";end=",   end)
    tryCatch({
      resp <- httr::GET(url, httr::timeout(30))
      if (httr::status_code(resp) != 200) {
        message("[UCSC Cons] HTTP ", httr::status_code(resp), " for track='", track_name, "'")
        return(NULL)
      }
      raw_text <- httr::content(resp, "text", encoding = "UTF-8")
      parsed <- jsonlite::fromJSON(raw_text, simplifyVector = TRUE)
      top_keys <- names(parsed)

      # UCSC REST API wiggle/bigWig response structure (confirmed from phastCons log):
      # parsed$<chromName>  e.g. parsed$chr14  — this IS the data container
      # It can be:
      #   A) data.frame with cols: start, end, value  (fixedStep / variableStep wig)
      #   B) list with $start (int vec) and $value (num vec)
      #   C) data.frame with chromStart, dataValue (BED-like)
      # Other top-level keys: downloadTime, genome, track, start, end, chrom, itemsReturned

      extract_pv <- function(obj) {
        if (is.null(obj)) return(NULL)
        # data.frame with start + value
        if (is.data.frame(obj)) {
          if ("start" %in% names(obj) && "value" %in% names(obj)) {
            pos <- as.integer(obj$start) + 1L  # 0-based -> 1-based
            val <- as.numeric(obj$value)
            return(list(pos = pos, val = val))
          }
          if ("chromStart" %in% names(obj)) {
            vc <- intersect(c("value","score","dataValue"), names(obj))[1]
            if (!is.na(vc)) {
              pos <- as.integer(obj$chromStart) + 1L
              val <- as.numeric(obj[[vc]])
              return(list(pos = pos, val = val))
            }
          }
        }
        # list with $start and $value vectors
        if (is.list(obj) && !is.data.frame(obj) &&
            !is.null(obj$start) && !is.null(obj$value)) {
          pos <- as.integer(unlist(obj$start)) + 1L
          val <- as.numeric(unlist(obj$value))
          return(list(pos = pos, val = val))
        }
        return(NULL)
      }

      # Try: chrom key (e.g. "chr14"), then track_name key, then "data", then top-level
      candidate_keys <- c(chr_ucsc, track_name, "data")
      for (key in candidate_keys) {
        obj <- parsed[[key]]
        pv  <- extract_pv(obj)
        if (!is.null(pv) && length(pv$pos) > 0) {
          message("[UCSC Cons] ", track_name, ": ", length(pv$pos), " positions via $",
                  key, " | range ", min(pv$pos), "-", max(pv$pos))
          return(setNames(pv$val, as.character(pv$pos)))
        }
      }
      # top-level start/value fallback
      pv <- extract_pv(parsed)
      if (!is.null(pv) && length(pv$pos) > 0) {
        message("[UCSC Cons] ", track_name, ": ", length(pv$pos), " positions via top-level")
        return(setNames(pv$val, as.character(pv$pos)))
      }

      # Dump first 500 chars of response for debugging unknown track structures
      message("[UCSC Cons] ", track_name, ": no data extracted. Top keys: ",
              paste(top_keys, collapse=", "),
              " | Response preview: ",
              substr(gsub("\\s+", " ", raw_text), 1, 300))
      return(NULL)
    }, error = function(e) {
      message("[UCSC Cons] Error fetching ", track_name, ": ", e$message)
      return(NULL)
    })
  }

  # Helper: try primary track name, then fallback names
  fetch_track_with_fallbacks <- function(...) {
    names_to_try <- c(...)
    for (nm in names_to_try) {
      result <- fetch_track(nm)
      if (!is.null(result) && length(result) > 0) return(result)
    }
    return(NULL)
  }

  list(
    phylop100 = fetch_track_with_fallbacks("phyloP100way", "phyloP100wayAll"),
    phylop470 = fetch_track_with_fallbacks("phyloP30way",  "phyloP30wayAll", "phyloP17wayAll"),
    phastcons = fetch_track_with_fallbacks("phastCons100way", "phastCons100wayAll")
  )
}


#' Main function: fetch all 4 conservation scores for a full gene
#' Returns data.frame: aa_pos, phylop100, phylop470, phastcons
#' All scores normalized to [0,1]; raw scores kept in *_raw columns
#' @param gene_symbol  Gene name, e.g. "PPP2R5C"
#' @param prot_length  Integer protein length in amino acids
fetch_conservation_scores <- function(gene_symbol, prot_length) {
  cache_key <- gene_symbol
  cached <- cache_get("ucsc_cons", cache_key)
  if (!is.null(cached)) {
    message("[UCSC Cons] Cache hit for ", gene_symbol)
    return(cached)
  }
  # Disk table before the windows. PhyloP and PhastCons feed PP3/BP4 and the
  # conservation-corroborated PM1_strong upgrade, and a full gene is dozens of
  # 50 kb UCSC window requests, so refetching them is both slow and a source of
  # drift between runs.
  if (!payload_cache_refresh()) {
    .cons_disk <- payload_cache_read_rds("ucsc_cons", cache_key)
    if (!is.null(.cons_disk) && is.data.frame(.cons_disk) && nrow(.cons_disk) > 0) {
      message("[UCSC Cons] Using primed table: ",
              file.path(payload_cache_dir("ucsc_cons"), paste0(cache_key, ".rds")),
              " (", nrow(.cons_disk), " positions)")
      cache_set("ucsc_cons", cache_key, .cons_disk)
      return(.cons_disk)
    }
  }

  message("[UCSC Cons] Starting conservation fetch for ", gene_symbol,
          " (", prot_length, " aa)")

  # Step 1: Get exon coords
  exon_df <- fetch_ensembl_exons(gene_symbol)
  if (is.null(exon_df)) {
    message("[UCSC Cons] Cannot proceed — no exon data")
    return(NULL)
  }

  chr    <- exon_df$chr[1]
  strand <- exon_df$strand[1]

  gene_start <- min(exon_df$genomic_start)
  gene_end   <- max(exon_df$genomic_end)

  # Step 2: Fetch UCSC data for the full genomic span of CDS
  # Split into windows ≤ 50,000 bp to respect UCSC API limits
  win_size   <- 50000L
  windows    <- seq(gene_start, gene_end, by = win_size)

  # Accumulate windows as lists first, then combine once — avoids O(n^2) c() growth
  raw_windows <- list(phylop100 = list(), phylop470 = list(), phastcons = list())

  for (win_start in windows) {
    win_end <- min(win_start + win_size - 1L, gene_end)
    message("[UCSC Cons] Fetching window chr", chr, ":", win_start, "-", win_end)
    win_data <- fetch_ucsc_window(chr, win_start, win_end)
    Sys.sleep(0.3)  # rate limit courtesy
    for (nm in names(raw_windows)) {
      if (!is.null(win_data[[nm]]) && length(win_data[[nm]]) > 0)
        raw_windows[[nm]] <- c(raw_windows[[nm]], list(win_data[[nm]]))
    }
  }
  # Combine all windows into single named vectors in one pass
  all_tracks <- lapply(raw_windows, function(wlist) {
    if (length(wlist) == 0) return(NULL)
    do.call(c, wlist)
  })

  # Step 3: Map genomic positions -> amino acid positions
  # Convert named vectors to environments for O(1) lookup (avoids %in% names() per AA)
  make_env <- function(named_vec) {
    if (is.null(named_vec) || length(named_vec) == 0) return(NULL)
    e <- new.env(hash = TRUE, parent = emptyenv(), size = length(named_vec))
    for (i in seq_along(named_vec)) assign(names(named_vec)[i], named_vec[[i]], envir = e)
    e
  }
  env100 <- make_env(all_tracks$phylop100)
  env470 <- make_env(all_tracks$phylop470)
  envcst <- make_env(all_tracks$phastcons)

  message("[UCSC Cons] Track sizes: phylop100=", length(all_tracks$phylop100),
          " phylop470=", length(all_tracks$phylop470),
          " phastcons=", length(all_tracks$phastcons))

  aa_positions  <- seq_len(prot_length)
  p100 <- rep(NA_real_, prot_length)
  p470 <- rep(NA_real_, prot_length)
  pcst <- rep(NA_real_, prot_length)

  for (aa in aa_positions) {
    gpos <- aa_to_genomic(aa, exon_df)
    if (is.na(gpos)) next
    gk <- as.character(gpos)
    if (!is.null(env100) && exists(gk, envir = env100, inherits = FALSE))
      p100[aa] <- get(gk, envir = env100, inherits = FALSE)
    if (!is.null(env470) && exists(gk, envir = env470, inherits = FALSE))
      p470[aa] <- get(gk, envir = env470, inherits = FALSE)
    if (!is.null(envcst) && exists(gk, envir = envcst, inherits = FALSE))
      pcst[aa] <- get(gk, envir = envcst, inherits = FALSE)
  }

  result <- data.frame(
    aa_pos        = aa_positions,
    phylop100_raw = p100,
    phylop470_raw = p470,
    phastcons_raw = pcst,
    stringsAsFactors = FALSE
  )

  # Step 4: Normalize each score to [0, 1] (min-max, NA-aware)
  # Raw values preserve the real biological scale in tooltips
  normalize_01 <- function(x) {
    rng <- range(x, na.rm = TRUE)
    if (diff(rng) == 0) return(ifelse(is.na(x), NA_real_, 0.5))
    (x - rng[1]) / diff(rng)
  }

  result$phylop100  <- normalize_01(result$phylop100_raw)
  result$phylop470  <- normalize_01(result$phylop470_raw)
  result$phastcons  <- normalize_01(result$phastcons_raw)


  n_covered <- sum(!is.na(result$phylop100))
  message("[UCSC Cons] Done. ", n_covered, "/", prot_length,
          " AA positions covered by PhyloP 100V")

  payload_cache_write_rds("ucsc_cons", cache_key, result,
                          meta = list(gene = gene_symbol, prot_length = prot_length,
                                      chr = chr, gene_start = gene_start,
                                      gene_end = gene_end, window_bp = win_size,
                                      n_windows = length(windows),
                                      positions_covered = n_covered,
                                      source = "UCSC hgGeneGraph/wiggle windows"))
  cache_set("ucsc_cons", cache_key, result)
  return(result)
}


#' Plot the multi-conservation track
#' 3 overlapping line plots: PhyloP 100V, PhyloP 470M, PhastCons
#' Y-axis: normalized 0–1; raw score in hover tooltip
#' @param cons_data   data.frame from fetch_conservation_scores()
#' @param prot_length Integer protein length
#' @param highlight   data.frame with prot_pos column (user variants for vlines)
plot_multiconservation <- function(cons_data, prot_length, highlight = data.frame()) {

  # Colour palette — distinct, accessible, matches VarViz style
  cons_colors <- c(
    "PhyloP 100V" = "#2196F3",   # blue
    "PhyloP 470M" = "#9C27B0",   # purple
    "PhastCons"   = "#4CAF50"    # green
  )

  # Empty / loading state — return a native plotly (not ggplotly) so xaxis range
  # is set correctly and subplot() can align it with the other tracks
  if (is.null(cons_data) || nrow(cons_data) == 0) {
    msg <- if (is.null(cons_data)) "Fetching conservation scores from UCSC…" else
                                   "No conservation data returned"
    return(
      plotly::plot_ly() %>%
        plotly::add_annotations(
          x = prot_length / 2, y = 0.5, text = msg,
          showarrow = FALSE,
          font = list(size = 11, color = "#94a3b8")
        ) %>%
        plotly::layout(
          yaxis = list(
            title = list(text = "<b>Multi-<br>Conservation</b>",
                         font = list(size = vv_medium, family = "Helvetica")),
            range = c(0, 1), showticklabels = FALSE, showgrid = FALSE
          ),
          xaxis = list(range = c(0, prot_length), showgrid = FALSE),
          margin = list(l = 55, r = 10, t = 5, b = 5)
        )
    )
  }

  # Build long-format for tooltip construction
  # We'll add traces one-by-one in plotly directly for full tooltip control
  p <- plotly::plot_ly() %>%
    plotly::layout(
      yaxis = list(
        title = list(text = "<b>Multi-\nConservation</b>",
                     font = list(size = vv_medium, family = "Helvetica")),
        range      = c(-0.05, 1.1),
        tickvals   = c(0, 0.5, 1),
        ticktext   = c("0", "0.5", "1"),
        tickfont   = list(size = vv_small, family = "Helvetica"),
        showgrid   = TRUE,
        gridcolor  = "#f0f0f0",
        zeroline   = TRUE,
        zerolinecolor = "#dddddd"
      ),
      xaxis = list(
        range    = c(0, prot_length),
        showgrid = FALSE
      ),
      hovermode = "x unified",
      margin    = list(l = 55, r = 10, t = 5, b = 5),
      legend    = list(
        orientation = "h",
        x = 0, y = 1.15,
        font = list(size = 8),
        bgcolor = "rgba(255,255,255,0.7)"
      ),
      showlegend = TRUE
    )

  # Helper: build hover text with raw score
  hover_fmt <- function(label, norm_col, raw_col, unit = "") {
    paste0(label, ": %{customdata:.3f}", unit,
           " (norm: %{y:.3f})<extra></extra>")
  }

  add_cons_trace <- function(plt, col_norm, col_raw, name, color) {
    valid <- !is.na(cons_data[[col_norm]])
    if (sum(valid) == 0) return(plt)
    plt %>% plotly::add_trace(
      x          = cons_data$aa_pos[valid],
      y          = cons_data[[col_norm]][valid],
      customdata = cons_data[[col_raw]][valid],
      type       = "scatter",
      mode       = "lines",
      name       = name,
      line       = list(color = color, width = 1.6, shape = "spline", smoothing = 0.5),
      hovertemplate = paste0(
        "<b>", name, "</b><br>",
        "Pos: %{x}<br>",
        "Raw: %{customdata:.3f}<br>",
        "Norm: %{y:.3f}<extra></extra>"
      ),
      connectgaps = TRUE
    )
  }

  p <- add_cons_trace(p, "phylop100", "phylop100_raw", "PhyloP 100V", cons_colors["PhyloP 100V"])
  p <- add_cons_trace(p, "phylop470", "phylop470_raw", "PhyloP 470M", cons_colors["PhyloP 470M"])
  p <- add_cons_trace(p, "phastcons", "phastcons_raw", "PhastCons",   cons_colors["PhastCons"])

  # Variant vlines
  if (!is.null(highlight) && nrow(highlight) > 0 && "prot_pos" %in% colnames(highlight)) {
    for (vpos in highlight$prot_pos) {
      p <- p %>% plotly::add_segments(
        x = vpos, xend = vpos, y = 0, yend = 1.05,
        line = list(color = "rgba(0,0,0,0.35)", width = 0.8, dash = "dot"),
        showlegend = FALSE, hoverinfo = "skip"
      )
    }
  }

  p
}

#' ggplot static version of multi-conservation track (for PDF/PNG download via cowplot)
#' Mirrors plot_multiconservation() visually but returns a ggplot object, not a plotly widget.
plot_multiconservation_static <- function(cons_data, prot_length, highlight = data.frame()) {

  cons_colors <- c(
    "PhyloP 100V" = "#2196F3",
    "PhyloP 470M" = "#9C27B0",
    "PhastCons"   = "#4CAF50"
  )

  if (is.null(cons_data) || nrow(cons_data) == 0) {
    p <- ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5,
                        label = "Conservation scores unavailable",
                        size = 4, color = "#94a3b8", fontface = "italic") +
      labs(y = "Multi-\nConservation") +
      theme_bw(base_size = vv_medium) + theme_vv() +
      theme(axis.title.x = element_blank(), axis.text = element_blank(),
            axis.ticks = element_blank(), panel.grid = element_blank())
    return(p)
  }

  # Reshape to long format for ggplot
  score_cols   <- c("phylop100", "phylop470", "phastcons")
  score_labels <- c("PhyloP 100V", "PhyloP 470M", "PhastCons")

  long_df <- do.call(rbind, lapply(seq_along(score_cols), function(i) {
    col <- score_cols[i]
    if (!col %in% colnames(cons_data)) return(NULL)
    rows <- !is.na(cons_data[[col]])
    if (sum(rows) == 0) return(NULL)
    data.frame(
      aa_pos = cons_data$aa_pos[rows],
      score  = cons_data[[col]][rows],
      metric = score_labels[i],
      stringsAsFactors = FALSE
    )
  }))

  if (is.null(long_df) || nrow(long_df) == 0) {
    p <- ggplot() +
      ggplot2::annotate("text", x = 0.5, y = 0.5,
                        label = "No conservation data available",
                        size = 4, color = "#94a3b8", fontface = "italic") +
      labs(y = "Multi-\nConservation") +
      theme_bw(base_size = vv_medium) + theme_vv() +
      theme(axis.title.x = element_blank(), axis.text = element_blank(),
            axis.ticks = element_blank(), panel.grid = element_blank())
    return(p)
  }

  long_df$metric <- factor(long_df$metric, levels = score_labels)

  p <- ggplot(long_df, aes(x = aa_pos, y = score, color = metric)) +
    geom_line(linewidth = 0.8, na.rm = TRUE) +
    scale_color_manual(values = cons_colors, name = NULL) +
    scale_x_continuous(limits = c(0, prot_length), expand = c(0, 0)) +
    scale_y_continuous(limits = c(-0.05, 1.1),
                       breaks = c(0, 0.5, 1), labels = c("0", "0.5", "1")) +
    labs(y = "Multi-\nConservation") +
    theme_bw(base_size = vv_medium) + theme_vv() +
    theme(
      axis.title.x = element_blank(),
      legend.position = "top",
      legend.key.size = unit(0.4, "cm"),
      legend.text = element_text(size = 7)
    )

  p <- add_variant_vlines(p, highlight, xmax = prot_length)
  p
}


# --- Safe extraction helpers for deeply nested dbNSFP JSON ---
# MyVariant.info returns dbNSFP fields as lists or vectors; pick first non-NA value
safe_extract <- function(obj, ...) {
  val <- tryCatch({
    keys <- list(...)
    result <- obj
    for (k in keys) {
      if (is.null(result)) return(NA)
      result <- result[[k]]
    }
    if (is.null(result)) return(NA)
    if (is.list(result)) result <- unlist(result)
    result <- result[!is.na(result) & result != "." & result != ""]
    if (length(result) == 0) return(NA)
    result[1]
  }, error = function(e) NA)
  val
}

safe_extract_num <- function(obj, ...) {
  val <- safe_extract(obj, ...)
  suppressWarnings(as.numeric(val))
}

# ---------------------------------------------------------------------------
# MANE-aware reads of dbNSFP's per-transcript arrays
# ---------------------------------------------------------------------------
# MyVariant.info IS dbNSFP, and it returns several predictors as per-transcript
# arrays aligned with dbnsfp.ensembl.transcriptid. Verified live for KCNH2:
#   transcriptid ["ENST00000330883","ENST00000262186"]
#   alphamissense.score [0.8652, 0.4761]   sift.score [0.009, 0.0]
# KCNH2's MANE Select is ENST00000262186, the SECOND element, so safe_extract's
# closing result[1] returned another isoform's score. MANE is not the first
# element for GCK, TP53, DDR2, TSHR, KCNH2, BRCA1 or KCNQ1.

# The MANE Select transcript for a gene symbol, from gene_data's mane_ensembl
# column (added by analyses/17_merge_mane_into_rdata.R). The version suffix is
# dropped because dbNSFP and MyVariant both report unversioned ids.
mane_tx_for_gene <- function(gene, gd = NULL) {
  if (length(gene) == 0L) return(NA_character_)
  gene <- as.character(gene)[1]
  if (is.na(gene) || !nzchar(gene)) return(NA_character_)
  if (is.null(gd)) {
    if (!exists("gene_data", inherits = TRUE)) return(NA_character_)
    gd <- get("gene_data", inherits = TRUE)
  }
  if (!"mane_ensembl" %in% colnames(gd)) return(NA_character_)
  i <- match(gene, gd$gene_name)
  if (is.na(i)) return(NA_character_)
  tx <- sub("\\..*$", "", as.character(gd$mane_ensembl[i]))
  if (is.na(tx) || !nzchar(tx)) NA_character_ else tx
}

# Which element of a hit's per-transcript arrays belongs to MANE. NA means "not
# determined", and every caller then falls back to the first scored element,
# which is the pre-change behaviour.
dbnsfp_mane_index <- function(d, gd = NULL) {
  if (is.null(d)) return(NA_integer_)
  tx <- d$ensembl$transcriptid
  if (is.list(tx)) tx <- unlist(tx)
  if (is.null(tx) || length(tx) == 0L) return(NA_integer_)
  tx <- sub("\\..*$", "", as.character(tx))
  gn <- d$genename
  if (is.list(gn)) gn <- unlist(gn)
  gn <- unique(as.character(gn))
  gn <- gn[!is.na(gn) & nzchar(gn)]
  # A variant can sit in overlapping genes, so try each symbol and keep the
  # first whose MANE transcript this hit actually lists.
  for (g in gn) {
    cand <- mane_tx_for_gene(g, gd)
    if (!is.na(cand)) {
      i <- which(tx == cand)
      if (length(i)) return(as.integer(i[1]))
    }
  }
  NA_integer_
}

# safe_extract, reading element idx of a per-transcript array. Falls back to the
# first scored element when idx is NA, past the end (a single-valued column such
# as MetaSVM or CADD), or unscored for that transcript: dbNSFP writes "." where a
# tool could not score an isoform, and dropping to NA would lose evidence the
# row does carry.
safe_extract_tx <- function(obj, idx, ...) {
  keys <- c(...)
  tryCatch({
    result <- obj
    for (k in keys) {
      if (is.null(result)) return(NA)
      result <- result[[k]]
    }
    if (is.null(result)) return(NA)
    if (is.list(result)) result <- unlist(result)
    if (length(result) == 0) return(NA)
    if (!is.na(idx) && idx >= 1L && idx <= length(result)) {
      cand <- result[idx]
      if (!is.na(cand) && cand != "." && cand != "") return(cand)
    }
    result <- result[!is.na(result) & result != "." & result != ""]
    if (length(result) == 0) return(NA)
    result[1]
  }, error = function(e) NA)
}

safe_extract_num_tx <- function(obj, idx, ...) {
  suppressWarnings(as.numeric(safe_extract_tx(obj, idx, ...)))
}


# --- Parse dbNSFP hit into structured list ---
parse_dbnsfp_scores <- function(hit) {
  if (is.null(hit) || identical(hit, NA)) {
    return(list(
      has_data = FALSE,
      pathogenicity = list(), ensemble = list(), conservation = list(), population = list(),
      acmg_tags = character(0)
    ))
  }
  
  d <- hit$dbnsfp
  cv <- hit$clinvar
  # Resolved once per hit: the index of the MANE transcript inside d's
  # per-transcript arrays. NA leaves every read on its previous first-element
  # behaviour, so a gene absent from gene_data is never made worse.
  mane_i <- dbnsfp_mane_index(d)
  
  # ── Pathogenicity Predictors ──
  sift_score <- safe_extract_num_tx(d, mane_i, "sift", "score")
  sift_pred  <- safe_extract_tx(d, mane_i, "sift", "pred")
  
  pp2_hdiv_score <- safe_extract_num_tx(d, mane_i, "polyphen2", "hdiv", "score")
  pp2_hdiv_pred  <- safe_extract_tx(d, mane_i, "polyphen2", "hdiv", "pred")
  pp2_hvar_score <- safe_extract_num_tx(d, mane_i, "polyphen2", "hvar", "score")
  pp2_hvar_pred  <- safe_extract_tx(d, mane_i, "polyphen2", "hvar", "pred")
  
  lrt_score <- safe_extract_num(d, "lrt", "score")
  lrt_pred  <- safe_extract(d, "lrt", "pred")
  
  fathmm_score <- safe_extract_num_tx(d, mane_i, "fathmm", "score")
  fathmm_pred  <- safe_extract_tx(d, mane_i, "fathmm", "pred")
  
  provean_score <- safe_extract_num_tx(d, mane_i, "provean", "score")
  provean_pred  <- safe_extract_tx(d, mane_i, "provean", "pred")
  
  mt_score <- safe_extract_num(d, "mutationtaster", "score")
  mt_pred  <- safe_extract(d, "mutationtaster", "pred")
  
  # ── Ensemble / Meta Scores ──
  revel     <- safe_extract_num_tx(d, mane_i, "revel", "score")
  metasvm   <- safe_extract_num(d, "metasvm", "score")
  metasvm_p <- safe_extract(d, "metasvm", "pred")
  metalr    <- safe_extract_num(d, "metalr", "score")
  metalr_p  <- safe_extract(d, "metalr", "pred")
  metarnn   <- safe_extract_num_tx(d, mane_i, "metarnn", "score")
  metarnn_p <- safe_extract_tx(d, mane_i, "metarnn", "pred")
  cadd_raw  <- safe_extract_num(d, "cadd", "raw_rankscore")
  cadd_phred <- safe_extract_num(d, "cadd", "phred")
  # CADD is often a separate top-level field in MyVariant.info, not under dbnsfp
  if (is.na(cadd_phred) && !is.null(hit$cadd)) {
    cadd_phred <- safe_extract_num(hit$cadd, "phred")
    cadd_raw   <- safe_extract_num(hit$cadd, "rawscore")
  }
  dann      <- safe_extract_num(d, "dann", "score")
  # Both spellings: the local positional mapper in analyses/lib/local_predictors.R
  # names these am_pathogenicity/am_class, MyVariant.info names them score/pred.
  # Reading only the former meant the live path got NA for AlphaMissense on every
  # variant and fell through to the AlphaFold CSV without saying so.
  am_score  <- safe_extract_num_tx(d, mane_i, "alphamissense", "am_pathogenicity")
  if (is.na(am_score)) am_score <- safe_extract_num_tx(d, mane_i, "alphamissense", "score")
  am_class  <- safe_extract_tx(d, mane_i, "alphamissense", "am_class")
  if (is.na(am_class)) am_class <- safe_extract_tx(d, mane_i, "alphamissense", "pred")

  # ── dbscSNV splice site scores (Jian et al. 2014) ──
  # ada_score: AdaBoost classifier; rf_score: Random Forest classifier
  # Threshold > 0.6 = predicted to affect splicing
  # Note: these are meaningful for any variant near a splice site;
  # for deep-exon missense they will typically be low (~0), which is informative.
  dbscsnv_ada <- safe_extract_num(d, "dbscsnv", "ada_score")
  dbscsnv_rf  <- safe_extract_num(d, "dbscsnv", "rf_score")
  
  # ── Conservation ──
  # Actual structure confirmed from debug:
  #   d$phylop$100way_vertebrate$score
  #   d$phastcons$100way_vertebrate$score
  #   d$gerp++$rs (already works)
  all_keys <- names(d)
  
  gerp_rs    <- safe_extract_num(d, "gerp++", "rs")
  gerp_nr    <- safe_extract_num(d, "gerp++", "nr")
  phylop_100 <- safe_extract_num(d, "phylop", "100way_vertebrate", "score")
  phylop_30  <- safe_extract_num(d, "phylop", "470way_mammalian", "score")  # dbNSFP v4 uses 470-way
  if (is.na(phylop_30)) phylop_30 <- safe_extract_num(d, "phylop", "30way_mammalian", "score")
  phastcons  <- safe_extract_num(d, "phastcons", "100way_vertebrate", "score")
  siphy      <- safe_extract_num(d, "siphy_29way", "pi", "a")
  
  # Also extract primate conservation (bonus)
  phylop_pri <- safe_extract_num(d, "phylop", "17way_primate", "score")
  phastcons_pri <- safe_extract_num(d, "phastcons", "17way_primate", "score")
  
  message("[dbNSFP] Conservation: GERP=", gerp_rs, " PhyloP100=", phylop_100, 
          " PhyloP470M=", phylop_30, " PhastCons=", phastcons)
  
  # ── Population Frequencies ──
  # Population frequencies confirmed absent from dbNSFP object (all keys scanned).
  # Ancestry AFs fetched separately via fetch_pop_by_rsid() using the rsid field.
  # Initialise to NA; overwritten after parse_dbnsfp_scores() returns.
  gnomad_af  <- NA_real_
  gnomad_afr <- NA_real_
  gnomad_eur <- NA_real_
  gnomad_eas <- NA_real_
  gnomad_sas <- NA_real_
  # 1000 Genomes and ExAC come straight from the dbNSFP row (columns 213 and 235
  # of 4.9a). gnomAD ancestry frequencies above stay NA here and are filled from
  # the gene-level gnomAD payload by get_gnomad_pop().
  onekg_af   <- safe_extract_num(d, "onekg", "af")
  exac_af    <- safe_extract_num(d, "exac", "af")
  
  # ── ClinVar from MyVariant ──
  cv_sig <- safe_extract(cv, "rcv", "clinical_significance")
  if (is.na(cv_sig)) cv_sig <- safe_extract(cv, "variant", "clinical_significance")
  cv_review <- safe_extract(cv, "rcv", "review_status")
  
  # Build structured output
  pathogenicity <- list(
    SIFT = list(score = sift_score, pred = sift_pred, 
                verdict = classify_pred("sift", sift_score, sift_pred)),
    PolyPhen2_HDIV = list(score = pp2_hdiv_score, pred = pp2_hdiv_pred,
                          verdict = classify_pred("polyphen2", pp2_hdiv_score, pp2_hdiv_pred)),
    PolyPhen2_HVAR = list(score = pp2_hvar_score, pred = pp2_hvar_pred,
                          verdict = classify_pred("polyphen2", pp2_hvar_score, pp2_hvar_pred)),
    LRT = list(score = lrt_score, pred = lrt_pred,
               verdict = classify_pred("lrt", lrt_score, lrt_pred)),
    FATHMM = list(score = fathmm_score, pred = fathmm_pred,
                  verdict = classify_pred("fathmm", fathmm_score, fathmm_pred)),
    PROVEAN = list(score = provean_score, pred = provean_pred,
                   verdict = classify_pred("provean", provean_score, provean_pred)),
    MutationTaster = list(score = mt_score, pred = mt_pred,
                          verdict = classify_pred("mutationtaster", mt_score, mt_pred))
  )
  
  ensemble <- list(
    REVEL = list(score = revel, verdict = classify_pred("revel", revel, NA)),
    MetaSVM = list(score = metasvm, pred = metasvm_p,
                   verdict = classify_pred("metasvm", metasvm, metasvm_p)),
    MetaLR = list(score = metalr, pred = metalr_p,
                  verdict = classify_pred("metalr", metalr, metalr_p)),
    MetaRNN = list(score = metarnn, pred = metarnn_p,
                   verdict = classify_pred("metarnn", metarnn, metarnn_p)),
    CADD = list(score = cadd_phred, raw = cadd_raw,
                verdict = classify_pred("cadd", cadd_phred, NA)),
    DANN = list(score = dann, verdict = classify_pred("dann", dann, NA)),
    AlphaMissense = list(score = am_score, pred = am_class,
                         verdict = classify_pred("alphamissense", am_score, am_class)),
    dbscSNV_ADA = list(score = dbscsnv_ada,
                       verdict = if (!is.na(dbscsnv_ada)) ifelse(dbscsnv_ada > 0.6, "damaging", "benign") else "unknown"),
    dbscSNV_RF  = list(score = dbscsnv_rf,
                       verdict = if (!is.na(dbscsnv_rf))  ifelse(dbscsnv_rf  > 0.6, "damaging", "benign") else "unknown")
  )
  
  conservation <- list(
    GERP_RS = gerp_rs,
    GERP_NR = gerp_nr,
    PhyloP_100V = phylop_100,
    PhyloP_470M = phylop_30,  # dbNSFP v4 uses 470-way mammalian
    PhastCons_100V = phastcons
  )
  
  population <- list(
    gnomAD_AF = gnomad_af,
    gnomAD_AFR = gnomad_afr,
    gnomAD_NFE = gnomad_eur,
    gnomAD_EAS = gnomad_eas,
    gnomAD_SAS = gnomad_sas,
    OneKG_AF = onekg_af,
    ExAC_AF = exac_af
  )
  
  list(
    has_data = TRUE,
    pathogenicity = pathogenicity,
    ensemble = ensemble,
    conservation = conservation,
    population = population,
    clinvar_sig = if (!is.na(cv_sig)) cv_sig else "",
    clinvar_review = if (!is.na(cv_review)) cv_review else ""
  )
}

# --- Classify prediction as damaging/benign/ambiguous ---
classify_pred <- function(tool, score, pred) {
  # Returns: "damaging", "benign", or "ambiguous"
  pred_lower <- tolower(as.character(pred))
  
  result <- tryCatch({
    switch(tool,
      "sift" = {
        if (!is.na(score) && score < 0.05) "damaging" else if (!is.na(score) && score >= 0.05) "benign" else if (grepl("^d", pred_lower)) "damaging" else if (grepl("^t", pred_lower)) "benign" else "ambiguous"
      },
      "polyphen2" = {
        if (!is.na(score) && score > 0.908) "damaging" else if (!is.na(score) && score > 0.446) "ambiguous" else if (!is.na(score)) "benign" else if (grepl("^d|^p", pred_lower)) "damaging" else if (grepl("^b", pred_lower)) "benign" else "ambiguous"
      },
      "lrt" = {
        if (grepl("^d", pred_lower)) "damaging" else if (grepl("^n|^u", pred_lower)) "benign" else "ambiguous"
      },
      "fathmm" = {
        if (grepl("^d", pred_lower)) "damaging" else if (grepl("^t", pred_lower)) "benign" else if (!is.na(score) && score < -1.5) "damaging" else "ambiguous"
      },
      "provean" = {
        if (!is.na(score) && score < -2.5) "damaging" else if (!is.na(score)) "benign" else if (grepl("^d", pred_lower)) "damaging" else "ambiguous"
      },
      "mutationtaster" = {
        if (grepl("^a|^d", pred_lower)) "damaging" else if (grepl("^n|^p", pred_lower)) "benign" else "ambiguous"
      },
      "revel" = {
        if (!is.na(score) && score >= 0.75) "damaging" else if (!is.na(score) && score >= 0.5) "ambiguous" else if (!is.na(score)) "benign" else "ambiguous"
      },
      "metasvm" = {
        if (grepl("^d", pred_lower)) "damaging" else if (grepl("^t", pred_lower)) "benign" else "ambiguous"
      },
      "metalr" = {
        if (grepl("^d", pred_lower)) "damaging" else if (grepl("^t", pred_lower)) "benign" else "ambiguous"
      },
      "metarnn" = {
        if (grepl("^d", pred_lower)) "damaging" else if (grepl("^t", pred_lower)) "benign" else "ambiguous"
      },
      "cadd" = {
        if (!is.na(score) && score >= 30) "damaging" else if (!is.na(score) && score >= 20) "ambiguous" else if (!is.na(score)) "benign" else "ambiguous"
      },
      "dann" = {
        if (!is.na(score) && score >= 0.96) "damaging" else if (!is.na(score) && score >= 0.9) "ambiguous" else if (!is.na(score)) "benign" else "ambiguous"
      },
      "alphamissense" = {
        if (grepl("pathogenic", pred_lower)) "damaging" else if (grepl("benign", pred_lower)) "benign" else if (!is.na(score) && score >= 0.564) "damaging" else if (!is.na(score) && score < 0.34) "benign" else "ambiguous"
      },
      "ambiguous"
    )
  }, error = function(e) "ambiguous")
  
  result
}

# ══════════════════════════════════════════════════════════════════════════════
# ACMG Evidence Tag Computation
# Based on Richards et al. (2015) Standards and Guidelines
# Tags: PS/PM/PP (pathogenic support) and BS/BP (benign support)
# ══════════════════════════════════════════════════════════════════════════════
# NOTE: Full ACMG tag computation (Richards 2015 + Tavtigian 2018 + Pejaver 2022) is done
# inline inside build_variant_table() where CCRS, domain, ClinVar match type, ConSurf,
# UniProt repeats, and all dbNSFP scores are all in scope together.
# Criteria covered: PM1/PM1_strong, PM2, PM4, PM5, PP2, PP3/PP3_moderate/PP3_strong,
#                   PS1, BP3, BP4, BP7, BS1, BS2. PP5 and BP6 were retired by the
#                   ClinGen SVI in 2018 and are neither scored nor emitted.



gnomad_freqplot <- function(gene_name, af_cutoff, highlight = data.frame(), prot_length = NULL) {
  json_parsed <- query_gnomad_api(gene_name)
  gnomad_data <- parse_gnomad_variants(json_parsed)
  prot_length <- if (!is.null(prot_length) && prot_length > 0) prot_length else max(gnomad_data$aa_pos, na.rm = TRUE)
  ymaxlim <- af_cutoff + af_cutoff * 0.1
  message("[gnomAD freqplot] af_cutoff=", signif(af_cutoff,6), 
          " | ymaxlim=", signif(ymaxlim,6),
          " | total variants=", nrow(gnomad_data),
          " | max AF in data=", signif(max(gnomad_data$exome_af, na.rm=TRUE), 6))
  
  gnomad_data <- gnomad_data %>%
    filter(!is.na(exome_af) & exome_af > 0) %>%   # drop zero/NA-AF rows — outside scale
    mutate(
      freq_status = ifelse(exome_af > af_cutoff, "AboveCutoff", "BelowCutoff"),
      plot_freq = ifelse(exome_af > af_cutoff, af_cutoff, exome_af),
      shape = ifelse(freq_status == "AboveCutoff", 17, 16),
      color = case_when(
        freq_status == "AboveCutoff" & exome_ac_hom > 0 ~ "orange",
        freq_status == "AboveCutoff" ~ "#2CA25F",
        exome_ac_hom > 0 ~ "orange",
        TRUE ~ "#66C2A4"
      )
    )
  
  message("[gnomAD freqplot] AboveCutoff (triangles): ", sum(gnomad_data$freq_status == "AboveCutoff"),
          " | BelowCutoff (circles): ", sum(gnomad_data$freq_status == "BelowCutoff"))
  
  p <- ggplot(gnomad_data, aes(x = aa_pos, y = plot_freq)) +
    geom_point(aes(shape = factor(shape), color = color), size = 2, na.rm = TRUE) +
    scale_shape_manual(values = c(`16` = 16, `17` = 17)) +
    scale_color_identity() +
    scale_y_reverse(limits = c(ymaxlim, -0.0000001), expand = c(0, 0)) +
    scale_x_continuous(limits = c(-prot_length * 0.01, prot_length + prot_length * 0.01), expand = c(0,0)) +
    geom_hline(yintercept = af_cutoff, linetype = "dashed", color = "red", linewidth = 0.4, alpha = 0.6) +
    ggplot2::annotate("text", x = prot_length * 0.98, y = af_cutoff, 
             label = paste0("AF cutoff = ", signif(af_cutoff, 3)), 
             hjust = 1, vjust = -0.5, size = 2.5, color = "red") +
    labs(y = "gnomAD\nFreq") +
    theme_bw(base_size = vv_medium) +
    theme_vv() +
    theme(axis.title.x = element_blank())
  
  # Color-coded variant lines: blue if variant AF is below cutoff, red if above or not found
  if (!is.null(highlight) && nrow(highlight) > 0 && "prot_pos" %in% colnames(highlight)) {
    h <- highlight[highlight$prot_pos >= 0 & highlight$prot_pos <= prot_length, , drop = FALSE]
    if (nrow(h) > 0) {
      h$vline_color <- sapply(h$prot_pos, function(pos) {
        matched <- gnomad_data[gnomad_data$aa_pos == pos, , drop = FALSE]
        if (nrow(matched) == 0) {
          message("[gnomAD vline] pos=", pos, " -> NOT FOUND in gnomAD -> RED")
          return("red")
        }
        max_af <- max(matched$exome_af, na.rm = TRUE)
        if (max_af > af_cutoff) {
          message("[gnomAD vline] pos=", pos, " max_af=", signif(max_af,3), " > cutoff=", signif(af_cutoff,3), " -> BLUE (common)")
          return("blue")
        }
        message("[gnomAD vline] pos=", pos, " max_af=", signif(max_af,3), " <= cutoff=", signif(af_cutoff,3), " -> RED (rare)")
        return("red")
      })
      h_red  <- h[h$vline_color == "red",  , drop = FALSE]
      h_blue <- h[h$vline_color == "blue", , drop = FALSE]
      if (nrow(h_red) > 0) {
        p <- p + geom_vline(data = h_red, aes(xintercept = prot_pos),
                            linetype = "dashed", color = "red", linewidth = 0.5, alpha = 0.8)
      }
      if (nrow(h_blue) > 0) {
        p <- p + geom_vline(data = h_blue, aes(xintercept = prot_pos),
                            linetype = "dashed", color = "blue", linewidth = 0.5, alpha = 0.8)
      }
    }
  }
  
  return(p)
}

densityplot <- function(gnomad_data,clinvar_data,prot_length,allele_count,highlight,gene_ptm_data,gene_ccrs_data,user_path_variants) 
{
  kde.adjust<-0.05
  p <- ggplot2::ggplot()
  p <- p + ggplot2::geom_density(data=gnomad_data[gnomad_data$gnomad_allele_count>as.numeric(allele_count),], aes(x=prot_pos),adjust=kde.adjust,fill='blue',alpha = 0.5, color="blue") 
  p <- p + scale_x_continuous(limits = c(-prot_length * 0.01, prot_length + prot_length * 0.01), expand = c(0,0))
  p <- p + ggplot2::labs(y = "Mutation\nDensity") 
  p <- p + ggplot2::labs(x = "") 
  p <- p + theme_vv()
  if(!is.null(clinvar_data) && is.data.frame(clinvar_data) && nrow(clinvar_data) > 2 ){
    p = p + ggplot2::geom_density(aes(x=unique(clinvar_data$prot_pos)),adjust=kde.adjust, fill='red', alpha = 0.5,color="red") 
  }
  if(!is.null(user_path_variants) && is.data.frame(user_path_variants) && nrow(user_path_variants) > 2){
    p = p + ggplot2::geom_density(aes(x=unique(user_path_variants$V1)),adjust=kde.adjust, fill='green', alpha = 0.5,color="green") 
  }
  
  if(nrow(highlight) > 0 ){
    p <- add_variant_vlines(p, highlight, xmax = prot_length)
  }
  return(p)
}

clinvar_ccrsplot <- function(pfam_data,uniprot_data,gene_clinvar_data,gene_ptm_data,gene_ccrs_data,highlight=data.frame(),ps_positions=integer(0))
{
  begin = end = NULL
  L <- pfam_data$sequence$length   # protein length shorthand
  label_x <- L * 0.02              # inside-plot row labels: just right of x=0
  p <- ggplot2::ggplot()
  p <- p + ggplot2::ylim(0, 2.1)
  p <- p + scale_x_continuous(limits = c(0, L + L * 0.01), expand = c(0,0))
  # Row order matches the track labels drawn below: Mis, LOF, PTM, RS, Hot.
  p <- p + ggplot2::labs(y = "ClinVar/PTMs/\nCCRs/Hot")
  p <- p + ggplot2::theme(
    axis.title.y = element_text(size = vv_medium, face = "bold"),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y  = element_blank(),
    axis.title.x = element_blank(),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x  = element_blank(),
    plot.margin = unit(c(0.15, 0.3, 0.15, 0.3), "cm"),
    legend.position="none")
  # Row bands — labels sit BELOW each band (vjust=1 anchors text top at y=band_bottom-gap)
  lbl_sz  <- vv_small * 0.27
  lbl_col <- "#555555"
  p <- p + ggplot2::annotate(geom = "rect", xmin=0, xmax=L, ymin=1.76, ymax=1.90, fill="#C0C0C0", alpha=0.2)
  p <- p + ggplot2::annotate(geom = "text", label = "Mis", x = label_x, y = 1.75, size = lbl_sz, colour = lbl_col, hjust = 0, vjust = 1)
  p <- p + ggplot2::annotate(geom = "rect", xmin=0, xmax=L, ymin=1.36, ymax=1.50, fill="#C0C0C0", alpha=0.2)
  p <- p + ggplot2::annotate(geom = "text", label = "LOF", x = label_x, y = 1.35, size = lbl_sz, colour = lbl_col, hjust = 0, vjust = 1)
  p <- p + ggplot2::annotate(geom = "rect", xmin=0, xmax=L, ymin=0.96, ymax=1.10, fill="#C0C0C0", alpha=0.2)
  p <- p + ggplot2::annotate(geom = "text", label = "PTM", x = label_x, y = 0.95, size = lbl_sz, colour = lbl_col, hjust = 0, vjust = 1)
  p <- p + ggplot2::annotate(geom = "rect", xmin=0, xmax=L, ymin=0.56, ymax=0.70, fill="#C0C0C0", alpha=0.2)
  p <- p + ggplot2::annotate(geom = "text", label = "RS",  x = label_x, y = 0.55, size = lbl_sz, colour = lbl_col, hjust = 0, vjust = 1)
  p <- p + ggplot2::annotate(geom = "rect", xmin=0, xmax=L, ymin=0.16, ymax=0.30, fill="#C0C0C0", alpha=0.2)
  # "Hot", not "PS": this row is the permutation-significant ClinVar hotspot
  # track, and the old label read as the ACMG Strong tier -- a variant scoring
  # PM1_strong through ccrs+mds looked wrong when the row stayed empty.
  p <- p + ggplot2::annotate(geom = "text", label = "Hot", x = label_x, y = 0.15, size = lbl_sz, colour = lbl_col, hjust = 0, vjust = 1)
  # Color scale: ClinVar gold stars + PTM types
  ptm_colors <- c(
    "Phosphorylation"              = "#E69F00",
    "Phosphorylation/Modification" = "#D55E00",
    "Acetylation"                  = "#0072B2",
    "Methylation"                  = "#009E73",
    "Ubiquitination"               = "#CC79A7",
    "SUMOylation"                  = "#56B4E9",
    "Glycosylation"                = "#F0E442",
    "Lipidation"                   = "#999999",
    "Cross-link"                   = "#882255",
    "Disulfide bond"               = "#AA4499",
    "Modified residue"             = "#D55E00"
  )
  clinvar_colors <- c('0' = '#808080', '1' = '#FF8C00', '2' = '#FF00FF', '3' = '#0000FF', '4' = '#00FF00')
  all_colors <- c(clinvar_colors, ptm_colors)
  p <- p + ggplot2::scale_color_manual(values = all_colors, na.value = "#888888")
  
  if(!is.null(gene_clinvar_data) && is.data.frame(gene_clinvar_data) && nrow(gene_clinvar_data) > 0 && "type" %in% colnames(gene_clinvar_data)) {
    if( nrow(gene_clinvar_data[gene_clinvar_data$type=="missense_variant",]) > 0){
      mis_data <- gene_clinvar_data[gene_clinvar_data$type=="missense_variant",]
      mis_data$clinvar_goldstar <- as.character(mis_data$clinvar_goldstar)
      p <- p + ggplot2::geom_segment(data = mis_data,aes(x=prot_pos,xend=prot_pos,y=1.76,yend=1.90,color=clinvar_goldstar),linewidth=0.5) 
    }
    if( nrow(gene_clinvar_data[gene_clinvar_data$type!="missense_variant",]) > 0){
      lof_data <- gene_clinvar_data[gene_clinvar_data$type!="missense_variant",]
      lof_data$clinvar_goldstar <- as.character(lof_data$clinvar_goldstar)
      p <- p + ggplot2::geom_segment(data = lof_data,aes(x=prot_pos,xend=prot_pos,y=1.36,yend=1.50,color=clinvar_goldstar),linewidth=0.5) 
    }
  }
  if(!is.null(gene_ptm_data) && is.data.frame(gene_ptm_data) && nrow(gene_ptm_data) > 0 ){
    gene_ptm_data$final_ptm_group <- as.character(gene_ptm_data$final_ptm_group)
    p <- p + ggplot2::geom_segment(data=gene_ptm_data,aes(x=location,xend=location,y=0.96,yend=1.10,color=final_ptm_group),linewidth=0.5) 
  }
  if(!is.null(gene_ccrs_data) && is.data.frame(gene_ccrs_data) && nrow(gene_ccrs_data) > 0 && "prot_pos" %in% colnames(gene_ccrs_data)){
    p <- p + ggplot2::geom_segment(data=gene_ccrs_data,aes(x=prot_pos,xend=prot_pos,y=0.56,yend=0.70),colour="#ADFF2F",linewidth=0.5) 
  }
  if (length(ps_positions) > 0) {
    p <- p + ggplot2::geom_segment(data=data.frame(pos=ps_positions),aes(x=pos,xend=pos,y=0.16,yend=0.30),colour="#2c7fb8",linewidth=0.5) 
  }
  # Variant dashed lines — spans full y range so all rows are marked
  if (!is.null(highlight) && is.data.frame(highlight) && nrow(highlight) > 0 && "prot_pos" %in% colnames(highlight)) {
    p <- p + ggplot2::geom_vline(data = highlight,
                                  ggplot2::aes(xintercept = prot_pos),
                                  linetype = "dashed", color = "black",
                                  linewidth = 0.45, alpha = 0.7)
  }
  return(p)
}

# ─────────────────────────────────────────────────────────────────────────────
# fetch_consurf_best_res: auto-fetch ConSurf evolutionary conservation scores
# from ConSurf-DB (consurfdb.tau.ac.il) using the best available PDB structure.
# Sorted by crystallographic resolution; first successful download is returned.
# Falls back to NULL if no pre-calculated ConSurf entry exists for any structure.
# ─────────────────────────────────────────────────────────────────────────────
fetch_consurf_best_res <- function(uniprot_id) {
  cached <- cache_get("consurf", uniprot_id)
  if (!is.null(cached)) {
    if (identical(cached, NA)) return(NULL)   # cached miss — don't retry
    message("[ConSurf] Cache hit for ", uniprot_id)
    return(cached)
  }

  # 1. Get PDB cross-references from UniProt
  uniprot_url  <- paste0("https://rest.uniprot.org/uniprotkb/", uniprot_id, ".json")
  uniprot_resp <- tryCatch(httr::GET(uniprot_url, httr::timeout(15)),
                           error = function(e) NULL)
  if (is.null(uniprot_resp) || httr::status_code(uniprot_resp) != 200) {
    message("[ConSurf] UniProt fetch failed for ", uniprot_id)
    return(NULL)
  }

  data        <- jsonlite::fromJSON(httr::content(uniprot_resp, as = "text", encoding = "UTF-8"))
  xrefs       <- data$uniProtKBCrossReferences
  pdb_entries <- xrefs[xrefs$database == "PDB", ]
  if (nrow(pdb_entries) == 0) {
    message("[ConSurf] No PDB structures for ", uniprot_id)
    cache_set("consurf", uniprot_id, NA)
    return(NULL)
  }
  message("[ConSurf] ", nrow(pdb_entries), " PDB structures found for ", uniprot_id)

  # 2. Sort by resolution — vapply guarantees numeric(1) per row
  #    Non-numeric entries (NMR, EM, N/A) get 99.0 so X-ray structures sort first
  resolutions <- vapply(pdb_entries$properties, function(p) {
    val <- p$value[p$key == "Resolution"]
    if (length(val) == 0) return(99.0)
    num <- suppressWarnings(as.numeric(val))
    if (is.na(num)) 99.0 else num
  }, numeric(1))
  pdb_entries <- pdb_entries[order(resolutions), ]

  # 3. Helper: extract the first single-letter chain from "A=1-300" or "A/B=1-300"
  parse_chain <- function(props) {
    raw <- props$value[props$key == "Chains"]
    if (length(raw) == 0 || nchar(raw[1]) == 0) return(NA_character_)
    before_eq <- sub("=.*", "", raw[1])          # strip residue range
    chain      <- strsplit(before_eq, "/")[[1]][1]  # take first of multi-chain
    toupper(trimws(chain))
  }

  # 4. Iterate sorted structures — cap at 3 attempts, stop after 2 consecutive timeouts
  max_attempts      <- 3L
  attempts_made     <- 0L
  consecutive_fails <- 0L
  for (i in seq_len(nrow(pdb_entries))) {
    if (attempts_made >= max_attempts) {
      message("[ConSurf] Reached ", max_attempts, " attempt limit — stopping")
      break
    }
    if (consecutive_fails >= 2L) {
      message("[ConSurf] 2 consecutive timeouts — server unreachable, stopping")
      break
    }

    pdb_id    <- toupper(pdb_entries$id[i])
    props     <- pdb_entries$properties[[i]]
    chain_id  <- parse_chain(props)
    res_val   <- props$value[props$key == "Resolution"]
    res_label <- if (length(res_val) > 0) res_val[1] else "N/A"

    if (is.na(chain_id) || nchar(chain_id) != 1) {
      message("[ConSurf] Skipping ", pdb_id, " — unparseable chain")
      next  # skipped entries don't count toward attempt limit
    }
    attempts_made <- attempts_made + 1L
    message("[ConSurf] Trying ", pdb_id, " chain ", chain_id,
            " (resolution: ", res_label, ", attempt ", attempts_made, "/", max_attempts, ")")

    consurf_url  <- paste0("https://consurfdb.tau.ac.il/DB/", pdb_id, "/",
                           chain_id, "/consurf_summary.txt")
    consurf_resp <- tryCatch(httr::GET(consurf_url, httr::timeout(4)),
                             error = function(e) {
                               message("[ConSurf] Timeout/error: ", e$message); NULL
                             })
    if (is.null(consurf_resp) || httr::status_code(consurf_resp) != 200) {
      consecutive_fails <- consecutive_fails + 1L
      next
    }
    consecutive_fails <- 0L

    raw_text <- httr::content(consurf_resp, as = "text", encoding = "UTF-8")
    lines    <- strsplit(raw_text, "\\n")[[1]]

    # 5. Locate header dynamically — more robust than fixed skip=N
    header_idx <- grep("^\\s*(POS|#POS|# POS)", lines)[1]
    if (is.na(header_idx)) {
      message("[ConSurf] Header not found in ", pdb_id, " — skipping")
      next
    }

    parsed <- tryCatch({
      df_raw <- read.table(
        text         = paste(lines[header_idx:length(lines)], collapse = "\\n"),
        header       = TRUE,
        fill         = TRUE,
        comment.char = "#",
        stringsAsFactors = FALSE
      )
      # Standardise to the columns the rest of VarViz expects
      needed <- c("POS", "SEQ", "SCORE", "COLOR")
      if (!all(needed %in% colnames(df_raw))) stop("Missing expected columns")

      df_raw$POS   <- as.integer(gsub("[^0-9]",    "", trimws(as.character(df_raw$POS))))
      df_raw$SCORE <- as.numeric(gsub("[^0-9.\\-]", "", trimws(as.character(df_raw$SCORE))))
      df_raw$COLOR <- as.numeric(gsub("[^0-9.]",    "", trimws(as.character(df_raw$COLOR))))
      df_raw$SEQ   <- gsub("[^A-Za-z]", "", trimws(as.character(df_raw$SEQ)))
      if ("B.E" %in% colnames(df_raw)) {
        df_raw$BE <- tolower(gsub("[^A-Za-z]", "", trimws(as.character(df_raw$B.E))))
      } else {
        df_raw$BE <- NA_character_
      }
      df_raw <- df_raw[!is.na(df_raw$POS) & !is.na(df_raw$COLOR), ]
      df_raw
    }, error = function(e) {
      message("[ConSurf] Parse error for ", pdb_id, ": ", e$message); NULL
    })

    if (!is.null(parsed) && nrow(parsed) > 0) {
      message("[ConSurf] Success — ", pdb_id, " chain ", chain_id,
              " (", nrow(parsed), " residues, res=", res_label, ")")
      cache_set("consurf", uniprot_id, parsed)
      return(parsed)
    }
  }

  if (consecutive_fails >= 2L) {
    message("[ConSurf] Server unreachable — not caching so retry is possible")
  } else {
    message("[ConSurf] No pre-calculated data found for ", uniprot_id)
    cache_set("consurf", uniprot_id, NA)
  }
  return(NULL)
}


conservplot <- function(consurf_score, prot_length, highlight = data.frame()) {
  
  consurf_colors <- c(
    "9" = "#a02560",
    "8" = "#f07dab",
    "7" = "#fac9de",
    "6" = "#fcedf4",
    "5" = "#ffffff",
    "4" = "#eaffff",
    "3" = "#d7ffff",
    "2" = "#8cffff",
    "1" = "#10c8d1"
  )
  
  # Prepare fill factor
  consurf_score$COLOR <- factor(as.integer(consurf_score$COLOR), levels = 1:9)
  
  # Precompute contour line coordinates (ggplotly-safe)
  consurf_score$x_start <- consurf_score$POS - 0.5
  consurf_score$x_end   <- consurf_score$POS + 0.5
  
  p <- ggplot2::ggplot(consurf_score, aes(x = POS, y = as.integer(as.character(COLOR)), fill = COLOR)) +
    geom_col(width = 1) +
    geom_segment(aes(x = x_start, xend = x_end, y = as.integer(as.character(COLOR)), yend = as.integer(as.character(COLOR))),
                 color = "black", size = 0.4) +
    scale_y_reverse(limits = c(9.5, 0), breaks = 0:9, expand = c(0, 0)) +
    scale_fill_manual(values = consurf_colors, na.value = "#ffff96") +
    scale_x_continuous(
      limits = c(-prot_length * 0.01, prot_length + prot_length * 0.01),
      expand = c(0, 0)
    ) +
    labs(y = "Conservation", x = "Position") +
    theme_minimal(base_size = vv_medium) +
    theme_vv()
  
  p <- add_variant_vlines(p, highlight, xmax = prot_length)
  
  return(p)
}


# ── Lollipop colour decision ────────────────────────────────────────────────
# Extracted from pfamplot() so it can be unit-tested directly
# (analyses/tests/test_lollipop_colors.R). Two modes:
#
#   default   stem = chemical class of the REFERENCE residue,
#             dot  = chemical class of the VARIANT residue, no key.
#             This is the shipped behaviour and every existing figure depends
#             on it, so it must not change.
#   opt-in    the caller attaches mech_color (and optionally mech_label) to the
#             highlight frame, and colours then encode whatever the caller says,
#             with a key. Added so a caller that groups variants by an external
#             attribute, such as an assigned functional mechanism, can show that
#             grouping, which the residue-chemistry palette cannot express.
#
# Returns stem, dot, label (character vectors, one per row of `h`), mech (TRUE
# when mechanism colouring is active) and pal (named label -> colour, NULL on the
# default path).
lollipop_colors <- function(h) {
  aa_col <- c(D="#e04040",E="#e04040",H="#4472c4",K="#4472c4",R="#4472c4",
              S="#2ca02c",T="#2ca02c",N="#2ca02c",Q="#2ca02c",C="#2ca02c",
              F="#e67e22",W="#e67e22",Y="#e67e22",
              A="#8e44ad",V="#8e44ad",I="#8e44ad",L="#8e44ad",M="#8e44ad",G="#8e44ad",
              P="#8B4513")
  bare   <- sub("^p\\.", "", as.character(h$Mutation))
  ref_aa <- toupper(substr(bare, 1, 1))
  var_aa <- toupper(substr(bare, nchar(bare), nchar(bare)))
  stem <- unname(ifelse(ref_aa %in% names(aa_col), aa_col[ref_aa], "#555555"))
  dot  <- unname(ifelse(var_aa %in% names(aa_col), aa_col[var_aa], "#555555"))

  mech <- !is.null(h$mech_color) && !all(is.na(h$mech_color))
  if (!mech) {
    return(list(stem = stem, dot = dot, label = NULL, mech = FALSE, pal = NULL))
  }

  mc <- as.character(h$mech_color)
  # A row with no mechanism assigned keeps its chemical-class dot colour rather
  # than vanishing into NA.
  mc[is.na(mc)] <- dot[is.na(mc)]
  lab <- if (!is.null(h$mech_label)) as.character(h$mech_label) else mc
  lab[is.na(lab)] <- mc[is.na(lab)]
  pal <- tapply(mc, lab, function(x) x[1])
  pal <- stats::setNames(as.character(pal), names(pal))
  list(stem = mc, dot = mc, label = lab, mech = TRUE, pal = pal)
}

pfamplot <- function(pfam_data,uniprot_data,gene_clinvar_data,highlight,label,for_plotly=FALSE,revel_scores=NULL)
{
  begin = end = NULL
  prot_len <- pfam_data$sequence$length

  # ── Layout (tight, matches old working version) ───────────────────────────
  # ylim 0–4.0; backbone y=1.5; domain bar ymin=1.0 ymax=2.0
  # Below bar: topo y=0.50, topo labels y=0.38, PTM y=0.20
  # Above bar: disulfide from 2.0 up; lollipop stems 2.05->2.70; dot 2.70
  # Protein name: caption (theme) — not in data space
  # Labels added via plotly annotations (angle not supported in ggplotly)

  p <- ggplot2::ggplot()
  p <- p + ggplot2::ylim(-0.60, 4.5)
  p <- p + scale_x_continuous(limits = c(-prot_len * 0.01, prot_len + prot_len * 0.01), expand = c(0,0))
  p <- p + ggplot2::labs(
    y = "Uniprot Domains",
    x = "Amino acid number"
  )
  p <- p + ggplot2::annotate("text",
    x = pfam_data$sequence$length / 2, y = -0.50,
    label = paste(pfam_data$uniProtkbId, "-", pfam_data$primaryAccession, "-",
                  pfam_data$proteinDescription$recommendedName$fullName$value,
                  "(", pfam_data$sequence$length, "aa)", sep=" "),
    color = "black", size = 2.4, hjust = 0.5, inherit.aes = FALSE)

  # ── Backbone ─────────────────────────────────────────────────────────────
  p <- p + ggplot2::geom_segment(
    ggplot2::aes(x=0, xend=pfam_data$sequence$length, y=1.5, yend=1.5),
    linewidth=2, color="grey80", inherit.aes=FALSE)

  # ── Domain bars ──────────────────────────────────────────────────────────
  darken_hex <- function(hex) {
    m <- grDevices::col2rgb(hex) / 255
    grDevices::rgb(m[1]*0.65, m[2]*0.65, m[3]*0.65)
  }
  if (length(pfam_data$Domain) > 0) {
    dom_df <- as.data.frame(pfam_data$Domain, stringsAsFactors=FALSE)
    dom_df$border_col <- sapply(dom_df$color, darken_hex)
    p <- p + ggplot2::geom_rect(
      data=dom_df,
      ggplot2::aes(xmin=start, xmax=end, ymin=1.0, ymax=2.0,
                   fill=I(color), colour=I(border_col)),
      linewidth=0.4, inherit.aes=FALSE)
    dom_wide <- dom_df[(dom_df$end - dom_df$start) > prot_len * 0.07, , drop=FALSE]
    if (nrow(dom_wide) > 0) {
      dom_wide$bar_pct <- (dom_wide$end - dom_wide$start) / prot_len * 100
      dom_wide$max_chr <- pmax(4L, as.integer(dom_wide$bar_pct * 0.9))
      dom_wide$lbl     <- mapply(function(d, n) {
        if (nchar(d) <= n) d else paste0(substr(d, 1, n-1), "\u2026")
      }, dom_wide$description, dom_wide$max_chr)
      p <- p + ggplot2::geom_text(
        data=dom_wide,
        ggplot2::aes(x=(start+end)/2, y=1.5, label=lbl),
        size=2.0, fontface="bold", colour="#1e293b", inherit.aes=FALSE)
    }
  }

  # ── Region bars ──────────────────────────────────────────────────────────
  if (length(pfam_data$Region) > 0) {
    reg_df <- as.data.frame(pfam_data$Region, stringsAsFactors=FALSE)
    reg_df$border_col <- sapply(reg_df$color, darken_hex)
    p <- p + ggplot2::geom_rect(
      data=reg_df,
      ggplot2::aes(xmin=start, xmax=end, ymin=1.0, ymax=2.0,
                   fill=I(color), colour=I(border_col)),
      linewidth=0.4, inherit.aes=FALSE)
    reg_wide <- reg_df[(reg_df$end - reg_df$start) > prot_len * 0.07, , drop=FALSE]
    if (nrow(reg_wide) > 0) {
      reg_wide$bar_pct <- (reg_wide$end - reg_wide$start) / prot_len * 100
      reg_wide$max_chr <- pmax(4L, as.integer(reg_wide$bar_pct * 0.9))
      reg_wide$lbl     <- mapply(function(d, n) {
        if (nchar(d) <= n) d else paste0(substr(d, 1, n-1), "\u2026")
      }, reg_wide$description, reg_wide$max_chr)
      p <- p + ggplot2::geom_text(
        data=reg_wide,
        ggplot2::aes(x=(start+end)/2, y=1.5, label=lbl),
        size=2.0, fontface="bold", colour="#1e293b", inherit.aes=FALSE)
    }
  }

  # ── TM helices ───────────────────────────────────────────────────────────
  if ("transmem" %in% uniprot_data$type &&
      nrow(uniprot_data[uniprot_data$type=="transmem",]) > 0) {
    tm_data <- uniprot_data[uniprot_data$type=="transmem", , drop=FALSE]
    p <- p + ggplot2::geom_rect(data=tm_data,
      ggplot2::aes(xmin=start, xmax=end, ymin=1.05, ymax=1.95),
      fill="#e07b39", color="#b8621b", alpha=0.85, linewidth=0.3, inherit.aes=FALSE)
    tm_wide <- tm_data[(tm_data$end - tm_data$start) > prot_len * 0.03, , drop=FALSE]
    if (nrow(tm_wide) > 0) {
      p <- p + ggplot2::geom_text(data=tm_wide,
        ggplot2::aes(x=(start+end)/2, y=1.5,
                     label=ifelse(!is.na(description)&nchar(description)>0, description, "TM")),
        size=1.8, color="white", fontface="bold", inherit.aes=FALSE)
    }
  }

  # ── Signal peptide ────────────────────────────────────────────────────────
  if (nrow(uniprot_data[uniprot_data$type=="signal",]) > 0) {
    p <- p + ggplot2::geom_segment(
      data=uniprot_data[uniprot_data$type=="signal",],
      ggplot2::aes(x=start, xend=end, y=1.5, yend=1.5),
      linewidth=3, color="red", inherit.aes=FALSE)
  }

  # ── Topological domains ───────────────────────────────────────────────────
  if ("topo_dom" %in% uniprot_data$type &&
      nrow(uniprot_data[uniprot_data$type=="topo_dom",]) > 0) {
    td_data <- uniprot_data[uniprot_data$type=="topo_dom", , drop=FALSE]
    td_data$td_color <- sapply(td_data$description, function(d) {
      if (is.na(d)) return("#888888")
      dl <- tolower(d)
      if (grepl("extracellular|exoplasmic", dl)) return("#4a90d9")
      if (grepl("cytoplasmic|intracellular", dl)) return("#50b050")
      if (grepl("lumenal", dl)) return("#9b59b6")
      return("#888888")
    }, USE.NAMES=FALSE)
    p <- p + ggplot2::geom_segment(data=td_data,
      ggplot2::aes(x=start, xend=end, y=0.50, yend=0.50),
      color=td_data$td_color, linewidth=3.5, alpha=0.8, inherit.aes=FALSE)
    td_data$width <- td_data$end - td_data$start
    td_wide <- td_data[td_data$width > prot_len * 0.05, , drop=FALSE]
    if (nrow(td_wide) > 0) {
      p <- p + ggplot2::geom_text(data=td_wide,
        ggplot2::aes(x=(start+end)/2, y=0.35,
                     label=ifelse(!is.na(description), description, "")),
        size=1.6, color="#333333", inherit.aes=FALSE)
    }
  }

  # ── Disulfide bridges (above bar, base=2.0, taller brackets) ────────────
  if (nrow(uniprot_data[uniprot_data$type=="disulfid",]) > 0) {
    values <- uniprot_data[uniprot_data$type=="disulfid" & !is.na(uniprot_data$end),]
    values <- values[order(values$start),]
    values$y_end <- 2.40
    k <- 0
    for (i in seq_len(nrow(values))) {
      if (i %% 4 == 0) k <- 0
      values$y_end[i] <- 2.40 + k
      k <- k + 0.12
    }
    p <- p + ggplot2::geom_segment(data=values,
      ggplot2::aes(x=start, y=2.0, xend=start, yend=y_end),
      color="#3b82f6", linewidth=0.5, inherit.aes=FALSE)
    p <- p + ggplot2::geom_segment(data=values,
      ggplot2::aes(x=end, y=2.0, xend=end, yend=y_end),
      color="#3b82f6", linewidth=0.5, inherit.aes=FALSE)
    p <- p + ggplot2::geom_segment(data=values,
      ggplot2::aes(x=start, y=y_end, xend=end, yend=y_end),
      color="#3b82f6", linewidth=0.5, inherit.aes=FALSE)
  }

  # ── PTM / active sites ────────────────────────────────────────────────────
  if (nrow(uniprot_data[uniprot_data$type=="mod_res",]) > 0) {
    p <- p + ggplot2::geom_segment(
      data=uniprot_data[uniprot_data$type=="mod_res",],
      ggplot2::aes(x=start, xend=start, y=0.25, yend=0.55),
      color="black", linewidth=0.3, inherit.aes=FALSE)
    p <- p + ggplot2::geom_point(
      data=uniprot_data[uniprot_data$type=="mod_res",],
      ggplot2::aes(x=start, y=0.25, fill=mod_res_group),
      shape=23, size=1.6, colour="black", stroke=0.4, inherit.aes=FALSE)
  }
  if (nrow(uniprot_data[uniprot_data$type=="act_site",]) > 0) {
    p <- p + ggplot2::geom_segment(
      data=uniprot_data[uniprot_data$type=="act_site",],
      ggplot2::aes(x=start, xend=start, y=0.25, yend=0.55),
      color="black", linewidth=0.3, inherit.aes=FALSE)
    p <- p + ggplot2::geom_point(
      data=uniprot_data[uniprot_data$type=="act_site",],
      ggplot2::aes(x=start, y=0.25),
      shape=22, size=1.6, fill="pink", colour="black", stroke=0.4, inherit.aes=FALSE)
  }
  # Binding and other curated sites feed PM1 alongside act_site, so they are
  # drawn on the same row rather than left invisible.
  if (nrow(uniprot_data[uniprot_data$type=="binding",]) > 0) {
    p <- p + ggplot2::geom_segment(
      data=uniprot_data[uniprot_data$type=="binding",],
      ggplot2::aes(x=start, xend=start, y=0.25, yend=0.55),
      color="black", linewidth=0.3, inherit.aes=FALSE)
    p <- p + ggplot2::geom_point(
      data=uniprot_data[uniprot_data$type=="binding",],
      ggplot2::aes(x=start, y=0.25),
      shape=24, size=1.6, fill="#38bdf8", colour="black", stroke=0.4, inherit.aes=FALSE)
  }
  if (nrow(uniprot_data[uniprot_data$type=="site",]) > 0) {
    p <- p + ggplot2::geom_point(
      data=uniprot_data[uniprot_data$type=="site",],
      ggplot2::aes(x=start, y=0.25),
      shape=25, size=1.6, fill="#facc15", colour="black", stroke=0.4, inherit.aes=FALSE)
  }
  if (nrow(uniprot_data[uniprot_data$type=="mutagen",]) > 0) {
    p <- p + ggplot2::geom_point(
      data=uniprot_data[uniprot_data$type=="mutagen",],
      ggplot2::aes(x=start, y=0.25),
      shape=10, size=1.6, inherit.aes=FALSE)
  }

  p <- p + ggplot2::theme(
    axis.text.y   = element_blank(),
    axis.ticks.y  = element_blank(),
    axis.line.y   = element_blank(),
    axis.title.y  = element_text(size=vv_medium, face="bold"),
    axis.title.x  = element_text(size=vv_medium, face="bold"),
    axis.text.x   = element_text(size=vv_small),
    plot.margin   = unit(c(0.15, 0.3, 0.15, 0.3), "cm"),
    legend.position = "none")

  # ── Lollipops (ggplot geoms — drawn for BOTH ggplot and plotly paths) ─────
  # Labels are NOT drawn here for plotly path — added via layout(annotations=)
  # so angle=-65 works. For static path, ggplot geom_text handles labels.
  if (nrow(highlight) > 0) {
    prot_len_l <- pfam_data$sequence$length
    h <- highlight[!is.na(highlight$prot_pos) &
                   highlight$prot_pos >= 0 &
                   highlight$prot_pos <= prot_len_l, , drop=FALSE]
    if (nrow(h) > 0) {
      .lc <- lollipop_colors(h)
      # Kept as columns because the static label code below colours each label to
      # match its dot via h_sorted$var_color.
      h$ref_color <- .lc$stem
      h$var_color <- .lc$dot
      # Baked y-coords: stem 2.85->3.60 (clears disulfide ceiling ~2.76)
      h$stem_base <- 1.5
      h$stem_dot  <- 3.60
      if (isTRUE(.lc$mech)) {
        # Mechanism colouring is opt-in and mapped through aes() so ggplot emits a
        # key, which the default path deliberately lacks. Only the colour scale is
        # added; the fill scale already carries mod_res_group for PTM groups, so
        # adding scale_fill_manual here would collide with it.
        h$mech_label <- .lc$label
        p <- p + ggplot2::geom_segment(
          data=h, ggplot2::aes(x=prot_pos, y=stem_base, xend=prot_pos, yend=stem_dot,
                               color=mech_label),
          linewidth=0.5, lineend="round", inherit.aes=FALSE)
        p <- p + ggplot2::geom_point(
          data=h, ggplot2::aes(x=prot_pos, y=stem_dot, color=mech_label),
          fill=.lc$dot, size=2, shape=21, stroke=0.5, inherit.aes=FALSE)
        p <- p + ggplot2::scale_color_manual(values=.lc$pal, name=NULL)
        p <- p + ggplot2::theme(legend.position="bottom")
      } else {
        p <- p + ggplot2::geom_segment(
          data=h, ggplot2::aes(x=prot_pos, y=stem_base, xend=prot_pos, yend=stem_dot),
          color=.lc$stem, linewidth=0.5, lineend="round", inherit.aes=FALSE)
        p <- p + ggplot2::geom_point(
          data=h, ggplot2::aes(x=prot_pos, y=stem_dot),
          color=.lc$dot, fill=.lc$dot, size=2, shape=21, stroke=0.5,
          inherit.aes=FALSE)
      }

      # Static-only labels (plotly path gets them via layout(annotations))
      if (label == "Yes" && !for_plotly) {
        h$ldr_top <- 3.78
        p <- p + ggplot2::geom_segment(
          data=h, ggplot2::aes(x=prot_pos, y=stem_dot, xend=prot_pos, yend=ldr_top),
          color="grey60", linewidth=0.3, inherit.aes=FALSE)
        prot_len_local <- pfam_data$sequence$length
        h_sorted <- h[order(h$prot_pos), , drop=FALSE]
        stagger_levels <- c(3.85, 4.05, 4.22, 4.36, 4.42, 4.46)
        min_gap <- prot_len_local * 0.05
        h_sorted$label_y <- stagger_levels[1]
        h_sorted$stagger_idx <- 1L
        if (nrow(h_sorted) > 1) {
          for (j in 2:nrow(h_sorted)) {
            if (h_sorted$prot_pos[j] - h_sorted$prot_pos[j-1] < min_gap) {
              h_sorted$stagger_idx[j] <- (h_sorted$stagger_idx[j-1] %% length(stagger_levels)) + 1L
            } else {
              h_sorted$stagger_idx[j] <- 1L
            }
            h_sorted$label_y[j] <- stagger_levels[h_sorted$stagger_idx[j]]
          }
        }
        p <- p + ggplot2::geom_text(
          data=h_sorted,
          ggplot2::aes(x=prot_pos, y=label_y, label=Mutation),
          size=2.1, hjust=0, angle=65,
          color=h_sorted$var_color,
          family="Times", fontface="bold", inherit.aes=FALSE)
      }
    }
  }

  return(p)
}







# points -> calibrated posterior P(pathogenic).
# Evidence Strength (OddsPath) is prior-free; prior_p enters exactly ONCE, here at
# the posterior. C = 350^(1/8) = 2.0813 (Tavtigian 2018/2020 very-strong OddsPath = 350).
# Sanity: 0 pts -> posterior == prior; 6 pts -> 0.90 (LP cutpoint); 10 pts -> ~0.99.
# Pass-Blind: the same tag vector scored again with the ClinVar-derived
# criteria withheld (PS1, PM5, and PM1 when it fired from the ClinVar hotspot).
# The difference between the two scores is the part of a call that rests on a
# prior clinical assertion rather than on evidence the engine derived itself.
# pm1_pathway is required: it is what tells strip_clinvar_tags() whether PM1
# came from a circular pathway or from CCRS/UniProt/MDS.
acmg_blind <- function(tags_vec, pm1_pathway = "", am_pp3_precap = "", am_raised_from = NA_integer_, gene = "") {
  # Start from the evidence before the full pass's cap, so this pass applies the
  # Pathogenic-boundary rule to its own classification rather than inheriting a
  # reversion decided against a different one.
  if (nzchar(am_pp3_precap)) {
    tags_vec <- unique(c(tags_vec[!grepl("^PP3", tags_vec)], am_pp3_precap))
  }
  blind_tags <- strip_clinvar_tags(tags_vec, pm1_pathway)
  # A gene-specific PM1 that PS1 displaced in the full pass comes back here, where
  # PS1 is withheld. Otherwise this pass would depend on the ClinVar record.
  .w <- regmatches(pm1_pathway, regexec("^vcep_residue_withheld\\(([^)]+)\\)$", pm1_pathway))[[1]]
  if (length(.w) == 2L && !any(grepl("^PM1", blind_tags))) blind_tags <- c(blind_tags, .w[2])
  blind_tags <- cap_am_pathogenic(blind_tags, am_raised_from)
  blind_tags <- vcep_cap(blind_tags, gene)
  res <- classify_acmg(blind_tags)
  res$tags <- blind_tags
  res$withheld <- setdiff(tags_vec, blind_tags)
  res
}

acmg_posterior <- function(points, prior_p = 0.10, C = 2.0813) {
  if (length(points) != 1 || !is.finite(points)) return(NA_real_)
  prior_odds <- prior_p / (1 - prior_p)
  post_odds  <- prior_odds * C^points     # C^points == combined evidence strength
  post_odds / (1 + post_odds)
}

# Define server logic for slider examples
# ============================================================
# ACMG Classification Engine
# Points-only: Tavtigian 2020 Bayesian point bands over ACMG_TAG_PTS, with
# BA1 stand-alone. (The Richards 2015 rule ladder was removed 2026-09-06.)
# Returns: list(classification, rule, pts)
#   classification: "Pathogenic"|"Likely Pathogenic"|"VUS-High/Mid/Low"|"Likely Benign"|"Benign"
#   rule: "score N pts" or "BA1 (stand-alone)"
#   pts: integer Bayesian score
# ============================================================
# ClinGen SVI ceiling on combined PP1+PP4 locus evidence, in Tavtigian points.
# Biesecker et al. AJHG 2024;111:24-38 (doi:10.1016/j.ajhg.2023.11.009).
PP1_PP4_CAP <- 5

# ── Point weights (Tavtigian 2020) — the ONE table both the scorer and the
# criterion-card grid read. Every tag carries the strength it was ASSIGNED, so
# a reduced-strength tag (PS1_supporting, PM5_supporting, PS3_supporting)
# scores 1, not the 4 or 2 its prefix would suggest. PM2 is Supporting (+1)
# per the ClinGen SVI recommendation of 2020-09-04; PP5 / BP6 were retired by
# SVI in 2018 and no longer score (they are still displayed at 0 pts).
# 2026-11-12 VCEP option 1: per gene, PM1/PP2/PP3 may not exceed the strongest
# strength the gene's Released ClinGen CSpec marks Applicable (snapshot from
# analyses/fetch_cspec_20261112.R). Downgrade only; genes without a Released
# spec keep the generic rules. Rule detail (residue lists, REVEL >= 0.7,
# missense-only exclusions) is not applied here.
VCEP_MAX <- local({
  f <- Sys.getenv("VARVIZ_CSPEC_MAX_TSV", "data/vcep/max_strength.tsv")
  if (!nzchar(f)) stop("VARVIZ_CSPEC_MAX_TSV unset: path to max_strength.tsv from fetch_cspec_20261112.R")
  m <- read.delim(f, colClasses = "character")
  m <- m[m$status == "Released" & m$criterion %in% c("PM1", "PP2", "PP3"), ]
  pts <- c("Stand Alone" = 99, "Very Strong" = 8, "Strong" = 4, "Moderate" = 2, "Supporting" = 1, "Not applicable" = 0)
  m$max_pts <- pts[m$max_strength]
  # a gene in several Released specs (e.g. VWF) takes the most permissive
  a <- aggregate(max_pts ~ gene + criterion, m, max)
  a$spec <- vapply(seq_len(nrow(a)), function(i) paste(unique(paste0(m$spec_id, " v", m$version)[
    m$gene == a$gene[i] & m$criterion == a$criterion[i]]), collapse = "+"), character(1))
  a
})
.curated_env <- new.env()
.curated_load <- function() {
  if (!is.null(.curated_env$r)) return(.curated_env$r)
  f <- Sys.getenv("VARVIZ_CURATED_RULES_TSV", "data/vcep/curated_rules_20261117.tsv")
  if (!nzchar(f)) stop("varviz.curated_vcep is TRUE but VARVIZ_CURATED_RULES_TSV is unset")
  r <- read.delim(f, colClasses = "character", quote = "")
  .curated_env$r <- r[r$rule_type != "other", ]
}
.cur_lvl <- function(strength) {  # "Moderate;Supporting" -> 2 (strongest listed)
  v <- c(Supporting = 1, Moderate = 2, Strong = 4)[trimws(strsplit(strength, ";")[[1]])]
  if (all(is.na(v))) 0 else max(v, na.rm = TRUE)
}
.in_ranges <- function(pos, spec) any(vapply(strsplit(spec, ";")[[1]], function(x) {
  b <- suppressWarnings(as.integer(strsplit(trimws(x), "-")[[1]]))
  if (length(b) == 1) isTRUE(pos == b) else isTRUE(pos >= b[1] && pos <= b[2])
}, logical(1)))
# ponytail: a gene in several Released specs uses the first spec id only
# (RYR1/ACTA1 differ by disease; VWF specs agree). Upgrade: pick by disease.
curated_rules <- function(tags, gene, pos, revel) {
  if (!isTRUE(getOption("varviz.curated_vcep", FALSE))) return(tags)
  R <- .curated_load(); r <- R[R$gene == gene, ]
  if (!nrow(r)) return(tags)
  r <- r[r$spec_id == sort(unique(r$spec_id))[1], ]
  benign_fixed <- any(tags %in% c("BA1", "BS1"))
  na <- r$criterion[r$rule_type == "not_applicable_missense"]
  for (cr in na) tags <- tags[!grepl(paste0("^", cr), tags)]
  pick <- function(rows, hit) { l <- 0; for (k in seq_len(nrow(rows))) if (isTRUE(hit(rows$value[k]))) l <- max(l, .cur_lvl(rows$strength[k])); l }
  pr <- r[r$rule_type == "pm1_residues" & r$criterion == "PM1", ]
  if (nrow(pr) && !"PM1" %in% na && !is.na(pos)) {
    l <- pick(pr, function(v) .in_ranges(pos, v))
    tags <- tags[!grepl("^PM1", tags)]
    if (l > 0 && !benign_fixed) tags <- c(tags, c("1" = "PM1_supporting", "2" = "PM1", "4" = "PM1_strong")[as.character(l)])
  }
  if (!is.na(revel)) {
    rm <- r[r$rule_type == "revel_min" & r$criterion == "PP3", ]
    if (nrow(rm) && !"PP3" %in% na) {
      l <- pick(rm, function(v) revel >= suppressWarnings(as.numeric(v)))
      tags <- tags[!grepl("^PP3", tags)]
      if (l > 0 && !benign_fixed) tags <- c(tags, c("1" = "PP3", "2" = "PP3_moderate", "4" = "PP3_strong")[as.character(l)])
    }
    rx <- r[r$rule_type == "revel_max" & r$criterion == "BP4", ]
    if (nrow(rx) && !"BP4" %in% na) {
      l <- pick(rx, function(v) revel <= suppressWarnings(as.numeric(v)))
      tags <- tags[!grepl("^BP4", tags)]
      if (l > 0 && !any(grepl("^PP3", tags))) tags <- c(tags, c("1" = "BP4", "2" = "BP4_moderate", "4" = "BP4_strong")[as.character(l)])
    }
  }
  unname(tags)
}

vcep_cap <- function(tags, gene) {
  r <- VCEP_MAX[VCEP_MAX$gene == gene, ]
  if (!nrow(r) || !length(tags)) return(tags)
  ladder <- list(PM1 = c(PM1_supporting = 1, PM1 = 2, PM1_strong = 4),
                 PP2 = c(PP2 = 1),
                 PP3 = c(PP3 = 1, PP3_moderate = 2, PP3_moderate_plus = 3, PP3_strong = 4))
  for (k in seq_len(nrow(r))) {
    lad <- ladder[[r$criterion[k]]]; cur <- intersect(tags, names(lad))
    if (!length(cur) || max(lad[cur]) <= r$max_pts[k]) next
    keep <- names(lad)[lad <= r$max_pts[k]]
    new  <- if (length(keep)) keep[length(keep)] else character(0)
    message("[VCEP] ", gene, " ", r$spec[k], ": ", paste(cur, collapse = "+"), " -> ",
            if (length(new)) new else "(not applicable)")
    tags <- c(setdiff(tags, cur), new)
  }
  tags
}

PM1_PP3_CAP <- 4  # Pejaver 2022 Table 4: PM1 + PP3 combined <= Strong

ACMG_TAG_PTS <- c(
  PVS1=8,
  PS1=4, PS1_moderate=2, PS1_supporting=1, PS2=4, PS3=4, PS3_supporting=1, PS4=4,
  PM5_supporting=1, PM5_strong=4,
  PM1_strong=4, PP3_strong=4, PP1_strong=4,
  # 3-point evidence sits between Moderate and Strong. The 2015 guidelines have
  # no such level, but Pejaver 2022 and Bergquist 2025 both report calibrated
  # 3-point intervals because the point-based system is expected to adopt one.
  PP3_moderate_plus=3,
  PM1=2, PM1_supporting=1, PM2=1, PM3=1, PM3_moderate=2, PM3_strong=4, PM4=2, PM5=2, PM6=2, PP3_moderate=2, PP1_moderate=2,
  PP1=1, PP2=1, PP3=1, PP4=1,
  PP5=1,  # only emitted under options(varviz.pp5_self = TRUE)
  BP4_moderate=-2, BP4_strong=-4,  # only under options(varviz.pp3_revel_only = TRUE)
  BA1=-8,
  BS1=-4, BS2=-4, BS3=-4, BS4=-4, BS1_supporting=-1,
  BP1=-1, BP2=-1, BP3=-1, BP4=-1, BP5=-1, BP7=-1
)

# AlphaMissense may raise a PP3 level another tool assigned, but it may not be
# the evidence that carries a variant across the Pathogenic threshold.
#
# Measured on the 1.2.1 engine, the variants that raise promoted into Pathogenic
# under Pass-Blind are depleted of gnomAD singletons rather than enriched (CAPS
# -0.135 against +0.269 for variants already Pathogenic), and the bin ordering
# that held under 1.2.0 broke: Spearman rho between bin rank and CAPS fell from
# 0.955 to 0.847, with Pathogenic scoring below Likely Pathogenic. Sensitivity
# against curated labels rose over the same change, so the raise is kept below
# the top bin and withheld at it.
#
# Only the crossing is undone. A raise that leaves the variant in the same bin,
# or moves it between lower bins, stands.
#
# This is a named function rather than an inline block so the test suite can
# call the shipped code. The first version of this logic lived inline, and its
# test re-expressed the rule instead of invoking it: the test passed while a
# `<<-` that should have been `<-` left the marker NA and the rule dead.
cap_am_pathogenic <- function(tags, raised_from,
                              enabled = isTRUE(getOption("varviz.am_cap_pathogenic", TRUE))) {
  if (!enabled || is.na(raised_from)) return(tags)
  with_raise <- tryCatch(classify_acmg(tags)$classification, error = function(e) NA_character_)
  if (!identical(with_raise, "Pathogenic")) return(tags)
  revert <- unname(c("1" = "PP3", "2" = "PP3_moderate",
                     "3" = "PP3_moderate_plus", "4" = "PP3_strong")[as.character(raised_from)])
  if (is.na(revert)) return(tags)
  without <- unique(c(tags[!grepl("^PP3", tags)], revert))
  # 2026-11-11: the "without the raise" check counts the PP2 point the PM1/PP2
  # rule removed, so that rule cannot make the AM raise look like the crossing.
  cls <- tryCatch(classify_acmg(without, pm1_pp2_excl = FALSE)$classification, error = function(e) NA_character_)
  if (is.na(cls) || identical(cls, "Pathogenic")) return(tags)
  message("[PP3 cap] AlphaMissense raise withheld at the Pathogenic boundary (",
          with_raise, " -> ", cls, ")")
  without
}

classify_acmg <- function(tags_vec, pm1_pp2_excl = TRUE) {
  tag_pts_map <- ACMG_TAG_PTS
  # Sensitivity knob for the PM2 weight, default the ClinGen SVI value of 1
  # (Supporting). options(varviz.pm2_points = 2) restores the Richards 2015
  # Moderate weight so the effect of the SVI change can be measured with every
  # other criterion held constant. Nothing else reads this.
  .pm2 <- suppressWarnings(as.integer(getOption("varviz.pm2_points", 1L)))
  if (!is.na(.pm2)) tag_pts_map[["PM2"]] <- .pm2
  tags <- trimws(tags_vec)
  # 2026-11-11 PM1/PP2 double-count rule: PP2 (gene-level missense constraint)
  # is not scored when PM1/PM1_strong (localized hotspot/domain) already fired.
  # Applied here so each pass decides it on its own tags: Pass-Blind strips a
  # ClinVar-hotspot PM1 first, and PP2 then counts again.
  # 2026-12-05 (1.2.14): PP2 is dropped only when the score with PM1 still
  # reaches the score the same evidence gets without PM1. Where the PM1 + PP3
  # cap has already absorbed PM1 (PP3_strong), dropping PP2 as well left the
  # variant one point BELOW its no-PM1 score, so withholding a ClinVar-hotspot
  # PM1 in Pass-Blind raised the call (656 KCNH2 + 1 CASR, VUS-High -> LP).
  .pm1_tags <- c("PM1", "PM1_strong", "PM1_supporting")
  if (pm1_pp2_excl && "PP2" %in% tags && any(.pm1_tags %in% tags)) {
    .no_pp2 <- setdiff(tags, "PP2")
    if (classify_acmg(.no_pp2, pm1_pp2_excl = FALSE)$pts >=
        classify_acmg(setdiff(tags, .pm1_tags), pm1_pp2_excl = FALSE)$pts) tags <- .no_pp2
  }
  pts  <- sum(tag_pts_map[intersect(tags, names(tag_pts_map))], na.rm = TRUE)

  # ── ClinGen SVI cap on combined locus evidence (Biesecker 2024) ──────────
  # PP1 (co-segregation) and PP4 (phenotype specificity) both implicate the
  # LOCUS rather than the specific variant, so they are not independent
  # evidence and must not be summed without limit: a variant in linkage
  # disequilibrium with the true causative allele would inherit the full
  # co-segregation signal. ClinGen caps their combined contribution at +5.0
  # points (conditional OddsPath 38.9:1) — below the +6.0 needed for Likely
  # Pathogenic, so locus evidence alone can never reach LP without variant-
  # level support (PVS1, PS3, PP3, ...). Only the excess is removed; every
  # other criterion keeps its full weight.
  locus_pts <- sum(tag_pts_map[intersect(tags, c("PP1","PP1_moderate","PP1_strong",
                                                 "PP4"))], na.rm = TRUE)
  if (locus_pts > PP1_PP4_CAP) pts <- pts - (locus_pts - PP1_PP4_CAP)

  # 2026-11-12 PM1 + PP3 combined cap (Pejaver et al. 2022, AJHG 109:2163,
  # Table 4: "limit the combined evidence from PM1 and PP3 to strong" = 4 pts).
  # Domain/hotspot and in-silico scores share signal; only the excess is removed.
  pm1pp3 <- sum(tag_pts_map[intersect(tags, c("PM1","PM1_strong","PM1_supporting"))], na.rm = TRUE) +
            max(c(0, tag_pts_map[intersect(tags, grep("^PP3", names(tag_pts_map), value = TRUE))]), na.rm = TRUE)
  if (pm1pp3 > PM1_PP3_CAP) pts <- pts - (pm1pp3 - PM1_PP3_CAP)

  # ── Classification: Tavtigian 2020 point bands, BA1 stand-alone ──────────
  # Points only. The Richards 2015 rule ladder that used to run first counted
  # tags by prefix (so PS1_supporting + PM2 reached Likely Pathogenic at 3 pts)
  # and matched pathogenic combinations before looking at benign evidence (so
  # PS1 + PS2 + BA1 returned Pathogenic at 0 pts). Summation handles both:
  # assigned strengths are what score, and conflicting evidence cancels.
  #   P >= 10 | LP 6-9 | VUS 0-5 (High 4-5, Mid 2-3, Low 0-1) | LB -1..-6 | B <= -7
  has_ba1 <- "BA1" %in% tags
  classification <- if (has_ba1)   "Benign" else
                    if (pts >= 10) "Pathogenic" else
                    if (pts >= 6)  "Likely Pathogenic" else
                    if (pts <= -7) "Benign" else
                    if (pts <= -1) "Likely Benign" else
                    if (pts >= 4)  "VUS-High" else
                    if (pts >= 2)  "VUS-Mid" else
                                   "VUS-Low"
  rule_str <- if (has_ba1) "BA1 (stand-alone)" else paste0("score ", pts, " pts")

  # Format tag summary string, e.g. "PM1↑ PM2 PP2 PP3"
  tag_summary <- if (length(tags) > 0) {
    paste(sub("_strong$","\u2b06", sub("_moderate$","\u2191", tags)), collapse=" ")
  } else "—"

  # Build per-tag breakdown string: e.g. "PM1_strong(+4) + PM2(+2) + PP2(+1) + PP3(+1)"
  # Separate pathogenic (+) from benign (-) contributions
  path_parts   <- c()
  benign_parts <- c()
  for (t in tags) {
    v <- tag_pts_map[t]
    if (!is.na(v) && v != 0) {
      lbl <- sub("_strong$","⬆", sub("_moderate$","↑", t))
      if (v > 0) path_parts  <- c(path_parts,  paste0(lbl, "(+", v, ")")) else       benign_parts <- c(benign_parts, paste0(lbl, "(", v, ")"))
    }
  }
  breakdown_parts <- c(path_parts, benign_parts)
  # Numeric-only string for compact display: e.g. "+4+2+1+1" or "+4+2-1"
  nums_str <- if (length(breakdown_parts) > 0) {
    nums <- sapply(c(path_parts, benign_parts), function(x) {
      m <- regmatches(x, regexpr("[+-][0-9]+", x)); if (length(m)) m else ""
    })
    paste0("(", paste(nums, collapse=""), ")")
  } else ""

  list(
    classification = classification,
    rule           = rule_str,
    pts            = pts,
    tag_summary    = tag_summary,
    breakdown      = if (length(breakdown_parts)>0) paste(breakdown_parts, collapse=" + ") else "",
    pts_str        = nums_str
  )
}

# Gated PP3 override with per-variant leave-one-out. Given a calib_override()
# list (gene/predictor/min_sens) and one variant row `r`, recomputes the gene-optimal
# threshold+tier for THIS row with the row's own variant dropped from the calibration
# arm, then replaces any PP3 tag with that gene tier — but ONLY when the row's own
# score for ovr$predictor clears the (LOO) threshold. Otherwise tags_vec is returned
# untouched (row keeps its Pejaver PP3 call). Recomputing per row keeps the threshold
# that reclassifies a variant from ever being trained on that same variant.
# ponytail: one gene_calibration_live call per row, but arms are cached per gene, so
# the per-row cost is a cheap pure LOO recompute — not a refetch.
apply_calib_override <- function(tags_vec, ovr, r) {
  if (is.null(ovr)) return(tags_vec)
  score_col <- c(REVEL = "REVEL_Score", AM = "AM_Score", CADD = "CADD_Score")[ovr$predictor]
  if (is.na(score_col) || !score_col %in% names(r)) return(tags_vec)
  score <- suppressWarnings(as.numeric(r[[score_col]]))
  if (is.na(score)) return(tags_vec)
  # Leave-one-out: drop this row's own variant before recomputing the gene-optimal,
  # so the threshold/tier applied to it were not trained on it (circularity guard).
  q_hgvsp <- tryCatch(aa3to1(as.character(r$Variant)), error = function(e) NA_character_)
  cal <- tryCatch(gene_calibration_live(ovr$gene, query_hgvsp = q_hgvsp,
                                        min_sens = ovr$min_sens %||% 0.90),
                  error = function(e) NULL)
  opt <- if (!is.null(cal)) cal$predictors[[ovr$predictor]]$optimal else NULL
  if (is.null(opt) || is.na(opt$threshold) || score < opt$threshold) return(tags_vec)
  lvl <- unname(c(Supporting = "1", Moderate = "2", Strong = "4",
                  `Very strong` = "4")[opt$gene_tier])
  # Compute the replacement level FIRST. When the (LOO) gene-optimal tier is "None"
  # (or any value with no PP3 mapping) there is nothing to put back, so leave the
  # existing Pejaver PP3 tag intact — never strip evidence with no replacement.
  if (is.na(lvl)) return(tags_vec)
  tags_vec <- tags_vec[!grepl("^PP3", tags_vec)]
  c(tags_vec, unname(c("1" = "PP3", "2" = "PP3_moderate",
                       "3" = "PP3_moderate_plus", "4" = "PP3_strong")[lvl]))
}

# ============================================================
# ACMG Clinical Comment Generator
# Produces natural-language variant interpretation text from ACMG tags + data
# ============================================================
# Clean a ClinVar trait: reject transcript/accession IDs, bare gene symbols and
# too-short strings. Top-level because both the narrative comment and the
# ClinVar_Trait column need it -- while it lived inside generate_acmg_comment()
# the column shipped the raw value, and "NM_003042." reached the variant card as
# a condition name.
clean_trait <- function(trait, gene_sym) {
  trait <- as.character(trait)
  if (length(trait) == 0 || is.na(trait) || nchar(trait) == 0) return("")
  if (grepl("^(NM_|NP_|NG_|NC_|NR_|XM_|XP_|ENST|ENSG|ENSP|LRG_|chr)", trait)) return("")
  if (tolower(trimws(trait)) == tolower(as.character(gene_sym))) return("")
  if (nchar(trimws(trait)) < 5) return("")
  trait
}

# "This sequence change replaces alanine, which is neutral and non-polar, with
# threonine, which is neutral and polar, at codon 83 of the ADA protein (p.Ala83Thr)."
# Missense only; returns "" for anything else.
AA_PROPS <- c(A = "alanine|neutral and non-polar",    R = "arginine|basic and polar",
              N = "asparagine|neutral and polar",     D = "aspartic acid|acidic and polar",
              C = "cysteine|neutral and slightly polar", Q = "glutamine|neutral and polar",
              E = "glutamic acid|acidic and polar",   G = "glycine|neutral and non-polar",
              H = "histidine|basic and polar",        I = "isoleucine|neutral and non-polar",
              L = "leucine|neutral and non-polar",    K = "lysine|basic and polar",
              M = "methionine|neutral and non-polar", F = "phenylalanine|neutral and non-polar",
              P = "proline|neutral and non-polar",    S = "serine|neutral and polar",
              T = "threonine|neutral and polar",      W = "tryptophan|neutral and slightly polar",
              Y = "tyrosine|neutral and polar",       V = "valine|neutral and non-polar")
aa_change_sentence <- function(mut, gene) {
  m1 <- aa3to1(mut)
  m <- regmatches(m1, regexec("^p\\.([A-Z])(\\d+)([A-Z])$", m1))[[1]]
  if (length(m) != 4 || m[2] == m[4] || !all(c(m[2], m[4]) %in% names(AA_PROPS))) return("")
  r <- strsplit(AA_PROPS[[m[2]]], "|", fixed = TRUE)[[1]]
  a <- strsplit(AA_PROPS[[m[4]]], "|", fixed = TRUE)[[1]]
  paste0("This sequence change replaces ", r[1], ", which is ", r[2], ", with ", a[1],
         ", which is ", a[2], ", at codon ", m[3], " of the ", gene, " protein (",
         aa1to3(paste0("p.", m[2], m[3], m[4])), ").")
}

generate_acmg_comment <- function(acmg_tags_str, gene, mut, gnomad_af, gnomad_ac,
                                   gnomad_nhomalt,
                                   clinvar_sig, clinvar_name, clinvar_vcv, clinvar_vcv_pos,
                                   clinvar_trait, clinvar_match_type, domain, pp2_applies,
                                   revel_score, am_score, cadd_score, metasvm_v,
                                   phylop_val, phastcons_val, gerp_val, consurf_grade,
                                   variant_pos,
                                   clingen_class = "", clingen_disease = "", clingen_moi = "",
                                   ps3_proxy = FALSE, bs3_proxy = FALSE,
                                   gevir_gene_pct = NA_real_,
                                   uniprot_site = "", ptm_note = "",
                                   clinvar_stars = NA,
                                   pm5_ref_name = "", pm5_ref_vcv = "", pm1_pathway = "") {

  safe1 <- function(x, default = "") {
    if (is.null(x) || length(x) == 0) return(default)
    x <- x[1]; if (is.na(x)) return(default); as.character(x)
  }
  safe_num <- function(x) {
    if (is.null(x) || length(x) == 0) return(NA_real_)
    suppressWarnings(as.numeric(x[1]))
  }

  acmg_tags_str <- safe1(acmg_tags_str)
  uniprot_site  <- safe1(uniprot_site)
  ptm_note      <- safe1(ptm_note)
  gene          <- safe1(gene, "gene")
  mut           <- safe1(mut)
  gnomad_af     <- safe_num(gnomad_af)
  gnomad_nhomalt <- safe_num(gnomad_nhomalt)
  clinvar_name  <- safe1(clinvar_name)
  clinvar_vcv   <- safe1(clinvar_vcv)
  clinvar_vcv_pos <- safe1(clinvar_vcv_pos)
  clinvar_trait <- safe1(clinvar_trait)
  domain        <- safe1(domain)
  revel_score   <- safe_num(revel_score)
  am_score      <- safe_num(am_score)
  cadd_score    <- safe_num(cadd_score)
  metasvm_v     <- safe1(metasvm_v)
  consurf_grade <- safe1(consurf_grade)
  variant_pos   <- safe_num(variant_pos)

  tags <- trimws(strsplit(acmg_tags_str, ",")[[1]])
  tags <- tags[nchar(tags) > 0]
  if (length(tags) == 0) return("")
  sentences <- character(0)
  s <- function(x) sentences <<- c(sentences, x)

  # Amino-acid change, first sentence (missense only).
  .aa <- aa_change_sentence(mut, gene)
  if (nzchar(.aa)) s(.aa)

  # Clean domain: strip UniProt interaction boilerplate, keep short type names
  clean_domain <- function(dom) {
    if (nchar(dom) == 0) return("")
    parts <- trimws(strsplit(dom, ";")[[1]])
    non_structural_pattern <- paste0(
      "Interaction with|Required for|Sufficient for|Involved in|Necessary for|",
      "Binds to|Mediates|Responsible for|Important for|Essential for|",
      "Needed for|Critical for|Associates with|",
      "Disordered|disorder|",
      "Pro residues|Gly residues|Ala residues|Ser residues|compositional|",
      "basic residues|acidic residues|polar residues"
    )
    keep <- parts[
      nchar(parts) < 60 &
      !grepl(non_structural_pattern, parts, ignore.case = TRUE)
    ]
    # If nothing structural remains, return "" — do NOT fall back to interaction text
    if (length(keep) == 0) return("")
    paste(keep, collapse = "; ")
  }
  domain_clean <- clean_domain(domain)

  trait_clean <- clean_trait(clinvar_trait, gene)
  disease_str <- if (nchar(trait_clean) > 0) trait_clean else paste0(gene, "-related disorder")

  vcv_cite <- function(vcv) {
    vcv <- safe1(vcv)
    if (nchar(vcv) == 0) return("")
    ids <- trimws(strsplit(vcv, ",")[[1]])
    ids <- ids[nchar(ids) > 0 & !grepl("^uid:", ids)]
    if (length(ids) == 0) return("")
    paste0("ClinVar ID: ", paste(ids, collapse = ", "))
  }

  fmt_af <- function(af) {
    af <- safe_num(af)
    if (is.na(af)) return(NULL)
    pct <- af * 100
    if (pct == 0)      return("0%")
    # Enough decimal places to show 2–3 significant figures at each scale
    if (pct < 0.0001)  return(paste0(formatC(pct, format = "e", digits = 2), "%"))  # e.g. 2.50e-05%
    if (pct < 0.01)    return(sprintf("%.5f%%", pct))   # e.g. 0.00171%  (covers 1e-06 to 1e-04 AF)
    if (pct < 0.1)     return(sprintf("%.3f%%", pct))   # e.g. 0.040%
    return(sprintf("%.2f%%", pct))                       # e.g. 5.00%
  }

  # Population frequency
  if ("PM2" %in% tags) {
    af_txt <- fmt_af(gnomad_af)
    if (!is.null(af_txt) && af_txt != "0%")
      s(paste0("The variant is observed at an extremely low frequency in the gnomAD v4 dataset (total allele frequency: ", af_txt, ") (PM2).")) else
      s("The variant is absent from the gnomAD v4 population database (PM2).")
  } else if ("BA1" %in% tags) {
    af_txt <- fmt_af(gnomad_af)
    s(paste0("The variant is extremely common in the general population (gnomAD AF: ", if (!is.null(af_txt)) af_txt else ">5%", "), meeting the BA1 threshold for standalone Benign classification (Richards 2015)."))
  } else if ("BS2" %in% tags) {
    af_txt <- fmt_af(gnomad_af)
    nhom   <- safe_num(gnomad_nhomalt)
    if (!is.na(nhom) && nhom > 0)
      s(paste0("The variant has been observed in homozygous state in ", nhom, " unaffected individuals in gnomAD (gnomAD AF: ", if (!is.null(af_txt)) af_txt else "present", "), providing strong evidence against pathogenicity (BS2).")) else
      s(paste0("The variant is common in the general population (gnomAD AF: ", if (!is.null(af_txt)) af_txt else "high", "), suggesting it is likely benign (BS2)."))
  } else if ("BS1" %in% tags) {
    af_txt <- fmt_af(gnomad_af)
    s(paste0("The variant frequency exceeds what is expected for a pathogenic variant (gnomAD AF: ", if (!is.null(af_txt)) af_txt else "elevated", ") (BS1)."))
  }

  # Functional domain. A residue-level UniProt site is more specific than the
  # enclosing domain, so it is named first when present.
  if ("PM1_strong" %in% tags) {
    if (nchar(uniprot_site) > 0)
      s(paste0("The variant alters a UniProt-annotated functional residue (", uniprot_site, ") that is also strongly conserved, supporting PM1 at strong evidence strength.")) else
    if (nchar(domain_clean) > 0)
      s(paste0("The variant is located in a critical and highly conserved functional domain (", domain_clean, "), supporting PM1 at strong evidence strength.")) else
      s("The variant is located in a highly constrained region with strong conservation evidence, supporting PM1 at strong evidence strength.")
  } else if ("PM1" %in% tags) {
    # 1.2.17: a PM1 earned by the ClinVar neighbourhood says so. It used to borrow the
    # domain sentence whenever the residue also sat in an annotated domain.
    if (identical(safe1(pm1_pathway), "clinvar_hotspot"))
      s("The variant lies within a cluster of pathogenic ClinVar variants (three or more within 15 residues) (PM1).") else
    if (nchar(uniprot_site) > 0)
      s(paste0("The variant alters a UniProt-annotated functional residue (", uniprot_site, "), the criterion's canonical example of a critical functional position (PM1).")) else
    if (nchar(domain_clean) > 0)
      s(paste0("The variant is located in a known functional domain (", domain_clean, ") (PM1).")) else
      s("The variant falls within a mutational hotspot or constrained genomic region (PM1).")
  } else if ("PM1_supporting" %in% tags) {
    if (identical(safe1(pm1_pathway), "clinvar_hotspot"))
      s("The variant lies within a cluster of pathogenic ClinVar variants (three or more within 15 residues). The residue has no protein-family alignment against which to assess the substitution, so this evidence is applied at supporting strength (PM1_Supporting).") else
    s("Mutational hotspot or functional domain evidence applies at supporting strength under the ClinGen expert panel specification for this gene (PM1_Supporting).")
  }

  # Missense mechanism
  if ("PP2" %in% tags) {
    gevir_pp2_str <- if (!is.na(gevir_gene_pct) && gevir_gene_pct < 25)
      paste0(" GeVIR percentile = ", round(gevir_gene_pct, 1),
             " indicates the gene is highly intolerant to missense variation in gnomAD.")
      else ""
    if (nchar(clingen_class) > 0 && clingen_class %in% c("Definitive", "Strong", "Moderate")) {
      dis_txt <- if (nchar(clingen_disease) > 0) paste0(" for ", clingen_disease) else ""
      moi_txt <- if (nchar(clingen_moi) > 0 && !grepl("^HP:", clingen_moi))
                   paste0(" (", clingen_moi, ")") else ""
      s(paste0("Missense variants are a common disease-causing mechanism for ", gene,
               dis_txt, moi_txt,
               ", supported by ClinGen Gene-Disease Validity classification: ", clingen_class,
               " (PP2).", gevir_pp2_str))
    } else {
      s(paste0("Missense changes are a common disease-causing mechanism for this gene (PP2).",
               gevir_pp2_str))
    }
  }

  # In silico predictions
  has_pp3 <- isTRUE(any(grepl("^PP3", tags)))
  has_bp4 <- isTRUE("BP4" %in% tags)
  if (has_pp3 || has_bp4) {
    scores <- character(0)
    if (!is.na(revel_score)) scores <- c(scores, paste0("REVEL: ", round(revel_score, 2)))
    if (!is.na(am_score))    scores <- c(scores, paste0("AlphaMissense: ", round(am_score, 3)))
    if (!is.na(cadd_score))  scores <- c(scores, paste0("CADD: ", round(cadd_score, 1)))
    if (nchar(metasvm_v) > 0 && metasvm_v != "NA")
      scores <- c(scores, paste0("MetaSVM: ", metasvm_v))
    score_str <- if (length(scores) > 0) paste0(" (", paste(scores, collapse = "; "), ")") else ""
    strength  <- if ("PP3_strong" %in% tags)   " at strong evidence strength" else if ("PP3_moderate_plus" %in% tags) " at 3-point evidence strength" else if ("PP3_moderate" %in% tags) " at moderate evidence strength" else ""
    pp3_name  <- if ("PP3_strong" %in% tags) " (PP3_Strong)" else if ("PP3_moderate_plus" %in% tags) " (PP3_Moderate_Plus)" else if ("PP3_moderate" %in% tags) " (PP3_Moderate)" else " (PP3_Supporting)"
    if (has_pp3)
      s(paste0("In silico tool predictions suggest damaging effect of the variant on the gene or gene product", strength, score_str, pp3_name, ".")) else
      s(paste0("In silico tool predictions suggest the variant is likely tolerated", score_str, " (BP4)."))
    # Convergence note — AM >= 0.90 + REVEL >= 0.773; informational, no strength change
    if (isTRUE(ps3_proxy))
      s(paste0("Convergent structural (AlphaMissense) and ensemble (REVEL) evidence supports a damaging effect; noted only, no additional evidence strength is applied pending experimental functional data."))
    if (isTRUE(bs3_proxy))
      s(paste0("Convergent benign structural (AlphaMissense < 0.10) and ensemble (REVEL <= 0.29) evidence suggests tolerated effect; consistent with BS3_supporting pending DMS functional data."))
  }

  # Conservation standalone
  cs_gr <- suppressWarnings(as.integer(consurf_grade))
  if (!has_pp3 && length(cs_gr) == 1L && !is.na(cs_gr) && cs_gr >= 8L)
    s(paste0("The affected residue is highly conserved across species (ConSurf grade ", cs_gr, "/9)."))

  # PS1: same AA change
  ps1_tag <- intersect(c("PS1", "PS1_moderate", "PS1_supporting"), tags)[1]
  if (!is.na(ps1_tag)) {
    cite     <- vcv_cite(clinvar_vcv)
    ps1_lbl  <- sub("_(\\w)", "_\\U\\1", ps1_tag, perl = TRUE)
    stars_n  <- suppressWarnings(as.integer(safe1(clinvar_stars)))
    if (identical(safe1(clinvar_match_type), "exact") && nzchar(safe1(clinvar_sig))) {
      # Own ClinVar record (options(varviz.ps1_own_record)).
      det <- paste(c(cite, if (!is.na(stars_n)) paste0(stars_n, "-star review status")), collapse = ", ")
      s(paste0("This variant has been reported in ClinVar as ", tolower(safe1(clinvar_sig)),
               " for ", disease_str, if (nzchar(det)) paste0(" (", det, ")"), " (", ps1_lbl, ")."))
    } else {
      cite_str <- if (nchar(cite) > 0) paste0(" (", cite, ")") else ""
      s(paste0("A different nucleotide change resulting in the same amino acid change has been previously reported to be associated with ",
               disease_str, cite_str, " (", ps1_lbl, ")."))
    }
  }

  # PP5 and BP6 had a sentence each here. Both criteria were retired by the
  # ClinGen SVI in 2018 and are no longer emitted as tags, so neither branch
  # could fire. The ClinVar assertion they described is still shown to the
  # reviewer in the ClinVar column, its review-star count, and the variant card.

  # PM5: different AA at same codon — MUST match variant's own position
  if (any(c("PM5", "PM5_strong", "PM5_supporting") %in% tags)) {
    .pm5_lab <- if ("PM5_strong" %in% tags) "PM5_Strong" else if ("PM5" %in% tags) "PM5" else "PM5_Supporting"
    alt_changes <- character(0)
    # 1.2.16: cite the PM5 reference records. On an exact ClinVar match clinvar_name
    # and clinvar_vcv_pos hold the variant's OWN record, which the sentence used to
    # quote as the "different" change. Without the references (comment rebuilt from
    # the table) an exact match gets the sentence with no citation.
    pm5_ref_name <- safe1(pm5_ref_name); pm5_ref_vcv <- safe1(pm5_ref_vcv)
    .pm5_src <- if (nchar(pm5_ref_name) > 0) pm5_ref_name
                else if (identical(safe1(clinvar_match_type), "exact")) "" else clinvar_name
    .pm5_vcv <- if (nchar(pm5_ref_name) > 0) pm5_ref_vcv
                else if (identical(safe1(clinvar_match_type), "exact")) "" else clinvar_vcv_pos
    if (nchar(.pm5_src) > 0 && !is.na(variant_pos)) {
      matches <- regmatches(.pm5_src,
                            gregexpr("p\\.([A-Z][a-z]{0,2}\\d+[A-Z][a-z]{0,2})", .pm5_src))[[1]]
      # Only keep entries whose numeric position matches this variant's position
      pos_str <- as.character(as.integer(variant_pos))
      matches <- matches[grepl(paste0("[A-Za-z]", pos_str, "[A-Za-z]"), matches)]
      mut_bare    <- sub("^p\\.", "", mut)
      alt_changes <- unique(matches[!grepl(mut_bare, matches, fixed = TRUE)])
    }
    # Use position-filtered VCVs (pre-filtered at data extraction time to match this codon only)
    cite     <- vcv_cite(.pm5_vcv)
    alt_str  <- if (length(alt_changes) > 0) paste0(" (", paste(alt_changes, collapse = ", "), ")") else ""
    cite_str <- if (nchar(cite) > 0) paste0(" (", cite, ")") else ""
    s(paste0("Different missense changes at the same codon", alt_str,
             " have been reported to be associated with ", disease_str, cite_str, " (", .pm5_lab, ")."))
  }

  # PM4
  if ("PM4" %in% tags)
    s("The variant causes a protein length change (in-frame indel or stop-loss), which may disrupt protein function (PM4).")

  # PS2: confirmed de novo
  if ("PS2" %in% tags)
    s("The variant has been confirmed as de novo (maternity and paternity both verified) in an affected individual with no relevant family history (PS2).")

  # PM6: assumed de novo
  if ("PM6" %in% tags)
    s("The variant is assumed to be de novo in an affected individual; parental testing has not been performed to confirm absence in both parents (PM6).")

  # PS3_supporting: variant disrupts an annotated PTM site, or the residue has
  # published mutagenesis showing loss of function
  if ("PS3_supporting" %in% tags) {
    if (grepl("Mutagenesis:", ptm_note, fixed = TRUE))
      s(paste0("Substitution of this residue has been reported to impair protein function in published mutagenesis experiments curated by UniProt (", sub("^.*Mutagenesis: ", "", ptm_note), "), providing supporting functional evidence for pathogenicity (PS3_supporting).")) else
      s("The variant position coincides with a UniProt-annotated post-translational modification site (phosphorylation, ubiquitination, disulfide bond, or equivalent). Disruption of such sites provides supporting functional evidence for pathogenicity (PS3_supporting).")
  }

  # BP1
  if ("BP1" %in% tags) {
    gevir_bp1_str <- if (!is.na(gevir_gene_pct))
      paste0(" GeVIR percentile = ", round(gevir_gene_pct, 1),
             " (>75th percentile), indicating the gene accumulates missense variants freely in the gnomAD population.")
      else ""
    s(paste0("This is a missense variant in a gene where the primary disease mechanism is not missense variation, reducing the prior probability of pathogenicity (BP1).",
             gevir_bp1_str))
  }

  # BP3
  if ("BP3" %in% tags)
    s("The in-frame indel is located in a repetitive region with no known functional importance (BP3).")

  # BP7
  if ("BP7" %in% tags)
    s("The variant is synonymous and is not predicted to impact splicing (BP7).")

  # Classification — use shared classify_acmg() engine
  acmg_result    <- classify_acmg(tags)
  classification <- tolower(acmg_result$classification)
  rule_str       <- acmg_result$rule
  pts            <- acmg_result$pts

  s(paste0("Therefore, this variant is classified as ",
           classification,
           " (rule: ", rule_str, "; score: ", pts, " pts)",
           " according to the recommendation of the ACMG/AMP guideline."))

  paste(sentences, collapse = " ")
}
# ============================================================
# Build Variant Intersection Table
# ============================================================
# Permutation-based ClinVar hotspot (spatial clustering, gnomAD-null)
# ============================================================
# Replaces the fixed +/-15 density heuristic for the clinvar_hotspot PM1 pathway.
# Per residue, tests whether local ClinVar P/LP density (+/-15) exceeds what is
# expected when the same number of variants are drawn from the observed gnomAD
# rare-variant positional background (AF < af_cutoff = Max AF). This controls for
# mutability/coverage and stops the fixed window saturating in densely-curated
# genes (fires ~100% -> only true peaks). Significant = Bonferroni p < 0.05/L.
#
# Cached per (gene, af_cutoff, L). Deterministic (fixed seed; global RNG restored).
# Returns a logical vector length L (TRUE = significant hotspot) or NULL when data
# are insufficient, in which case the caller falls back to the +/-15 count rule.
# Signal stays ClinVar-derived -> pathway remains "clinvar_hotspot", stripped in
# Pass-Blind exactly as before.
CLINVAR_HOTSPOT_W    <- 15L
# Half-width of the hotspot window in residues. options(varviz.pm1_nbhd_window) for a
# sensitivity run; 15 when unset.
pm1_nbhd_w <- function() as.integer(getOption("varviz.pm1_nbhd_window", CLINVAR_HOTSPOT_W))
CLINVAR_HOTSPOT_B    <- 1000L
CLINVAR_HOTSPOT_SEED <- 42L
CLINVAR_HOTSPOT_FDR  <- 0.05   # Benjamini-Hochberg q-value cutoff for a significant hotspot

clinvar_hotspot_profile <- function(gene_name, clinvar_data, gnomad_data, L, af_cutoff) {
  L <- suppressWarnings(as.integer(L))
  if (is.na(L) || L < 1) return(NULL)
  af_cut <- if (!is.null(af_cutoff) && !is.na(af_cutoff) && af_cutoff > 0) af_cutoff else 1e-4
  W <- pm1_nbhd_w()
  key <- paste0(gene_name, "@", signif(af_cut, 4), "@L", L, if (W != CLINVAR_HOTSPOT_W) paste0("@w", W) else "")
  cached <- cache_get("clinvar_hotspot", key)
  if (!is.null(cached)) return(cached)

  if (is.null(clinvar_data) || !is.data.frame(clinvar_data) || nrow(clinvar_data) == 0 ||
      !"prot_pos" %in% colnames(clinvar_data) ||
      !"ClinicalSignificance" %in% colnames(clinvar_data)) return(NULL)
  sc <- clinvar_data$ClinicalSignificance
  is_plp <- grepl("pathogenic", sc, ignore.case = TRUE) &
            !grepl("conflicting|uncertain|benign", sc, ignore.case = TRUE)
  cv_pos <- clinvar_data$prot_pos[is_plp & !is.na(clinvar_data$prot_pos)]
  cv_pos <- cv_pos[cv_pos >= 1 & cv_pos <= L]
  n <- length(cv_pos)

  if (is.null(gnomad_data) || !is.data.frame(gnomad_data) || nrow(gnomad_data) == 0 ||
      !"prot_pos" %in% colnames(gnomad_data) ||
      !"gnomad_allele_freq" %in% colnames(gnomad_data)) return(NULL)
  bg <- gnomad_data$prot_pos[!is.na(gnomad_data$prot_pos) &
                             !is.na(gnomad_data$gnomad_allele_freq) &
                             gnomad_data$gnomad_allele_freq < af_cut]
  bg <- bg[bg >= 1 & bg <= L]
  if (n < 3 || length(bg) < 10) return(NULL)   # insufficient -> caller falls back to +/-15 count

  ldens <- function(pts) {
    h  <- tabulate(pmin(pmax(round(pts), 1L), L), nbins = L)
    cs <- c(0, cumsum(h))
    lo <- pmax(1L, (1:L) - W); hi <- pmin(L, (1:L) + W)
    cs[hi + 1L] - cs[lo]
  }
  obs <- ldens(cv_pos)
  old_seed <- if (exists(".Random.seed", envir = .GlobalEnv)) get(".Random.seed", envir = .GlobalEnv) else NULL
  set.seed(CLINVAR_HOTSPOT_SEED)
  ge <- integer(L)
  for (b in seq_len(CLINVAR_HOTSPOT_B)) ge <- ge + (ldens(sample(bg, n, replace = TRUE)) >= obs)
  if (!is.null(old_seed)) assign(".Random.seed", old_seed, envir = .GlobalEnv) else rm(".Random.seed", envir = .GlobalEnv)
  pval <- ge / CLINVAR_HOTSPOT_B
  # Benjamini-Hochberg FDR (q < 0.05) over positions with local ClinVar density
  # (obs > 0). Bonferroni (0.05/L) was too strict for long proteins — it nearly
  # eliminated the pathway; BH controls the false-discovery rate while retaining
  # true peaks.
  profile <- logical(L)
  tested <- which(obs > 0)
  if (length(tested) > 0) {
    pv <- pval[tested]; m <- length(pv)
    o  <- order(pv)
    below <- pv[o] <= (seq_len(m) / m) * CLINVAR_HOTSPOT_FDR
    kmax  <- if (any(below)) max(which(below)) else 0L
    if (kmax > 0L) profile[tested] <- pval[tested] <= pv[o][kmax]
  }
  cache_set("clinvar_hotspot", key, profile)
  profile
}

# For each user-input variant, look up data from all tracks
# ============================================================
# Plain-language name for each PM1 pathway, used in the criterion-card tooltip
# so the badge can say how the strength was reached rather than only that it was.
pm1_base_label <- function(pathway) {
  switch(pathway,
    "uniprot_site"     = "UniProt residue-level functional site",
    "uniprot_domain"   = "inside a curated UniProt domain",
    "ccrs"             = "constrained coding region (CCRS)",
    "clinvar_hotspot"  = "ClinVar pathogenic hotspot",
    "mds"              = "Missense Disfavor Score",
    "mds_unavailable"  = "no Pfam alignment for this residue",
    if (nzchar(pathway)) pathway else "gene-level evidence")
}

# "NM_000277.2(PAH):c.1A>G (p.Met1Val)" or "NM_000277.2:c.1A>G" ->
# c("NM_000277", "c.1A>G"); c(NA, NA) when no transcript-anchored c. change.
# The variant's own ClinVar record(s), reduced to one ACMG tier. "" when absent,
# conflicting, non-ACMG (risk factor, drug response...), or when the own records
# disagree on side (pathogenic vs benign).
clinvar_tier <- function(sig) {
  s <- tolower(trimws(sig))
  if (s == "pathogenic") "Pathogenic" else
  if (s %in% c("likely pathogenic", "pathogenic/likely pathogenic")) "Likely Pathogenic" else
  if (s == "benign") "Benign" else
  if (s %in% c("likely benign", "benign/likely benign")) "Likely Benign" else ""
}
own_clinvar <- function(cv, idx) {
  z <- list(tier = "", stars = NA_integer_, vcv = "")
  if (is.null(cv) || !length(idx)) return(z)
  sig <- as.character(cv$ClinicalSignificance[idx])
  if (any(grepl("conflict", sig, ignore.case = TRUE))) return(z)
  t  <- vapply(sig, clinvar_tier, character(1), USE.NAMES = FALSE)
  st <- suppressWarnings(as.integer(cv$clinvar_goldstar[idx]))
  ok <- nzchar(t) & !is.na(st)
  if (!any(ok) || length(unique(t[ok] %in% c("Pathogenic", "Likely Pathogenic"))) > 1) return(z)
  k <- which(ok)[which.max(st[ok])]
  list(tier = t[k], stars = st[k], vcv = if ("vcv_id" %in% names(cv)) as.character(cv$vcv_id[idx][k]) else "")
}
# Established classification for a result row, or NULL (options varviz.clinvar_established,
# varviz.clinvar_established_min_stars, default 2).
clinvar_established <- function(r) {
  if (!isTRUE(getOption("varviz.clinvar_established", FALSE))) return(NULL)
  g  <- function(c) if (c %in% names(r)) as.character(r[[c]])[1] else ""
  st <- suppressWarnings(as.integer(g("ClinVar_Own_Stars")))
  if (!nzchar(g("ClinVar_Own_Class")) || is.na(st) ||
      st < getOption("varviz.clinvar_established_min_stars", 2L)) return(NULL)
  list(classification = g("ClinVar_Own_Class"), stars = st, vcv = g("ClinVar_Own_VCV"))
}
tier3 <- function(x) ifelse(grepl("Pathogenic", x), "P/LP", ifelse(grepl("Benign", x), "B/LB", "VUS"))
# Closing comment paragraph for a row with an established ClinVar call: the
# established call, then whether the reported call is upgraded / downgraded from
# the computed one. Returns character(0) when there is no established call.
established_note <- function(r, computed_cls, computed_pts = NA) {
  est <- clinvar_established(r)
  if (is.null(est)) return(character(0))
  rk <- c("Benign" = 1, "Likely Benign" = 2, "VUS-Low" = 3, "VUS-Mid" = 4, "VUS" = 4,
          "Uncertain Significance" = 4, "VUS-High" = 5, "Likely Pathogenic" = 6, "Pathogenic" = 7)
  a <- paste0("Established classification: ClinVar reports this variant as ", est$classification,
              " with a ", est$stars, "-star review status",
              if (nzchar(est$vcv)) paste0(" (", est$vcv, ")"), ".")
  ce <- rk[est$classification]; cc <- rk[as.character(computed_cls)]
  if (is.na(ce) || is.na(cc)) return(a)
  from <- paste0(if (!is.na(computed_pts)) paste0(computed_pts, " pts "), "on the evidence above")
  b <- if (ce > cc) paste0("The reported classification is therefore upgraded from ", computed_cls,
                           " (", from, ") to ", est$classification, ".")
       else if (ce < cc) paste0("The reported classification is therefore downgraded from ", computed_cls,
                                " (", from, ") to ", est$classification, ".")
       else "This matches the classification computed from the evidence above."
  c(a, b)
}

.split_hgvs_c <- function(x) {
  m <- regmatches(x, regexec("(N[MR]_[0-9]+)(\\.[0-9]+)?(\\([^)]*\\))?:(c\\.[^ ]+)", x))[[1]]
  if (length(m) < 5) c(NA_character_, NA_character_) else c(m[2], m[5])
}

# ── VCEP PM1/PM5 scope (options varviz.vcep_scope; VARVIZ_SCOPE_RULES_TSV) ──
# Genes listed get PM1 only at the VCEP residues (Moderate) and PM5 only from
# different missense at the residue that ClinVar holds as Pathogenic at >= min_stars
# (3 = expert panel): 1 distinct change -> PM5, >= 2 -> PM5_strong.
# PM1 also from a hotspot_counts table (cancerhotspots.org): same amino-acid change
# with >= 10 somatic occurrences -> PM1, 2-9 -> PM1_supporting; strongest PM1 route wins.
# ponytail: LP references (VCEP PM5_Supporting needs PS2/PS4/PP1 on the reference)
# are not modelled; add if reference-level clinical evidence is ingested.
.scope_env <- new.env()
.scope_hotspots <- function(rel) {   # path relative to VARVIZ_SCOPE_RULES_TSV
  f <- file.path(dirname(Sys.getenv("VARVIZ_SCOPE_RULES_TSV", "data/vcep/scope_rules_20261128.tsv")), rel)
  if (is.null(.scope_env$h[[f]])) .scope_env$h[[f]] <- read.delim(f, colClasses = c("character", "integer", "character", "character", "integer"))
  .scope_env$h[[f]]
}
.scope_grantham <- function(rel) {   # named vector "LV" -> 32; path relative to the rules TSV
  f <- file.path(dirname(Sys.getenv("VARVIZ_SCOPE_RULES_TSV", "data/vcep/scope_rules_20261128.tsv")), rel)
  if (is.null(.scope_env$g[[f]])) {
    d <- read.delim(f, colClasses = c("character", "character", "numeric"))
    .scope_env$g[[f]] <- setNames(d$distance, paste0(d$aa1, d$aa2))
  }
  .scope_env$g[[f]]
}
# PM5 Grantham gate. TRUE for each ClinVar reference name ("... (p.Leu111Gln)") that is
# no more different from wild type than the variant evaluated:
# Grantham(variant) >= Grantham(reference). A pair with no distance is FALSE.
# Highest ClinVar review-star count among PM5 references that are themselves P/LP
# (not conflicting, uncertain or benign). NA when there is none. Replaces parsing the
# pasted star string, which read mixed levels ("2, 1") as NA and fell to Supporting.
pm5_max_star <- function(sig, stars) {
  ok <- grepl("pathogenic", sig, ignore.case = TRUE) &
        !grepl("conflicting|uncertain|benign", sig, ignore.case = TRUE)
  st <- suppressWarnings(as.integer(stars[ok]))
  if (length(st) && any(!is.na(st))) max(st, na.rm = TRUE) else NA_integer_
}
# The records the PM5 sentence cites: the highest-star P/LP rows of the PM5 pool,
# which are the ones that set its strength. Never the variant's own record.
pm5_refs <- function(cv, pool) {
  none <- list(name = "", vcv = "")
  if (!length(pool)) return(none)
  mx <- pm5_max_star(cv$ClinicalSignificance[pool], cv$clinvar_goldstar[pool])
  if (is.na(mx)) return(none)
  ok <- grepl("pathogenic", cv$ClinicalSignificance[pool], ignore.case = TRUE) &
        !grepl("conflicting|uncertain|benign", cv$ClinicalSignificance[pool], ignore.case = TRUE) &
        suppressWarnings(as.integer(cv$clinvar_goldstar[pool])) %in% mx
  i <- pool[ok]
  list(name = paste(unique(cv$name[i]), collapse = "; "),
       vcv  = if ("vcv_id" %in% colnames(cv)) paste(unique(cv$vcv_id[i]), collapse = ", ") else "")
}
# ── Per-panel PM5 reference rule (1.2.20; VARVIZ_PM5_RULES_TSV) ──
# One row per gene whose ClinGen panel specification states how PM5 treats the reference.
#   lp_reference  none        only a Pathogenic reference counts
#                 supporting  a Likely Pathogenic reference gives PM5_supporting at most
#                 moderate    Likely Pathogenic counts as Pathogenic does
#   pm5_missense  no          the panel does not define PM5 for missense variants
# Genes without a row keep the default (Likely Pathogenic counts). Genes with a
# min_stars scope rule (TP53, GCK) are handled by vcep_scope() and carry no row here.
# An empty VARVIZ_PM5_RULES_TSV switches the table off.
pm5_panel_rule <- function(gene) {
  if (is.null(.scope_env$pm5)) {
    f <- Sys.getenv("VARVIZ_PM5_RULES_TSV", "data/vcep/pm5_rules_20261210.tsv")
    .scope_env$pm5 <- if (nzchar(f)) read.delim(f, colClasses = "character", quote = "")
                      else data.frame(gene = character(0), stringsAsFactors = FALSE)
  }
  r <- .scope_env$pm5[.scope_env$pm5$gene == gene, , drop = FALSE]
  if (nrow(r)) r[1, ] else NULL
}
# PM5 tag for the reference rows (ClinVar significance and stars) under a panel rule.
# NA = no PM5. "Pathogenic/Likely pathogenic" counts as Pathogenic. Stars still set
# Moderate against Supporting, from the references that count.
pm5_tag <- function(sig, stars, rule, min_star = 2L) {
  if (identical(rule$pm5_missense, "no")) return(NA_character_)
  ok <- grepl("pathogenic", sig, ignore.case = TRUE) &
        !grepl("conflicting|uncertain|benign", sig, ignore.case = TRUE)
  use <- if (identical(rule$lp_reference, "moderate")) ok else ok & grepl("^Pathogenic", sig)
  if (any(use)) {
    st <- suppressWarnings(as.integer(stars[use]))
    return(if (any(!is.na(st) & st >= min_star)) "PM5" else "PM5_supporting")
  }
  if (identical(rule$lp_reference, "supporting") && any(ok)) return("PM5_supporting")
  NA_character_
}
pm5_grantham_keep <- function(mut, ref_names) {
  if (!length(ref_names)) return(logical(0))
  g <- .scope_grantham("grantham_1974.tsv")
  a1 <- .p_to_1(mut); wt <- substr(a1, 1, 1)
  alt <- function(x) sub("^[A-Z][0-9]+", "", x)
  q <- g[paste0(wt, alt(a1))]
  d <- g[paste0(wt, alt(.p_to_1(sub(".*\\((p\\.[^)]+)\\).*", "\\1", ref_names))))]
  unname(!is.na(q) & !is.na(d) & q >= d)
}
# allow_pm1: the PM1 rule may be evaluated (no BA1/BS1). allow_path adds "and PS1 did
# not fire". When only PS1 stands in the way, PM1 is left out of the tags but its
# strength is recorded in the pathway string, so acmg_blind() can restore it: a pass
# that withholds PS1 must not also lose the evidence PS1 displaced (1.2.18).
vcep_scope <- function(tags, gene, pos, cv, pool, allow_path = TRUE, mut = "", allow_pm1 = allow_path) {
  if (is.null(.scope_env$r)) {
    f <- Sys.getenv("VARVIZ_SCOPE_RULES_TSV", "data/vcep/scope_rules_20261128.tsv")
    if (!nzchar(f)) stop("varviz.vcep_scope is TRUE but VARVIZ_SCOPE_RULES_TSV is unset")
    .scope_env$r <- read.delim(f, colClasses = "character", quote = "")
  }
  r <- .scope_env$r[.scope_env$r$gene == gene, , drop = FALSE]
  out <- list(tags = tags, pm1_pathway = NULL, pm1_deriv = NULL)
  if (!nrow(r)) return(out)
  pr <- r[r$criterion == "PM1" & r$rule %in% c("residues", "hotspot_counts"), , drop = FALSE]
  if (nrow(pr)) {
    tags <- tags[!grepl("^PM1", tags)]
    lvl <- 0; why <- ""
    if (allow_pm1 && !is.na(pos)) for (k in seq_len(nrow(pr))) {
      if (pr$rule[k] == "residues" && pos %in% as.integer(strsplit(pr$value[k], ";")[[1]]) && lvl < 2) {
        lvl <- 2; why <- paste0(gene, " VCEP PM1 residue ", pos)
      }
      if (pr$rule[k] == "hotspot_counts") {
        h <- .scope_hotspots(pr$value[k])
        alt <- sub("^[A-Z][0-9]+", "", .p_to_1(mut))
        n <- h$count[h$gene == gene & h$pos == pos & h$alt == alt]
        n <- if (length(n)) max(n) else 0
        l <- if (n >= 10) 2 else if (n >= 2) 1 else 0
        if (l > lvl) { lvl <- l; why <- paste0("cancerhotspots.org ", .p_to_1(mut), " x", n) }
      }
    }
    if (lvl > 0 && allow_path) {
      tags <- c(tags, if (lvl == 2) "PM1" else "PM1_supporting")
      out$pm1_pathway <- "vcep_residue"; out$pm1_deriv <- paste0(why, " = ", lvl, " points")
    } else if (lvl > 0) {
      out$pm1_pathway <- paste0("vcep_residue_withheld(", if (lvl == 2) "PM1" else "PM1_supporting", ")")
      out$pm1_deriv <- ""
    } else { out$pm1_pathway <- ""; out$pm1_deriv <- "" }
  }
  mr <- r[r$criterion == "PM5" & r$rule == "min_stars", , drop = FALSE]
  if (nrow(mr)) {
    tags <- tags[!grepl("^PM5", tags)]
    if (allow_path && length(pool) && !is.null(cv)) {
      st  <- suppressWarnings(as.integer(cv$clinvar_goldstar[pool]))
      sig <- as.character(cv$ClinicalSignificance[pool])
      hi  <- !is.na(st) & st >= as.integer(mr$value[1]) &
             !grepl("conflicting|uncertain|benign", sig, ignore.case = TRUE)
      ok  <- hi & grepl("^Pathogenic", sig)
      refs <- unique(sub(".*\\((p\\.[^)]+)\\).*", "\\1", cv$name[pool][ok]))
      # 2026-12-06 (1.2.15): rule "grantham". A reference counts only when the variant
      # evaluated is at least as different from wild type as the reference is
      # (Grantham(variant) >= Grantham(reference)); a pair with no distance does not count.
      gr <- r[r$criterion == "PM5" & r$rule == "grantham", , drop = FALSE]
      if (nrow(gr) && length(refs)) {
        g <- .scope_grantham(gr$value[1])
        a1 <- .p_to_1(mut); wt <- substr(a1, 1, 1)
        alt <- function(x) sub("^[A-Z][0-9]+", "", x)
        q <- g[paste0(wt, alt(a1))]
        d <- g[paste0(wt, alt(.p_to_1(refs)))]
        refs <- refs[!is.na(q) & !is.na(d) & q >= d]
      }
      n_p <- length(refs)
      # 2026-12-06 (1.2.15): rule "grantham_downgrade" (GCK). Two Pathogenic changes at
      # the residue -> PM5_strong. One: PM5 when Grantham(variant) >= Grantham(reference),
      # else PM5_supporting. No Pathogenic but a Likely Pathogenic change -> PM5_supporting.
      dg <- r[r$criterion == "PM5" & r$rule == "grantham_downgrade", , drop = FALSE]
      if (nrow(dg)) {
        if (n_p >= 2) tags <- c(tags, "PM5_strong") else if (n_p == 1) {
          g <- .scope_grantham(dg$value[1])
          a1 <- .p_to_1(mut); wt <- substr(a1, 1, 1)
          alt <- function(x) sub("^[A-Z][0-9]+", "", x)
          q <- g[paste0(wt, alt(a1))]; d <- g[paste0(wt, alt(.p_to_1(refs)))]
          tags <- c(tags, if (!is.na(q) && !is.na(d) && q >= d) "PM5" else "PM5_supporting")
        } else if (any(hi & grepl("^Likely pathogenic", sig, ignore.case = TRUE)))
          tags <- c(tags, "PM5_supporting")
      } else if (n_p >= 2) tags <- c(tags, "PM5_strong") else if (n_p == 1) tags <- c(tags, "PM5")
    }
  }
  out$tags <- tags
  out
}

# ── Frequency fix helpers (options varviz.freq_fix / varviz.freq_exceptions) ──
.freq_env <- new.env()
freq_metrics <- function(gd, i) {
  z <- list(af = 0, af_src = "absent", ac = 0, has_grp = FALSE, faf2000 = 0)
  if (is.null(gd) || is.na(i)) return(z)
  num <- function(col) if (col %in% colnames(gd)) suppressWarnings(as.numeric(gd[[col]][i])) else NA_real_
  # Pooled exome+genome AF (AC sum / AN sum) when both datasets cover the site;
  # otherwise the one that does. Falls back to the legacy exome-else-genome AF.
  ex_an <- num("ex_an"); ge_an <- num("ge_an")
  has_ex <- !is.na(ex_an) && ex_an > 0; has_ge <- !is.na(ge_an) && ge_an > 0
  z$af_src <- if (has_ex && has_ge) "pooled" else if (has_ex) "exome" else if (has_ge) "genome" else "legacy"
  z$af <- switch(z$af_src,
    pooled = (num("ex_ac") + num("ge_ac")) / (ex_an + ge_an),
    exome  = num("ex_ac") / ex_an,
    genome = num("ge_ac") / ge_an,
    legacy = max(num("gnomad_allele_freq"), 0, na.rm = TRUE))
  z$ac <- if (!is.na(num("both_ac"))) num("both_ac") else max(num("gnomad_allele_count"), 0, na.rm = TRUE)
  g <- c("afr","amr","eas","nfe","sas")
  z$grp_ac <- sapply(g, function(x) num(paste0("jac_", x)))
  z$grp_an <- sapply(g, function(x) num(paste0("jan_", x)))
  z$has_grp <- any(!is.na(z$grp_an) & z$grp_an >= 2000)
  z$faf2000 <- freq_grpmax(z, "grpmax_faf", 2000, 2)
  z
}
# FAF95: lower one-sided 95% Poisson bound on AC, over AN (gnomAD filtering AF).
freq_grpmax <- function(z, metric, min_an, min_ac) {
  ok <- !is.na(z$grp_an) & !is.na(z$grp_ac) & z$grp_an >= max(min_an, 1) & z$grp_ac >= max(min_ac, 1)
  if (!any(ok)) return(0)
  ac <- z$grp_ac[ok]; an <- z$grp_an[ok]
  max(if (metric == "grpmax_faf") qgamma(0.05, shape = ac) / an else ac / an)
}
freq_rules_for <- function(gene) {
  if (is.null(.freq_env$r)) {
    f <- Sys.getenv("VARVIZ_FREQ_RULES_TSV", "data/vcep/freq_rules_20261210.tsv")
    .freq_env$r <- if (nzchar(f)) read.delim(f, colClasses = "character", quote = "") else data.frame(gene = character())
  }
  r <- .freq_env$r[.freq_env$r$gene == gene, , drop = FALSE]
  if (nrow(r)) r else NULL
}
freq_rule_hit <- function(r, crit, z) {
  r <- r[r$criterion == crit, , drop = FALSE]
  if (!nrow(r)) return(FALSE)
  all(vapply(seq_len(nrow(r)), function(k) {
    m <- r$metric[k]; v <- as.numeric(r$value[k])
    x <- switch(m, af = z$af, ac = z$ac,
                grpmax_af = , grpmax_faf = freq_grpmax(z, m, as.numeric(r$min_an[k]), as.numeric(r$min_ac[k])),
                stop("unknown freq metric: ", m))
    switch(r$op[k], lt = x < v, le = x <= v, gt = x > v, ge = x >= v, stop("unknown op: ", r$op[k]))
  }, logical(1)))
}
.p_to_1 <- function(p) {
  aa <- c(Ala="A",Arg="R",Asn="N",Asp="D",Cys="C",Gln="Q",Glu="E",Gly="G",His="H",Ile="I",
          Leu="L",Lys="K",Met="M",Phe="F",Pro="P",Ser="S",Thr="T",Trp="W",Tyr="Y",Val="V",Ter="*")
  p <- sub("^p\\.", "", trimws(as.character(p)))
  for (k in names(aa)) p <- gsub(k, aa[[k]], p, fixed = TRUE)
  p
}
freq_exception_blocks <- function(gene, mut, hgvs_c) {
  if (is.null(.freq_env$x)) {
    f <- Sys.getenv("VARVIZ_FREQ_EXCEPTIONS_TSV", "data/vcep/frequency_exceptions_merged.tsv")
    if (!nzchar(f)) stop("varviz.freq_exceptions is TRUE but VARVIZ_FREQ_EXCEPTIONS_TSV is unset")
    x <- read.delim(f, colClasses = "character", quote = "")
    x$p1 <- ifelse(nzchar(x$protein), .p_to_1(x$protein), "")
    x$c  <- sub("^.*:", "", x$hgvs_published)
    .freq_env$x <- x
  }
  x <- .freq_env$x[.freq_env$x$gene == gene, , drop = FALSE]
  if (!nrow(x)) return(character(0))
  vc <- if (length(hgvs_c) == 1 && !is.na(hgvs_c)) sub("^.*:", "", hgvs_c) else ""
  hit <- (nzchar(x$p1) & x$p1 == .p_to_1(mut)) | (nzchar(vc) & x$c == vc)
  unique(trimws(unlist(strsplit(x$blocks[hit], ";"))))
}

build_variant_table <- function(highlight_df, af_data, mean_data, afs_data, gnomad_data,
                                 clinvar_data, pfam_data, uniprot_data, ccrs_data,
                                 af_cutoff = NULL, ac_cutoff = NULL,
                                 clinvar_missense = NULL, consurf_data = NULL,
                                 denovo_status = "not_denovo",
                                 inh_param = "monoallelic",
                                 segregation = "none",
                                 # ── Analysis session parameters ──────────────────
                                 cutoff_method = "calc_af",
                                 prevalence_1_in_n = 2000,
                                 allelic_het = 0.5,
                                 genetic_het = 1.0,
                                 penetrance = 1.0,
                                 pop_size = 1614320,   # alleles: gnomAD v4 max AN, exomes 1,461,894 + genomes 152,426
                                 conf_interval = 0.95,
                                 clingen_disease_param = "",
                                 clingen_moi_param = "",
                                 consurf_file_name = "") {
  if (is.null(highlight_df) || nrow(highlight_df) == 0) return(NULL)
  # Every caller routes through here, so this is the one place the skip is certain.
  .nm <- non_missense_class(highlight_df$Mutation)
  .syn <- !is.na(.nm)
  if (any(.syn)) {
    message("[VariantTable] skipped ", sum(.syn), " non-missense variant(s), not scored (",
            paste(names(table(.nm)), table(.nm), collapse = ", "), "): ",
            paste(utils::head(highlight_df$Mutation[.syn], 10), collapse = ", "),
            if (sum(.syn) > 10) " ..." else "")
    highlight_df <- highlight_df[!.syn, , drop = FALSE]
    if (nrow(highlight_df) == 0) return(NULL)
  }
  
  # Pre-compute density curves for gnomAD (blue) and ClinVar missense (red)
  # so we can look up values at each variant position
  kde_adjust <- 0.05
  prot_length <- 0
  gnomad_density_fn <- NULL
  clinvar_density_fn <- NULL
  
  # gnomAD density (blue): variants above AC cutoff
  if (!is.null(gnomad_data) && nrow(gnomad_data) > 0) {
    prot_length <- max(gnomad_data$prot_pos, na.rm = TRUE)
    if (!is.null(ac_cutoff)) {
      .ac_col <- if (isTRUE(getOption("varviz.freq_fix", FALSE)) && "both_ac" %in% names(gnomad_data))
                   gnomad_data$both_ac else gnomad_data$gnomad_allele_count   # pooled AC matches the pooled-AN cutoff
      gd_above <- gnomad_data$prot_pos[.ac_col > as.numeric(ac_cutoff)]
    } else {
      gd_above <- gnomad_data$prot_pos
    }
    gd_above <- gd_above[!is.na(gd_above)]
    if (length(gd_above) > 2) {
      gnomad_density_fn <- tryCatch(
        density(gd_above, adjust = kde_adjust, from = 0, to = prot_length),
        error = function(e) NULL
      )
    }
  }
  
  # ClinVar missense density (red)
  if (!is.null(clinvar_missense) && nrow(clinvar_missense) > 0) {
    cv_pos <- unique(clinvar_missense$prot_pos[!is.na(clinvar_missense$prot_pos)])
    if (length(cv_pos) > 2 && prot_length > 0) {
      clinvar_density_fn <- tryCatch(
        density(cv_pos, adjust = kde_adjust, from = 0, to = prot_length),
        error = function(e) NULL
      )
    }
  }
  
  # Helper: lookup density value at a position from a density object
  density_at_pos <- function(dens, pos) {
    if (is.null(dens)) return(NA_real_)
    idx <- which.min(abs(dens$x - pos))
    if (length(idx) > 0) return(dens$y[idx[1]])
    NA_real_
  }
  
  # Gene name for API calls — derived once at gene level from highlight_df
  gene_name_for_api <- if ("gene" %in% colnames(highlight_df) && nrow(highlight_df) > 0)
                         as.character(highlight_df$gene[1]) else ""

  # UniProt entry name for the MDS (PM1 Path 4) lookup — the key the PSSM map
  # uses for this protein's Pfam human row. pfam_data is the UniProt JSON, which
  # carries it as uniProtkbId; "" when unavailable, in which case Path 4 skips.
  mds_entry_name <- tryCatch({
    v <- pfam_data$uniProtkbId
    if (is.null(v) || length(v) == 0) "" else as.character(v)[1]
  }, error = function(e) "")

  # PP2: Gene-level flag — missense is a common disease mechanism if ≥3 P/LP in ClinVar
  # Computed once per gene, applied to all variants
  pp2_applies <- FALSE
  if (!is.null(clinvar_data) && nrow(clinvar_data) > 0 && "ClinicalSignificance" %in% colnames(clinvar_data)) {
    n_path_lp <- sum(grepl("pathogenic", clinvar_data$ClinicalSignificance, ignore.case = TRUE) &
                     !grepl("conflicting|uncertain|benign", clinvar_data$ClinicalSignificance, ignore.case = TRUE),
                     na.rm = TRUE)
    pp2_applies <- n_path_lp >= 3
    message("[PP2] Gene has ", n_path_lp, " P/LP ClinVar variants — PP2 applies: ", pp2_applies)
  }

  # ClinGen Gene-Disease Validity — fetched once per gene (cached)
  # Used to: (1) strengthen PP2 if ClinGen Definitive/Strong even when ClinVar count < 3
  #          (2) provide authoritative disease name + MOI in ACMG comment
  clingen_validity <- tryCatch(
    fetch_clingen_validity(gene_name_for_api),
    error = function(e) list(classification = NA_character_, moi = "", disease = "", source = "ClinGen LDH")
  )
  clingen_class <- if (!is.null(clingen_validity$classification) &&
                        !is.na(clingen_validity$classification))
                     clingen_validity$classification else ""

  # If ClinGen says Definitive or Strong, PP2 applies regardless of ClinVar count
  if (clingen_class %in% c("Definitive", "Strong") && !pp2_applies) {
    pp2_applies <- TRUE
    message("[PP2] ClinGen validity (", clingen_class, ") -> PP2 enabled for ", gene_name_for_api)
  }

  # GeVIR gene-level percentiles — looked up once per gene from pre-merged gene_data
  # Low GeVIR_pct = missense intolerant (strengthens PP2)
  # High GeVIR_pct = missense tolerant  (supports BP1 for missense variants)
  gevir_row <- gene_data[gene_data$gene_name == gene_name_for_api, , drop = FALSE]
  gevir_pct <- if (nrow(gevir_row) > 0 && !is.na(gevir_row$GeVIR_pct[1])) gevir_row$GeVIR_pct[1] else NA_real_
  message("[GeVIR] ", gene_name_for_api, " — GeVIR_pct=", if (!is.na(gevir_pct)) round(gevir_pct,1) else "NA")

  # 2026-11-11 PP2 constraint gate (ClinGen SVI): the mechanism evidence above
  # (ClinVar >=3 P/LP or ClinGen Definitive/Strong) is necessary but no longer
  # sufficient. PP2 also requires gnomAD missense Z > 3.09, or GeVIR_pct < 10
  # when Z is unavailable. Z is read from a local TSV (gene, mis_z) given by
  # VARVIZ_MISZ_TSV. The old GeVIR<25 stand-alone trigger is removed.
  .misz_tbl <- tryCatch(read.delim(Sys.getenv("VARVIZ_MISZ_TSV", "data/vcep/gnomad_v4_misz.tsv"), stringsAsFactors = FALSE),
                        error = function(e) NULL)
  mis_z <- if (!is.null(.misz_tbl)) suppressWarnings(as.numeric(
             .misz_tbl$mis_z[match(gene_name_for_api, .misz_tbl$gene)])) else NA_real_
  constraint_ok <- if (!is.na(mis_z)) mis_z > 3.09 else (!is.na(gevir_pct) && gevir_pct < 10)
  message("[PP2] constraint gate ", gene_name_for_api, ": mis_z=", round(mis_z, 2),
          " GeVIR_pct=", round(gevir_pct, 1), " mechanism=", pp2_applies,
          " -> PP2 ", pp2_applies && constraint_ok)
  pp2_applies <- pp2_applies && constraint_ok

  # BP1 gene-level flag — fires for missense variants in genes tolerant to missense
  # GeVIR_pct > 75 means the gene accumulates missense variants freely in gnomAD,
  # consistent with missense not being the primary disease mechanism
  # Suppressed if ClinGen validity is Definitive/Strong (contradicts BP1 for missense genes)
  bp1_gene_applies <- !is.na(gevir_pct) &&
                      gevir_pct > 75 &&
                      !clingen_class %in% c("Definitive", "Strong")
  message("[BP1] GeVIR_pct=", if (!is.na(gevir_pct)) round(gevir_pct, 1) else "NA",
          " -> BP1 gene flag: ", bp1_gene_applies)

  rows <- lapply(seq_len(nrow(highlight_df)), function(i) {
    mut <- as.character(highlight_df$Mutation[i])
    pos <- highlight_df$prot_pos[i]
    if (is.na(pos)) return(NULL)
    # Position on the UniProt canonical isoform, for the layers numbered on it
    # (AlphaFold, the AlphaMissense CSV, UniProt features, CCRS, MDS). Equal to
    # pos unless a MANE map is loaded and covers this gene; -1 where the MANE
    # residue has no counterpart in the canonical isoform, so nothing matches.
    cpos <- canonical_pos(highlight_df$gene[1], pos, mut)
    
    # --- pLDDT ---
    plddt_val <- NA_real_
    plddt_cat <- ""
    if (!is.null(af_data) && nrow(af_data) > 0) {
      idx <- which(af_data$residueNumber == cpos)
      if (length(idx) > 0) {
        plddt_val <- af_data$confidenceScore[idx[1]]
        plddt_cat <- as.character(af_data$confidenceCategory[idx[1]])
      }
    }
    
    # --- AF Mean Pathogenicity (position-level mean across all substitutions) ---
    af_mean_path <- NA_real_
    af_path_cat <- ""
    if (!is.null(mean_data) && nrow(mean_data) > 0) {
      idx <- which(mean_data$Position == cpos)
      if (length(idx) > 0) {
        af_mean_path <- round(mean_data$mean_pathogenicity[idx[1]], 3)
        af_path_cat <- as.character(mean_data$category[idx[1]])
      }
    }

    # --- AlphaMissense exact variant score from AlphaFold substitution CSV ---
    # CSV protein_variant column is 1-letter bare: e.g. "P72R"
    # mut is HGVSp 3-letter: "p.Pro72Arg" — convert with aa3to1() then strip "p."
    am_exact_score <- NA_real_
    am_exact_class <- NA_character_
    if (!is.null(afs_data) && is.data.frame(afs_data) && nrow(afs_data) > 0 &&
        all(c("protein_variant", "am_pathogenicity") %in% colnames(afs_data))) {
      mut_1l <- tryCatch(sub("^p\\.", "", aa3to1(mut)), error = function(e) "")
      if (cpos != pos) mut_1l <- sub("[0-9]+", cpos, mut_1l)   # canonical-numbered CSV
      if (nchar(mut_1l) > 0) {
        am_idx <- which(afs_data$protein_variant == mut_1l)
        if (length(am_idx) > 0) {
          # Unrounded. Rounding to three decimals here moved any value within half
          # a thousandth of a cut-point up to it, so a score below a tier scored as
          # meeting it: KCNQ1 p.L342F at 0.9899 rounded to 0.990 and took the
          # >= 0.990 PP3_strong rung. The error only ever promoted. Display rounds
          # at the AM_Score export instead.
          am_exact_score <- as.numeric(afs_data$am_pathogenicity[am_idx[1]])
          am_exact_class <- if (!is.na(am_exact_score)) {
            if      (am_exact_score >= 0.564) "pathogenic" else if (am_exact_score >= 0.340) "ambiguous" else                              "benign"
          } else NA_character_
        }
      }
    }
    
    # --- gnomAD: exact ref+alt match first, position fallback, absent = AF 0 ---
    gnomad_af      <- NA_real_
    gnomad_ac      <- NA_integer_
    gnomad_nhomalt <- NA_integer_   # homozygote count — used for BS2
    gnomad_match_type <- "absent"   # "exact", "position", or "absent"
    gnomad_best <- NA_integer_      # matched gnomad_data row (freq_fix metrics)
    if (!is.null(gnomad_data) && nrow(gnomad_data) > 0) {
      # Parse ref and alt from user variant string (3-letter or 1-letter)
      mut_bare <- sub("^p\\.", "", as.character(mut))
      m3 <- regmatches(mut_bare,
                       regexec("^([A-Za-z]{3})([0-9]+)([A-Za-z]{3}|Ter|\\*)", mut_bare))[[1]]
      m1 <- regmatches(mut_bare,
                       regexec("^([A-Z])([0-9]+)([A-Z\\*])", mut_bare))[[1]]
      three_to_one_lk <- c(Ala="A",Arg="R",Asn="N",Asp="D",Cys="C",
                           Gln="Q",Glu="E",Gly="G",His="H",Ile="I",
                           Leu="L",Lys="K",Met="M",Phe="F",Pro="P",
                           Ser="S",Thr="T",Trp="W",Tyr="Y",Val="V",
                           Ter="*",Sec="U")
      if (length(m3) == 4) {
        user_ref <- three_to_one_lk[m3[2]]; if (is.na(user_ref)) user_ref <- m3[2]
        user_alt <- if (m3[4] %in% c("Ter","*")) "*" else three_to_one_lk[m3[4]]
        if (is.na(user_alt)) user_alt <- m3[4]
      } else if (length(m1) == 4) {
        user_ref <- m1[2]; user_alt <- m1[4]
      } else {
        user_ref <- NA_character_; user_alt <- NA_character_
      }

      # Step 1: exact match — same position AND same ref AND same alt
      idx_pos <- which(gnomad_data$prot_pos == pos)
      idx_exact <- integer(0)
      if (length(idx_pos) > 0 &&
          !is.na(user_ref) && !is.na(user_alt) &&
          "aa_ref" %in% colnames(gnomad_data) &&
          "aa_alt" %in% colnames(gnomad_data)) {
        idx_exact <- idx_pos[
          !is.na(gnomad_data$aa_ref[idx_pos]) &
          !is.na(gnomad_data$aa_alt[idx_pos]) &
          gnomad_data$aa_ref[idx_pos] == user_ref &
          gnomad_data$aa_alt[idx_pos] == user_alt
        ]
      }

      if (length(idx_exact) > 0) {
        # Exact match found — use it
        best <- idx_exact[which.max(gnomad_data$gnomad_allele_freq[idx_exact])]
        gnomad_af         <- signif(gnomad_data$gnomad_allele_freq[best], 4)
        gnomad_ac         <- gnomad_data$gnomad_allele_count[best]
        gnomad_match_type <- "exact"
        gnomad_best <- best
        if ("exome_ac_hom" %in% colnames(gnomad_data))
          gnomad_nhomalt <- as.integer(gnomad_data$exome_ac_hom[best])
        message("[gnomAD] Exact match for ", mut, " at pos ", pos,
                ": AF=", gnomad_af, " AC=", gnomad_ac)

      } else if (length(idx_pos) > 0 && (is.na(user_ref) || is.na(user_alt) ||
                 !("aa_ref" %in% colnames(gnomad_data)))) {
        # No ref/alt info available — fall back to max-AF at position
        best <- idx_pos[which.max(gnomad_data$gnomad_allele_freq[idx_pos])]
        gnomad_af         <- signif(gnomad_data$gnomad_allele_freq[best], 4)
        gnomad_ac         <- gnomad_data$gnomad_allele_count[best]
        gnomad_match_type <- "position"
        gnomad_best <- best
        if ("exome_ac_hom" %in% colnames(gnomad_data))
          gnomad_nhomalt <- as.integer(gnomad_data$exome_ac_hom[best])
        message("[gnomAD] Position-only match for ", mut, " at pos ", pos,
                ": AF=", gnomad_af, " AC=", gnomad_ac)

      } else {
        # No match at this position — variant is absent from gnomAD
        gnomad_af         <- 0
        gnomad_ac         <- 0L
        gnomad_nhomalt    <- 0L
        gnomad_match_type <- "absent"
        message("[gnomAD] No match for ", mut, " at pos ", pos,
                " — treating as absent (AF=0)")
      }
    }
    
    # --- ClinVar ---
    clinvar_sig <- ""
    clinvar_stars <- ""
    clinvar_name <- ""
    clinvar_vcv     <- ""   # all VCV accessions at this position
    clinvar_vcv_pos <- ""   # position-filtered VCVs (only those matching exact codon)
    clinvar_trait <- ""  # disease / trait name
    clinvar_match_type <- ""  # "exact", "position", or ""
    pm5_sig   <- ""   # different-AA missense at this codon (self-match fix)
    ps1_sig   <- ""   # same AA, different c. change (varviz.ps1_nucleotide)
    var_hgvs_c <- if ("hgvs_c" %in% colnames(highlight_df)) as.character(highlight_df$hgvs_c[i]) else ""
    if (length(var_hgvs_c) != 1 || is.na(var_hgvs_c)) var_hgvs_c <- ""
    pm5_stars <- ""
    pm5_pool_idx <- integer(0)   # ClinVar rows behind pm5_sig (varviz.vcep_scope)
    clinvar_self_idx <- integer(0)   # the variant's own (exact-match) ClinVar rows
    own_cv <- list(tier = "", stars = NA_integer_, vcv = "")
    if (!is.null(clinvar_data) && nrow(clinvar_data) > 0) {
      # First: try exact amino acid match (same position AND same type AND same protein_change)
      # The user variant format is e.g. p.Cys29Trp — we need to match against ClinVar's protein_change or name
      exact_idx <- integer(0)
      if ("name" %in% colnames(clinvar_data)) {
        # Try matching the 3-letter form of the user's variant in the ClinVar name
        mut_1 <- aa3to1(mut)  # e.g. p.C29W
        mut_3 <- aa1to3(mut)  # e.g. p.Cys29Trp
        # Check if any ClinVar name contains the exact protein change
        for (form in c(mut, mut_3, mut_1)) {
          form_clean <- gsub("^p\\.", "", form)  # remove p. prefix for partial match
          name_match <- which(
            clinvar_data$prot_pos == pos & 
            (grepl(form, clinvar_data$name, fixed = TRUE) | 
             grepl(form_clean, clinvar_data$name, fixed = TRUE))
          )
          if (length(name_match) > 0) {
            exact_idx <- name_match
            break
          }
        }
      }
      
      if (length(exact_idx) > 0) {
        # Exact match found — user's variant IS in ClinVar
        clinvar_sig <- paste(unique(clinvar_data$ClinicalSignificance[exact_idx]), collapse = "; ")
        clinvar_stars <- paste(unique(clinvar_data$clinvar_goldstar[exact_idx]), collapse = ", ")
        clinvar_name <- paste(unique(clinvar_data$name[exact_idx]), collapse = "; ")
        clinvar_vcv  <- if ("vcv_id" %in% colnames(clinvar_data))
          paste(unique(clinvar_data$vcv_id[exact_idx]), collapse = ", ") else ""
        clinvar_vcv_pos <- clinvar_vcv   # exact match VCVs are always position-correct
        clinvar_trait <- if ("trait_name" %in% colnames(clinvar_data)) {
          tr <- unique(clinvar_data$trait_name[exact_idx])
          tr <- tr[nchar(tr) > 0]
          if (length(tr) > 0) tr[1] else ""
        } else ""
        clinvar_match_type <- "exact"
        clinvar_self_idx <- exact_idx
        # Self-match fix: the exact match may be the variant itself, so PM5 must be
        # judged on the OTHER missense entries at this codon, not on this one.
        pm5_pool <- setdiff(which(clinvar_data$prot_pos == pos), exact_idx)
        if (length(pm5_pool) > 0 && "type" %in% colnames(clinvar_data))
          pm5_pool <- pm5_pool[clinvar_data$type[pm5_pool] == "missense_variant"]
        if (length(pm5_pool) > 0 && "name" %in% colnames(clinvar_data))
          pm5_pool <- pm5_pool[grepl("[Pp]\\.[A-Z][a-z]{2}\\d+(?!(?:Ter|Ext|fs|\\*|=))[A-Z][a-z]{2}(?![A-Za-z*\\d])",
                                     clinvar_data$name[pm5_pool], perl = TRUE)]
        if (length(pm5_pool) > 0) {
          pm5_pool_idx <- pm5_pool
          pm5_sig   <- paste(unique(clinvar_data$ClinicalSignificance[pm5_pool]), collapse = "; ")
          pm5_stars <- paste(unique(clinvar_data$clinvar_goldstar[pm5_pool]), collapse = ", ")
        }
        # True PS1: an exact-AA entry whose c. change differs from the variant's
        # own, on the same transcript accession. The variant's own entry (same c.)
        # and entries on other transcripts are never used.
        if (isTRUE(getOption("varviz.ps1_nucleotide", FALSE)) && nzchar(var_hgvs_c)) {
          .vc <- .split_hgvs_c(var_hgvs_c)
          .ec <- lapply(clinvar_data$name[exact_idx], .split_hgvs_c)
          .other <- vapply(.ec, function(e) !is.na(.vc[1]) && !is.na(e[1]) &&
                             e[1] == .vc[1] && e[2] != .vc[2], logical(1))
          if (any(.other))
            ps1_sig <- paste(unique(clinvar_data$ClinicalSignificance[exact_idx][.other]), collapse = "; ")
        }
      } else {
        # No exact match — fall back to same-position variants (could be different AA change)
        pos_idx <- which(clinvar_data$prot_pos == pos)
        if (length(pos_idx) > 0) {
          # PM5 requires a structurally comparable variant at the same codon.
          # Frameshift, nonsense, splice, in-frame indel at the same position do NOT
          # constitute evidence that a missense at that codon is pathogenic — their
          # mechanism is entirely different (loss-of-function vs amino acid substitution).
          # Only missense variants are eligible for PM5 position-level matching.
          # Two-layer filter:
          #   (1) type field must be "missense_variant" — excludes frameshift, nonsense, splice
          #   (2) ClinVar name must contain a missense-style protein change pattern p.XxxNNNXxx
          #       This catches entries where type may be mislabelled or absent, and explicitly
          #       excludes names like "NM_xxx:c.1220delA (p.Pro407fs)" from triggering PM5.
          missense_by_type <- if ("type" %in% colnames(clinvar_data))
            pos_idx[clinvar_data$type[pos_idx] == "missense_variant"]
          else
            pos_idx  # if no type column, fall through to name-pattern filter only

          # Name-level filter: require p.Xxx123Xxx pattern (3-letter AA + position + 3-letter AA)
          # This catches frameshifts/LOF even when stored as "missense" by mistake
          missense_pattern <- "[Pp]\\.[A-Z][a-z]{2}\\d+(?!(?:Ter|Ext|fs|\\*|=))[A-Z][a-z]{2}(?![A-Za-z*\\d])"
          missense_by_name <- if ("name" %in% colnames(clinvar_data))
            missense_by_type[grepl(missense_pattern, clinvar_data$name[missense_by_type], perl = TRUE)]
          else
            missense_by_type

          missense_idx <- missense_by_name

          # If no clean missense ClinVar entry at this codon, skip position match entirely
          if (length(missense_idx) == 0) {
            pos_idx <- integer(0)   # zero out — prevents clinvar_match_type <- "position" below
          }
          use_idx <- missense_idx

          # Only proceed if there are actually missense variants at this codon
          if (length(use_idx) > 0) {
            clinvar_sig <- paste(unique(clinvar_data$ClinicalSignificance[use_idx]), collapse = "; ")
            clinvar_stars <- paste(unique(clinvar_data$clinvar_goldstar[use_idx]), collapse = ", ")
            clinvar_name <- paste(unique(clinvar_data$name[use_idx]), collapse = "; ")
            clinvar_vcv  <- if ("vcv_id" %in% colnames(clinvar_data))
              paste(unique(clinvar_data$vcv_id[use_idx]), collapse = ", ") else ""
            # Position-filtered VCV: only keep VCVs whose name contains this exact position number
            # (e.g. "150" matches p.Thr150Ala but not p.Arg282Trp)
            clinvar_vcv_pos <- if ("vcv_id" %in% colnames(clinvar_data) && "name" %in% colnames(clinvar_data)) {
              pos_str_filter <- as.character(pos)
              pos_filter_idx <- use_idx[grepl(paste0("[A-Za-z]", pos_str_filter, "[A-Za-z]"),
                                              clinvar_data$name[use_idx])]
              if (length(pos_filter_idx) > 0)
                paste(unique(clinvar_data$vcv_id[pos_filter_idx]), collapse = ", ") else ""
            } else ""
            clinvar_trait <- if ("trait_name" %in% colnames(clinvar_data)) {
              tr <- unique(clinvar_data$trait_name[use_idx])
              tr <- tr[nchar(tr) > 0]
              if (length(tr) > 0) tr[1] else ""
            } else ""
            clinvar_match_type <- "position"
            pm5_pool_idx <- use_idx
            pm5_sig   <- clinvar_sig
            pm5_stars <- clinvar_stars
          }
          # If use_idx is empty (no missense at this codon), all clinvar fields remain ""
          # and clinvar_match_type stays "" — PM5 will not fire
        }
      }
    }
    
    # --- Protein Domain ---
    domain <- ""
    # pfam_data is a complex UniProt JSON list; processed domains are stored
    # as pfam_data$Domain, pfam_data$Region, etc. (dataframes with start, end, description)
    if (!is.null(pfam_data)) {
      # Check all processed feature types stored in pfam_data
      feature_types <- c("Domain", "Region", "Repeat", "Zinc finger", "Motif", 
                          "Coiled coil", "Compositional bias")
      for (ft in feature_types) {
        ft_df <- pfam_data[[ft]]
        if (!is.null(ft_df) && is.data.frame(ft_df) && nrow(ft_df) > 0 &&
            "start" %in% colnames(ft_df) && "end" %in% colnames(ft_df)) {
          hits <- ft_df[!is.na(ft_df$start) & !is.na(ft_df$end) & 
                         ft_df$start <= cpos & ft_df$end >= cpos, , drop = FALSE]
          if (nrow(hits) > 0 && "description" %in% colnames(hits)) {
            descs <- unique(hits$description[!is.na(hits$description) & nchar(hits$description) > 0])
            if (length(descs) > 0) {
              domain <- paste(c(domain[nchar(domain) > 0], descs), collapse = "; ")
            }
          }
        }
      }
    }
    # Fallback: check uniprot_data for domain info
    if (nchar(domain) == 0 && !is.null(uniprot_data) && is.data.frame(uniprot_data) && nrow(uniprot_data) > 0) {
      dom_rows <- uniprot_data[uniprot_data$type == "domain" & 
                                 !is.na(uniprot_data$start) & !is.na(uniprot_data$end) &
                                 uniprot_data$start <= cpos & uniprot_data$end >= cpos, , drop = FALSE]
      if (nrow(dom_rows) > 0) {
        domain <- paste(unique(dom_rows$description), collapse = "; ")
      }
    }
    
    # Also check transmembrane and topological domains from uniprot_data
    if (!is.null(uniprot_data) && is.data.frame(uniprot_data) && nrow(uniprot_data) > 0 &&
        "type" %in% colnames(uniprot_data)) {
      # Transmembrane helix
      tm_rows <- uniprot_data[uniprot_data$type == "transmem" & 
                                !is.na(uniprot_data$start) & !is.na(uniprot_data$end) &
                                uniprot_data$start <= cpos & uniprot_data$end >= cpos, , drop = FALSE]
      if (nrow(tm_rows) > 0) {
        tm_desc <- if ("description" %in% colnames(tm_rows) && any(!is.na(tm_rows$description) & nchar(tm_rows$description) > 0)) {
          paste("TM:", unique(tm_rows$description[!is.na(tm_rows$description) & nchar(tm_rows$description) > 0]))
        } else "Transmembrane helix"
        domain <- paste(c(domain[nchar(domain) > 0], tm_desc), collapse = "; ")
      }
      # Topological domain (extracellular, cytoplasmic, etc.)
      td_rows <- uniprot_data[uniprot_data$type == "topo_dom" & 
                                !is.na(uniprot_data$start) & !is.na(uniprot_data$end) &
                                uniprot_data$start <= cpos & uniprot_data$end >= cpos, , drop = FALSE]
      if (nrow(td_rows) > 0) {
        td_desc <- if ("description" %in% colnames(td_rows) && any(!is.na(td_rows$description) & nchar(td_rows$description) > 0)) {
          paste(unique(td_rows$description[!is.na(td_rows$description) & nchar(td_rows$description) > 0]))
        } else "Topological domain"
        domain <- paste(c(domain[nchar(domain) > 0], td_desc), collapse = "; ")
      }
    }
    
    # --- CCRS (is position in a constrained region?) ---
    ccrs_info <- lookup_ccrs_at_position(highlight_df$gene[1], cpos)
    in_ccrs <- if (ccrs_info$in_ccrs) {
      paste0("Yes (", ccrs_info$percentile, "th)")
    } else if (!is.na(ccrs_info$percentile)) {
      paste0("No (", ccrs_info$percentile, "th)")
    } else {
      "N/A"
    }
    # ScoreCons inter-species conservation from CCRStoAAC (bonus column)
    scorecons_val <- if (!is.na(ccrs_info$conservation)) round(ccrs_info$conservation, 3) else ""
    
    # --- PTM at position ---
    ptm_info     <- ""
    ptm_acmg     <- ""
    ptm_strength <- ""
    if (!is.null(uniprot_data) && is.data.frame(uniprot_data) && nrow(uniprot_data) > 0 &&
        "type" %in% colnames(uniprot_data) && "start" %in% colnames(uniprot_data)) {
      ptm_types <- c("mod_res", "lipid", "carbohyd", "crosslnk", "disulfid")
      ptm_rows <- uniprot_data[uniprot_data$type %in% ptm_types &
                                !is.na(uniprot_data$start) &
                                uniprot_data$start == cpos, , drop = FALSE]
      if (nrow(ptm_rows) > 0) {
        if ("description" %in% colnames(ptm_rows)) {
          ptm_info <- paste(unique(na.omit(ptm_rows$description)), collapse = "; ")
        }
        if (nchar(ptm_info) == 0) {
          ptm_info <- paste(unique(ptm_rows$type), collapse = "; ")
        }
        # Classify PTM functional impact strength
        # Strong: phosphorylation, ubiquitination, acetylation, disulfide bond, cross-link
        # Moderate: lipidation, glycosylation, methylation, sumoylation
        desc_lc <- tolower(ptm_info)
        types_present <- unique(ptm_rows$type)
        is_strong_ptm <- any(types_present == "disulfid") ||
                         any(types_present == "crosslnk") ||
                         grepl("phospho|ubiquit|acetyl|sumoyl", desc_lc)
        is_mod_ptm    <- any(types_present %in% c("lipid","carbohyd","mod_res")) &&
                         grepl("methyl|glycosyl|lipid|palmitoyl|myristoyl|GPI", desc_lc)
        # A PTM at the residue is location evidence, not an assay. It stays
        # visible (PTM_Info / PTM_Strength) under the non-scoring PP_PTM marker;
        # it used to be scored as PS3_supporting.
        if (is_strong_ptm) {
          ptm_acmg     <- "PP_PTM"
          ptm_strength <- "Strong functional site"
        } else if (nrow(ptm_rows) > 0) {
          ptm_acmg     <- "PP_PTM"
          ptm_strength <- "Moderate functional site"
        }
        message("[PTM] Position ", cpos, ": ", ptm_info, " | ACMG proxy: ", ptm_acmg)
      }
    }

    # --- UniProt residue-level functional sites and mutagenesis at position ---
    # Two distinct criteria come out of this block:
    #   act_site / binding / site  -> PM1  (location: the residue itself is
    #                                       catalytic, ligand-contacting, or
    #                                       otherwise functionally annotated)
    #   mutagen with a loss phrase -> PS3_supporting (experiment: substituting
    #                                       this residue abolished or reduced
    #                                       function in a published assay)
    # Curation standard for both: Famiglietti et al. Hum Mutat 2019;40:2295-2304
    # (doi:10.1002/humu.23738).
    uniprot_site_desc  <- ""
    uniprot_mutagen    <- ""
    if (!is.null(uniprot_data) && is.data.frame(uniprot_data) && nrow(uniprot_data) > 0 &&
        all(c("type", "start", "end") %in% colnames(uniprot_data)) && !is.na(cpos)) {
      at_pos <- !is.na(uniprot_data$start) & !is.na(uniprot_data$end) &
                cpos >= uniprot_data$start & cpos <= uniprot_data$end
      desc_of <- function(rows) {
        d <- if ("description" %in% colnames(rows)) rows$description else character(0)
        d <- unique(d[!is.na(d) & nzchar(d)])
        if (length(d)) paste(d, collapse = "; ") else paste(unique(rows$type), collapse = "; ")
      }

      site_rows <- uniprot_data[at_pos & uniprot_data$type %in%
                                  c("act_site", "binding", "site"), , drop = FALSE]
      if (nrow(site_rows) > 0) uniprot_site_desc <- desc_of(site_rows)

      # Mutagenesis entries record both outcomes ("Loss of activity" and
      # "No effect on binding"). Only a reported loss is functional evidence
      # FOR pathogenicity, so match loss phrasing and exclude the negatives.
      mut_rows <- uniprot_data[at_pos & uniprot_data$type == "mutagen", , drop = FALSE]
      if (nrow(mut_rows) > 0 && "description" %in% colnames(mut_rows)) {
        d  <- mut_rows$description
        lc <- tolower(ifelse(is.na(d), "", d))
        damaging <- grepl("loss|abolish|abrogat|impair|reduce|decreas|diminish|inactiv|no longer|prevent|disrupt", lc) &
                    !grepl("no loss|no effect|no significant|no change|not affect|no reduction|unaffected", lc)
        if (any(damaging)) uniprot_mutagen <- desc_of(mut_rows[damaging, , drop = FALSE])

        # PS3 is evidence about THIS substitution. UniProt records which
        # residues were assayed (alt_aa, e.g. "A/E"); S50A "Loss of activity"
        # is not an experiment on S50F. Fire only on an exact match; when the
        # tested alternatives are unknown the note stays visible but unscored.
        q_aa  <- tryCatch(sub("^p\\.", "", aa3to1(mut)), error = function(e) "")
        q_alt <- sub("^[A-Z][0-9]+([A-Z*])$", "\\1", q_aa)
        tested <- if ("alt_aa" %in% colnames(mut_rows))
          unlist(strsplit(mut_rows$alt_aa[damaging], "/", fixed = TRUE)) else character(0)
        mutagen_matches_query <- nzchar(q_alt) && q_alt != q_aa && q_alt %in% tested
      } else mutagen_matches_query <- FALSE

      # Published mutagenesis showing loss of function for the queried
      # substitution is functional evidence in its own right. Route it through
      # the existing PTM_ACMG channel so it reaches classification and the
      # exported table without a parallel column.
      if (nchar(uniprot_mutagen) > 0) {
        ptm_info <- if (nchar(ptm_info) > 0)
          paste0(ptm_info, "; Mutagenesis: ", uniprot_mutagen) else
          paste0("Mutagenesis: ", uniprot_mutagen)
        if (mutagen_matches_query) {
          ptm_acmg     <- "PS3_supporting"
          ptm_strength <- "Published loss of function for this substitution"
        }
      }

      if (nchar(uniprot_site_desc) > 0 || nchar(uniprot_mutagen) > 0)
        message("[UniProt] Position ", pos,
                if (nchar(uniprot_site_desc) > 0) paste0(" | site: ", uniprot_site_desc) else "",
                if (nchar(uniprot_mutagen)   > 0) paste0(" | mutagenesis: ", uniprot_mutagen) else "")
    }

    # --- Density values at this position ---
    gnomad_dens_val <- density_at_pos(gnomad_density_fn, pos)
    clinvar_dens_val <- density_at_pos(clinvar_density_fn, pos)
    # Determine which is dominant (for coloring)
    dens_dominant <- "none"
    if (!is.na(gnomad_dens_val) && !is.na(clinvar_dens_val)) {
      dens_dominant <- if (clinvar_dens_val > gnomad_dens_val) "red" else "blue"
    } else if (!is.na(clinvar_dens_val)) {
      dens_dominant <- "red"
    } else if (!is.na(gnomad_dens_val)) {
      dens_dominant <- "blue"
    }
    
    if (isTRUE(getOption("varviz.freq_fix", FALSE)) && !is.na(gnomad_best) &&
        "both_ac" %in% names(gnomad_data)) gnomad_ac <- gnomad_data$both_ac[gnomad_best]
    # --- gnomAD filter status: is this position above or below the AC/AF cutoff? ---
    gnomad_filter <- "absent"
    if (!is.na(gnomad_af) && gnomad_match_type != "absent") {
      # Variant found in gnomAD — classify by AF/AC
      if (!is.null(af_cutoff) && !is.na(af_cutoff) && gnomad_af > as.numeric(af_cutoff)) {
        gnomad_filter <- "common"
      } else if (!is.null(ac_cutoff) && !is.na(gnomad_ac) && gnomad_ac > as.numeric(ac_cutoff)) {
        gnomad_filter <- "common"
      } else {
        gnomad_filter <- "rare"
      }
    } else if (gnomad_match_type == "absent") {
      # Variant genuinely absent from gnomAD — AF=0, AC=0
      gnomad_af <- 0
      gnomad_ac <- 0L
      gnomad_filter <- "absent"
    }
    
    # --- ConSurf conservation ---
    consurf_score_val <- ""
    consurf_grade <- ""
    consurf_burial <- ""
    if (!is.null(consurf_data) && is.data.frame(consurf_data) && nrow(consurf_data) > 0 &&
        "POS" %in% colnames(consurf_data)) {
      cs_idx <- which(consurf_data$POS == pos)
      if (length(cs_idx) > 0) {
        cs_row <- consurf_data[cs_idx[1], , drop = FALSE]
        if ("SCORE" %in% colnames(cs_row) && !is.na(cs_row$SCORE)) {
          consurf_score_val <- round(cs_row$SCORE, 3)
        }
        if ("COLOR" %in% colnames(cs_row) && !is.na(cs_row$COLOR)) {
          grade <- as.integer(cs_row$COLOR)
          consurf_grade <- grade
        }
        if ("BE" %in% colnames(cs_row) && !is.na(cs_row$BE) && nchar(cs_row$BE) > 0) {
          consurf_burial <- ifelse(cs_row$BE == "b", "Buried", 
                            ifelse(cs_row$BE == "e", "Exposed", cs_row$BE))
        }
      }
    }
    
    # --- dbNSFP via MyVariant.info API ---
    gene_name_for_api <- if ("gene" %in% colnames(highlight_df)) highlight_df$gene[1] else ""
    dbnsfp_raw <- tryCatch(
      fetch_dbnsfp(gene_name_for_api, mut),
      error = function(e) { message("[dbNSFP] Error for ", mut, ": ", e$message); NULL }
    )
    dbnsfp <- parse_dbnsfp_scores(dbnsfp_raw)

    # Extract rsID from raw MyVariant.info result for LitVar2 links
    rsid_val <- tryCatch({
      id_field <- dbnsfp_raw$`_id`
      if (!is.null(id_field) && grepl("^rs[0-9]+$", id_field)) {
        id_field
      } else {
        rs2 <- dbnsfp_raw$dbsnp$rsid
        if (!is.null(rs2) && grepl("^rs[0-9]+$", rs2)) rs2 else ""
      }
    }, error = function(e) "")

    # There was a fetch_pop_by_rsid() call here to fill ancestry frequencies. It
    # was defined nowhere, so tryCatch swallowed the error on every variant and
    # the block never ran. OneKG_AF and ExAC_AF now come from the dbNSFP row in
    # parse_dbnsfp_scores(), and the gnomAD ancestry frequencies come from the
    # gene-level payload via get_gnomad_pop(), so nothing needs fetching per
    # variant.

    # Helper to extract score + verdict from a parsed section item
    sv <- function(section, tool) {
      if (!dbnsfp$has_data) return(list(s = "", v = ""))
      item <- dbnsfp[[section]][[tool]]
      if (is.null(item)) return(list(s = "", v = ""))
      sc <- item$score
      vd <- item$verdict
      list(
        s = if (!is.null(sc) && !is.na(sc)) as.character(round(as.numeric(sc), 3)) else "",
        v = if (!is.null(vd) && !is.na(vd)) as.character(vd) else ""
      )
    }
    # Helper for conservation (no verdict, just numeric)
    cv_num <- function(name) {
      if (!dbnsfp$has_data) return("")
      val <- dbnsfp$conservation[[name]]
      if (is.null(val) || is.na(val) || identical(val, "null")) return("")
      as.character(round(as.numeric(val), 3))
    }
    # Helper for population freq
    pf <- function(name) {
      if (!dbnsfp$has_data) return("")
      val <- dbnsfp$population[[name]]
      if (is.null(val) || is.na(val) || identical(val, "null")) return("")
      v <- as.numeric(val)
      if (is.na(v)) return("")
      if (v == 0) "0" else if (v < 0.0001) formatC(v, format = "e", digits = 2) else as.character(signif(v, 3))
    }
    
    # ── Group 1: Pathogenicity Predictors ──
    sift       <- sv("pathogenicity", "SIFT")
    pp2_hdiv   <- sv("pathogenicity", "PolyPhen2_HDIV")
    pp2_hvar   <- sv("pathogenicity", "PolyPhen2_HVAR")
    lrt        <- sv("pathogenicity", "LRT")
    fathmm     <- sv("pathogenicity", "FATHMM")
    provean    <- sv("pathogenicity", "PROVEAN")
    mt         <- sv("pathogenicity", "MutationTaster")
    
    # ── Group 2: Ensemble / Meta Scores ──
    revel      <- sv("ensemble", "REVEL")
    metasvm    <- sv("ensemble", "MetaSVM")
    metalr     <- sv("ensemble", "MetaLR")
    metarnn    <- sv("ensemble", "MetaRNN")
    cadd       <- sv("ensemble", "CADD")
    dann       <- sv("ensemble", "DANN")
    am         <- sv("ensemble", "AlphaMissense")
    dbscsnv_ada_sv <- sv("ensemble", "dbscSNV_ADA")
    dbscsnv_rf_sv  <- sv("ensemble", "dbscSNV_RF")
    
    # ── Group 3: Conservation ──
    gerp_rs    <- cv_num("GERP_RS")
    phylop100  <- cv_num("PhyloP_100V")
    phylop30   <- cv_num("PhyloP_470M")
    phastcons  <- cv_num("PhastCons_100V")
    
    # ── Group 4: Population Frequencies ──
    # Primary source: gnomad_data (already fetched for rainfall plot).
    # Ancestry AFs computed from populations{ac,an} in the GraphQL response.
    get_gnomad_pop <- function(col) {
      if (is.null(gnomad_data) || nrow(gnomad_data) == 0 ||
          !col %in% colnames(gnomad_data)) return(NA_real_)
      # Use the same exact-match index determined above
      if (gnomad_match_type == "absent") return(0)
      idx_use <- if (gnomad_match_type == "exact") idx_exact else idx_pos
      if (length(idx_use) == 0) return(NA_real_)
      best <- idx_use[which.max(gnomad_data$gnomad_allele_freq[idx_use])]
      v <- gnomad_data[[col]][best]
      # NA  = population data not available (old gnomAD data or missing field)
      # 0   = variant genotyped in this ancestry cohort but AC=0 (absent)
      # >0  = variant observed in this ancestry
      if (is.na(v)) NA_real_ else signif(v, 3)   # preserves 0 exactly
    }
    pop_gnomad <- if (!is.na(gnomad_af) && gnomad_af > 0) as.character(signif(gnomad_af, 3)) else if (!is.na(gnomad_af) && gnomad_af == 0) "0" else ""
    pop_afr    <- get_gnomad_pop("af_afr")
    pop_nfe    <- get_gnomad_pop("af_nfe")
    pop_eas    <- get_gnomad_pop("af_eas")
    pop_sas    <- get_gnomad_pop("af_sas")
    pop_fin    <- get_gnomad_pop("af_fin")
    pop_1kg    <- pf("OneKG_AF")
    pop_exac   <- pf("ExAC_AF")
    
    # ACMG tags — compute from BOTH VarViz's own API data AND dbNSFP scores
    # VarViz's own data is primary (already fetched from ClinVar, gnomAD, CCRS)
    # dbNSFP computational predictions supplement PP3/BP4
    acmg_tags <- character(0)
    # pm1_pathway_val: which pathway fired PM1 — used by the Pass 2 dual-pass
    # benchmark (analyses/05_classify_harness.R) to drive ClinVar-blind
    # classification via strip_clinvar_tags(). One of "" / "uniprot_site" /
    # "ccrs" / "uniprot_domain" / "mds" / "mds_unavailable" /
    # "clinvar_hotspot". The neighborhood upgrade branch
    # (PM1 -> PM1_strong via ClinVar 15aa) intentionally preserves the
    # original pathway — the helper strips PM1 only when pathway is purely
    # circular ("clinvar_hotspot"); the strong upgrade itself is not undone.
    pm1_pathway_val <- ""
    # Initialised per variant, NOT inside the !bs1_fires block below: when BS1
    # fires the PM1 ladder is skipped, and a value scoped to that block either
    # errors at export ("object 'pm1_deriv_val' not found", first variant of a
    # gene) or silently carries the PREVIOUS variant's derivation string.
    pm1_deriv_val <- ""
    
    # ── ACMG Tag Computation ──────────────────────────────────────────────────
    # Based on Richards et al. (2015) + Tavtigian et al. (2018) Bayesian framework
    # + Pejaver et al. (2022) calibrated in silico thresholds

    # PM1: Variant in mutational hotspot / critical functional domain
    # Upgrade to PM1_strong when conservation evidence also supports critical residue:
    #   - ConSurf grade 8-9 (highly/fully conserved), OR
    #   - PhyloP 100V > 4.0 (strong vertebrate conservation), OR
    #   - PhastCons 100V > 0.9 (high phastCons), OR
    #   - GERP RS > 4.4 (strong purifying selection)
    #
    # Only fire PM1 for STRUCTURAL domains — NOT for:
    #   - Intrinsically disordered / compositional bias regions
    #   - Interaction annotations ("Interaction with X")
    #   - Binding sites / active sites (handled separately)
    #   - Pro/Gly/Ala compositional bias regions
    domain_is_structural <- function(dom) {
      # PM1 should only fire for functionally specific, well-characterised domains.
      # Broad topological annotations (cytoplasmic loop, extracellular segment, TM region,
      # coiled-coil, signal peptide, propeptide, transit peptide, disordered regions) are
      # NOT sufficient — they span large stretches without per-residue functional constraint.
      # Whitelist approach: domain MUST match a specific functional term AND not be a
      # broad structural/topological label.
      if (nchar(dom) == 0) return(FALSE)
      parts <- trimws(strsplit(dom, ";")[[1]])

      functional_whitelist <- paste0(
        "active site|catalytic|ATP.bind|GTP.bind|nucleotide.bind|substrate.bind|",
        "ligand.bind|cofactor.bind|metal.bind|zinc.finger|iron-sulfur|heme.bind|",
        "FAD.bind|NAD.bind|SAM.bind|coenzyme|prosthetic|",
        "WD repeat|HEAT repeat|ARM repeat|TPR repeat|ANK repeat|kelch|",
        "RING|BRCT|SH2|SH3|PH domain|pleckstrin|RRM|KH domain|",
        "Tudor|chromo|bromo|PHD finger|PWWP|MBD|SET domain|",
        "kinase|phosphatase.active|ATPase|GTPase|protease.active|lipase.active|",
        "Walker A|Walker B|P-loop|activation loop|DFG motif|",
        "switch.I|switch.II|effector.loop|",
        "hotspot|mutational.cluster|critical.residue|invariant residue"
      )

      broad_blocklist <- paste0(
        "cytoplasmic|extracellular|transmembrane|signal peptide|propeptide|",
        "transit peptide|coiled.coil|disordered|low.complexity|",
        "compositional bias|Pro residues|Gly residues|Ala residues|Ser residues|",
        "basic residues|acidic residues|polar residues|",
        "^Region|loop|segment|stretch|linker|spacer|junction"
      )

      qualifies <- sapply(parts, function(p) {
        hits_wl <- grepl(functional_whitelist, p, ignore.case = TRUE, perl = TRUE)
        hits_bl <- grepl(broad_blocklist,      p, ignore.case = TRUE, perl = TRUE)
        hits_wl && !hits_bl
      })
      any(qualifies)
    }

    # Pre-compute benign AF flags — used by PM1, PP2, PM5, PS1, PP3 below
    # Thresholds are inheritance-aware (Roberts 2024 / Ware 2018 framework):
    #   Monoallelic (dominant):  BA1 > 5%, BS1 > 1%,  PM2 < 0.0001
    #   Biallelic  (recessive):  BA1 > 5%, BS1 > 5%,  PM2 < 0.01
    #                            (BS1 relaxed; high carrier freq expected for recessive)
    # De novo overrides to monoallelic regardless of inh_param
    inh_mode <- if (!is.null(denovo_status) && denovo_status %in% c("denovo_confirmed","denovo_assumed")) {
      "monoallelic"
    } else if (!is.null(inh_param) && inh_param == "biallelic") {
      "biallelic"
    } else {
      "monoallelic"
    }

    # Set thresholds based on inheritance mode
    # PM2 threshold: use user's prevalence-computed af_cutoff when available (from data() reactive)
    # This respects the user's prevalence/penetrance/hetA/hetG settings.
    # For biallelic: always use 0.01 (recessive carrier frequency standard).
    # For monoallelic: use af_cutoff from calc_af method if set, else fall back to 0.0001 (ACMG default).
    ba1_thresh <- 0.05
    bs1_thresh <- if (inh_mode == "biallelic") 0.05 else 0.01
    pm2_thresh <- if (inh_mode == "biallelic") {
      0.01
    } else if (!is.null(af_cutoff) && !is.na(af_cutoff) && as.numeric(af_cutoff) > 0) {
      as.numeric(af_cutoff)   # user's prevalence-computed threshold (e.g. 4e-05)
    } else {
      0.0001                  # ACMG default fallback
    }

    ba1_fires <- !is.na(gnomad_af) && gnomad_af > ba1_thresh
    bs1_fires <- !is.na(gnomad_af) && gnomad_af > bs1_thresh
    pm2_fires <- is.na(gnomad_af) || gnomad_af < pm2_thresh
    bs1_sup_fires <- FALSE
    freq_basis_val <- "exome AF"; freq_af_val <- gnomad_af; freq_faf_val <- NA_real_   # card display
    if (isTRUE(getOption("varviz.freq_fix", FALSE))) {
      .fq <- freq_metrics(gnomad_data, gnomad_best)
      .fr <- freq_rules_for(gene_name_for_api)
      # Defaults first; a panel rule then replaces each criterion it defines (1.2.19: a panel
      # that gives no numeric rule for a criterion leaves that criterion on the default).
      if (inh_mode == "biallelic" && !is.null(af_cutoff) && !is.na(af_cutoff) && as.numeric(af_cutoff) > 0) {
        pm2_thresh <- as.numeric(af_cutoff)
        # BS1 at af_cutoff (option 2) misfires on founder/common recessive pathogenic
        # alleles when af_cutoff comes from generic hetA/prevalence (ACADM K329E,
        # CYP24A1 R396W, SERPINA1 E366K; eRepo ADA R211C). Default keeps BS1 at 5 %.
        if (isTRUE(getOption("varviz.freq_bs1_cutoff", FALSE))) bs1_thresh <- as.numeric(af_cutoff)
      }
      .bm <- if (.fq$has_grp) .fq$faf2000 else .fq$af
      .has <- function(crit) !is.null(.fr) && any(.fr$criterion == crit)
      ba1_fires <- if (.has("BA1")) freq_rule_hit(.fr, "BA1", .fq) else .bm > ba1_thresh
      bs1_fires <- if (.has("BS1")) freq_rule_hit(.fr, "BS1", .fq) else .bm > bs1_thresh
      bs1_sup_fires <- !bs1_fires && .has("BS1_supporting") && freq_rule_hit(.fr, "BS1_supporting", .fq)
      # rare overall but common in one group: not PM2
      pm2_fires <- !ba1_fires && !bs1_fires &&
        (if (.has("PM2")) freq_rule_hit(.fr, "PM2", .fq) else .fq$af < pm2_thresh)
      freq_basis_val <- if (is.null(.fr)) paste0("default; AF ", .fq$af_src, ", BA1/BS1 on grpmax FAF") else
                          paste0("VCEP ", .fr$spec_id[1], " rules",
                                 if (length(.d <- setdiff(c("BA1", "BS1", "PM2"), .fr$criterion))) paste0(" (default ", paste(.d, collapse = "/"), ")") else "",
                                 "; AF ", .fq$af_src)
      freq_af_val <- .fq$af; freq_faf_val <- .fq$faf2000
      message("[freq_fix] ", gene_name_for_api, " ", mut, ": AF(", .fq$af_src, ")=", signif(.fq$af, 3),
              " AC=", .fq$ac, " grpmaxFAF=", signif(.fq$faf2000, 3),
              " rules=", if (is.null(.fr)) "default" else "VCEP",
              " -> BA1=", ba1_fires, " BS1=", bs1_fires, " PM2=", pm2_fires)
    }
    bs2_block <- FALSE
    if (isTRUE(getOption("varviz.freq_exceptions", FALSE))) {
      .blk <- freq_exception_blocks(gene_name_for_api, mut, var_hgvs_c)
      if (length(.blk)) {
        message("[freq_exc] ", gene_name_for_api, " ", mut, ": blocks ", paste(.blk, collapse = ","))
        freq_basis_val <- paste0(freq_basis_val, "; ClinGen exception blocks ", paste(.blk, collapse = "/"))
        if ("BA1" %in% .blk) ba1_fires <- FALSE
        # A BA1 exception is a variant too common for BA1 yet not benign; it exceeds
        # BS1 by the same margin, so the BA1 exception blocks BS1 as well.
        if (any(c("BA1", "BS1") %in% .blk)) { bs1_fires <- FALSE; bs1_sup_fires <- FALSE }
        bs2_block <- "BS2" %in% .blk
      }
    }
    if (isTRUE(attr(gnomad_data, "fetch_failed"))) {   # gnomAD lookup failed: frequency unknown, not absent
      pm2_fires <- FALSE
      freq_basis_val <- "gnomAD unavailable (lookup failed); PM2 not assessed"
    }
    bs2_fires <- !bs2_block && (ba1_fires ||
                 (!is.na(gnomad_nhomalt) && gnomad_nhomalt > 0))

    # PM1: Mutational hotspot / functional constraint
    # Three-pathway approach addressing both over- and under-firing:
    #
    # Path 1 — CCRS >= 90th percentile (Samocha 2017): empirically depleted missense region.
    #   Sufficient alone for PM1; no specific domain annotation required.
    #   PM1_strong upgrade if also cons_strong (convergent empirical + phylogenetic evidence).
    #
    # Path 2 — CCRS 85–89th + cons_strong: borderline depletion zone. Requires conservation
    #   to corroborate, preventing over-calling at permissive percentiles.
    #   Catches residues like His133 (88th), Thr145, Met147 that have real constraint but
    #   fall below the hard 90th cutoff. PM1 only (not _strong) at this tier.
    #
    # Path 3 — Specific functional domain (whitelist) without CCRS support.
    #   Requires cons_strong to fire. PM1_strong if domain + cons_strong, else PM1.
    #
    # Note: broad topological labels (cytoplasmic loop, extracellular segment) are excluded
    # from Path 3 by domain_is_structural() whitelist. Paths 1 and 2 bypass domain entirely
    # since CCRS is annotation-agnostic.
    cons_used_for_pm1 <- FALSE  # init outside !bs1_fires so PP3 logic at L4863/4868 always sees it
    if (!bs1_fires) {
      cs_grade_num  <- { cg <- suppressWarnings(as.integer(consurf_grade));  if (length(cg)==0||is.na(cg[1])) NA_integer_ else cg[1] }
      phylop_v      <- { pv <- if (dbnsfp$has_data) dbnsfp$conservation$PhyloP_100V    else NA_real_; if (is.null(pv)||length(pv)==0) NA_real_ else suppressWarnings(as.numeric(pv[1])) }
      phastcons_v   <- { pv <- if (dbnsfp$has_data) dbnsfp$conservation$PhastCons_100V else NA_real_; if (is.null(pv)||length(pv)==0) NA_real_ else suppressWarnings(as.numeric(pv[1])) }
      gerp_v        <- { pv <- if (dbnsfp$has_data) dbnsfp$conservation$GERP_RS        else NA_real_; if (is.null(pv)||length(pv)==0) NA_real_ else suppressWarnings(as.numeric(pv[1])) }
      scorecons_v   <- { sv <- suppressWarnings(as.numeric(scorecons_val));  if (length(sv)==0||is.na(sv[1])) NA_real_ else sv[1] }

      cons_strong <- isTRUE(!is.na(cs_grade_num)  && cs_grade_num  >= 8)   ||
                     isTRUE(!is.na(phylop_v)       && phylop_v       > 4.0)  ||
                     isTRUE(!is.na(phastcons_v)    && phastcons_v    > 0.9)  ||
                     isTRUE(!is.na(gerp_v)         && gerp_v         > 4.4)  ||
                     isTRUE(!is.na(scorecons_v)    && scorecons_v    > 0.8)

      has_domain  <- domain_is_structural(domain)
      ccrs_pct    <- if (!is.null(ccrs_info$percentile) && !is.na(ccrs_info$percentile) &&
                         ccrs_info$percentile > 0) ccrs_info$percentile else 0

      cons_used_for_pm1 <- FALSE  # tracks whether conservation already spent on PM1_strong
      # How this variant's PM1 strength was reached, recorded where the points are
      # actually decided. It cannot be reconstructed downstream: the ladder caps at
      # 4, so a final PM1_strong is ambiguous between "base 2 + MDS 2" and "base 4,
      # MDS added nothing".
      if (nchar(uniprot_site_desc) > 0) {
        # Path 0 — exact hit on a UniProt residue-level functional site
        # (computed above, next to the PTM lookup). "Active site of an enzyme"
        # is the criterion's own worked example (Richards 2015), and UniProt
        # curates act_site / binding / site at a single-residue resolution the
        # region-level pathways below cannot reach. Checked first because a
        # residue that IS the catalytic or ligand-contact position is stronger
        # evidence than one that merely lies inside a constrained region.
        # Strong only when conservation corroborates, matching Path 3's bar.
        if (cons_strong) {
          acmg_tags <- c(acmg_tags, "PM1_strong")
          cons_used_for_pm1 <- TRUE
        } else {
          acmg_tags <- c(acmg_tags, "PM1")
        }
        pm1_pathway_val <- "uniprot_site"
        message("[PM1] UniProt functional site at residue ", pos, ": ", uniprot_site_desc)
      } else if (ccrs_pct >= 90) {
        # Path 1: high confidence CCRS — PM1 unconditionally, PM1_strong with conservation
        if (cons_strong) {
          acmg_tags <- c(acmg_tags, "PM1_strong")
          cons_used_for_pm1 <- TRUE
        } else {
          acmg_tags <- c(acmg_tags, "PM1")
        }
        pm1_pathway_val <- "ccrs"
      } else if (ccrs_pct >= 85 && cons_strong) {
        # Path 2: borderline CCRS — conservation required as second line of evidence
        acmg_tags <- c(acmg_tags, "PM1")
        pm1_pathway_val <- "ccrs"
      } else if (has_domain && cons_strong) {
        # Path 3a: specific domain, conserved — PM1_strong
        # Flag: conservation was used here; suppress duplicate PP3 conservation tier
        acmg_tags <- c(acmg_tags, "PM1_strong")
        cons_used_for_pm1 <- TRUE
        pm1_pathway_val <- "uniprot_domain"
      } else if (has_domain) {
        # Path 3b: specific domain, not strongly conserved — PM1 supporting
        acmg_tags <- c(acmg_tags, "PM1")
        pm1_pathway_val <- "uniprot_domain"
      }

      # Path 4 — Missense Disfavor Score (MDS). An offline domain-level PSSM that
      # follows the domain-constraint idea of DOLPHIN (Corcuff et al. 2023, Front.
      # Bioinform. 3:1127341) but improves on it: a per-column PSSM built from the
      # Pfam full alignment scores
      # how disfavoured the substitution is at the residue's aligned position,
      # MDS = M(column, mut) - M(column, wt). Strongly negative = the family
      # essentially never tolerates this change at a conserved column -> PM1.
      # Reproduces DOLPHIN's deltas within the int8 quantisation step (validated
      # SNCA/CASR, rho = 1.000) but needs no network and no rate limit, so unlike
      # the retired API it also runs in the dual-pass benchmark. Orthogonal to
      # gnomAD frequency and to ClinVar. Disable with options(varviz.mds_pm1 = FALSE).
      #
      # MDS is evaluated for EVERY variant, in two roles:
      #   originate  — no earlier path fired: MDS sets PM1 at its own tier.
      #   corroborate — an earlier path already fired: the MDS tier's weight is
      #                 added to that pathway's, capped at Strong. Two independent
      #                 lines of domain evidence concurring is what PM1 asks for,
      #                 and unlike the ClinVar-hotspot upgrade below this route to
      #                 PM1_strong carries no clinical annotation, so it survives
      #                 strip_clinvar_tags() intact.
      mds_val <- NA_real_
      # With varviz.mds_pm1 = FALSE the score is still looked up, so "no Pfam
      # alignment at this residue" stays known to the hotspot rule below; MDS just
      # contributes no PM1 (1.2.18: switching MDS off used to switch that rule off too).
      mds_on <- isTRUE(getOption("varviz.mds_pm1", getOption("varviz.dolphin_pm1", TRUE)))
      if (!is.null(MDS_TABLE)) {
        aa <- tryCatch(sub("^p\\.", "", aa3to1(mut)), error = function(e) "")
        m  <- regmatches(aa, regexec("^([A-Z])([0-9]+)([A-Z])$", aa))[[1]]
        wt_aa <- if (length(m) == 4) m[2] else NA_character_
        mt_aa <- if (length(m) == 4) m[4] else NA_character_
        if (nzchar(mds_entry_name) && !is.na(pos) && !is.na(wt_aa)) {
          mds_val <- tryCatch(
            pssm_delta(MDS_TABLE, mds_entry_name, cpos, wt_aa, mt_aa)$delta,
            error = function(e) NA_real_)
        }

        # Shared PM1 strength ladder, in Tavtigian points.
        PM1_TAGS <- c("PM1_strong", "PM1")
        pm1_pts  <- function(tag) switch(tag, PM1 = 2L, PM1_strong = 4L, 0L)
        pts_tag  <- function(p) if (p >= 4L) "PM1_strong" else "PM1"

        base_hit <- intersect(PM1_TAGS, acmg_tags)
        base_pts <- if (length(base_hit)) pm1_pts(base_hit[1]) else 0L

        # MDS <= -4 is Moderate (+2, LR+ 4.9). With the exploratory tier on,
        # MDS <= -12 is Strong (+4, LR+ 17.0); everything between stays
        # Moderate. OFF by default: options(varviz.mds_tiered = TRUE) enables it.
        mds_tiered <- isTRUE(getOption("varviz.mds_tiered", FALSE))
        mds_pts <- 0L
        if (mds_on && !is.na(mds_val) && mds_val <= MDS_PM1_THRESHOLD) {
          mds_pts <- if (mds_tiered && mds_val <= MDS_PM1_STRONG_THRESHOLD) 4L else 2L
        }

        if (mds_pts > 0L) {
          # MDS and a pathway PM1 are two views of the same criterion, not two
          # criteria: take the stronger, never the sum. Moderate PM1 + Moderate
          # MDS stays Moderate until a joint calibration says otherwise.
          new_pts <- max(base_pts, mds_pts)
          acmg_tags <- acmg_tags[!acmg_tags %in% PM1_TAGS]
          acmg_tags <- c(acmg_tags, pts_tag(new_pts))
          role <- if (base_pts > 0L) "corroborates" else "originates"
          pm1_pathway_val <- if (nzchar(pm1_pathway_val))
                               paste0(pm1_pathway_val, "+mds") else "mds"

          # (The former "MDS carries the upgrade, release conservation to PP3"
          # step is gone with the summation: MDS no longer upgrades a pathway
          # PM1, so conservation spent on PM1 stays spent. varviz.mds_frees_cons
          # is accepted but has no effect.)

          message(sprintf("[PM1] MDS %s PM1 for %s %s (delta %.2f; %d + %d -> %d pts)",
                          role, gene_name_for_api, mut, mds_val,
                          base_pts, mds_pts, new_pts))

          mds_tier_txt <- if (mds_tiered && mds_val <= MDS_PM1_STRONG_THRESHOLD)
                            "strong tier, LR+ 17.0" else "moderate tier, LR+ 4.9"
          base_txt <- if (base_pts > 0L)
                        paste0(pm1_base_label(sub("\\+mds$", "", pm1_pathway_val)), " (+", base_pts, ")")
                      else ""
          pm1_deriv_val <- if (base_pts > 0L)
            sprintf("%s corroborated by MDS %.2f (%s, +%d); stronger of the two = %d points",
                    base_txt, mds_val, mds_tier_txt, mds_pts, new_pts)
          else
            sprintf("MDS %.2f (%s) = %d points", mds_val, mds_tier_txt, mds_pts)
        } else if (is.na(mds_val) && !nzchar(pm1_pathway_val)) {
          # Residue not in any Pfam domain (or entry/AA unresolved) and nothing
          # else fired. Record that Path 4 was attempted but could not score, so
          # a blank pathway is not read as "MDS said no". No PM1 tag.
          pm1_pathway_val <- "mds_unavailable"
        }
        # else: scored but above threshold -> tolerated at that column, no PM1.
      }

      # No MDS contribution: the pathway carried PM1 on its own.
      if (!nzchar(pm1_deriv_val) && nzchar(pm1_pathway_val) &&
          pm1_pathway_val != "mds_unavailable") {
        base_hit2 <- intersect(c("PM1_strong", "PM1"), acmg_tags)
        if (length(base_hit2)) {
          bp <- switch(base_hit2[1], PM1 = 2L, PM1_strong = 4L, 0L)
          pm1_deriv_val <- paste0(pm1_base_label(pm1_pathway_val), " = ", bp, " points",
                                  if (isTRUE(cons_used_for_pm1))
                                    "; conservation corroborated PM1, so conservation is not counted again as a PP3 upgrade (PP3 itself can still fire from REVEL, AlphaMissense and the other predictors)"
                                  else "")
        }
      }
    }

    # PM2: Absent or extremely low frequency in population databases
    # Threshold: monoallelic < 0.0001, biallelic < 0.01 (Roberts 2024 / Ware 2018)
    # PM1 15aa neighborhood: independent of PM2 frequency gate.
    # A variant can be in a ClinVar hotspot regardless of population frequency.
    if (!bs1_fires && !is.null(clinvar_data) && nrow(clinvar_data) > 0 &&
        "prot_pos" %in% colnames(clinvar_data) && !is.na(pos)) {
      # Self-match fix, neighbourhood: the variant's own ClinVar record is left out of
      # the +/-15 aa count and of the hotspot profile (leave-one-out), so its own
      # assertion cannot help earn PM1. options(varviz.pm1_nbhd_self = TRUE) restores
      # the pre-1.2.9 count that included it.
      .nb_noself <- length(clinvar_self_idx) > 0 && !isTRUE(getOption("varviz.pm1_nbhd_self", FALSE))
      .cv_nb <- if (.nb_noself) clinvar_data[-clinvar_self_idx, , drop = FALSE] else clinvar_data
      # Only missense P/LP records count in the window and hotspot profile (the P/LP
      # arm also holds truncating and other non-missense records, typed
      # "lof_variant"). options(varviz.pm1_nbhd_missense = FALSE) restores the
      # pre-1.2.20 count of every P/LP record.
      .nb_mis <- isTRUE(getOption("varviz.pm1_nbhd_missense", TRUE)) && "type" %in% names(.cv_nb)
      if (.nb_mis) .cv_nb <- .cv_nb[.cv_nb$type %in% "missense_variant", , drop = FALSE]
      win_idx <- which(abs(.cv_nb$prot_pos - pos) <= pm1_nbhd_w())
      if (length(win_idx) > 0) {
        win_sig <- .cv_nb$ClinicalSignificance[win_idx]
        n_path_win <- sum(grepl("pathogenic", win_sig, ignore.case=TRUE) &
                         !grepl("conflicting|uncertain|benign", win_sig, ignore.case=TRUE), na.rm=TRUE)
        n_benign_win <- sum(grepl("benign", win_sig, ignore.case=TRUE) &
                           !grepl("pathogenic|conflicting", win_sig, ignore.case=TRUE), na.rm=TRUE)
        # clinvar_data is the P/LP arm only, so the count above is always 0 and the
        # 75% ratio gate never bites. Count B/LB from the benign arm, leaving out the
        # variant's own record when leave-one-out is on.
        # options(varviz.pm1_nbhd_benign = FALSE) restores the pre-1.2.11 count.
        if (isTRUE(getOption("varviz.pm1_nbhd_benign", TRUE))) {
          .bn_nb <- tryCatch(extract_clinvar(gene_name_for_api, "benign"), error = function(e) NULL)
          if (!is.null(.bn_nb) && nrow(.bn_nb) > 0 &&
              all(c("prot_pos", "ClinicalSignificance") %in% names(.bn_nb))) {
            # Missense only: the benign arm is mostly synonymous records (type
            # "lof_variant" = every non-missense), which say nothing about whether
            # the region tolerates amino-acid change.
            .bw <- abs(.bn_nb$prot_pos - pos) <= pm1_nbhd_w() &
                   (if ("type" %in% names(.bn_nb)) .bn_nb$type %in% "missense_variant" else TRUE)
            if (.nb_noself && "name" %in% names(.bn_nb)) {
              .forms <- unique(gsub("^p\\.", "", c(mut, aa1to3(mut), aa3to1(mut))))
              .bw <- .bw & !(.bn_nb$prot_pos == pos & Reduce(`|`, lapply(.forms, function(f)
                       grepl(paste0("p.", f, ")"), .bn_nb$name, fixed = TRUE))))
            }
            .bs <- .bn_nb$ClinicalSignificance[which(.bw)]
            n_benign_win <- n_benign_win + sum(grepl("benign", .bs, ignore.case = TRUE) &
                              !grepl("pathogenic|conflicting", .bs, ignore.case = TRUE), na.rm = TRUE)
          }
        }
        ratio_ok <- n_benign_win == 0 || (n_path_win / (n_path_win + n_benign_win)) >= 0.75
        # Roles split by the correction each needs:
        #   Standalone PM1 fire  -> original +/-15 count (recall floor). A dense
        #     neighborhood earns moderate PM1 regardless of spatial shape.
        #   PM1 -> PM1_strong    -> permutation-significant PS profile (gnomAD
        #     null): a focal-hotspot precision gate that fires only where local
        #     ClinVar P/LP density is significant vs the rare-variant background.
        #     A diffuse, uniformly-dense neighborhood (e.g. BRCA1) fires PM1 but
        #     does NOT earn the strong bump. PS falls back to the count only when
        #     it cannot be computed (sparse gnomAD).
        count_fires <- n_path_win >= 3
        L_gene <- suppressWarnings(as.integer(gene_data$mane_prot_len[gene_data$gene_name == gene_name_for_api][1]))
        if (is.na(L_gene) || L_gene < 1)
          L_gene <- suppressWarnings(max(c(clinvar_data$prot_pos, gnomad_data$prot_pos, pos), na.rm = TRUE))
        hs_profile <- clinvar_hotspot_profile(paste0(if (.nb_noself) paste0(gene_name_for_api, "#loo", pos) else gene_name_for_api,
                                                     if (.nb_mis) "#mis" else ""),
                                              .cv_nb, gnomad_data, L_gene, af_cutoff)   # cache key per left-out position
        ps_fires <- if (!is.null(hs_profile) && pos >= 1 && pos <= length(hs_profile)) {
          isTRUE(hs_profile[pos])
        } else {
          count_fires   # fallback when PS profile unavailable
        }
        # Any PM1-family tag (Moderate, Strong) blocks a duplicate
        # neighborhood fire.
        has_pm1_mod <- "PM1" %in% acmg_tags
        if (count_fires && ratio_ok) {
          if ("PM1_strong" %in% acmg_tags) {
            # already strong from CCRS/domain+cons — neighborhood corroborates, no change
          } else if (has_pm1_mod && ps_fires) {
            # An existing moderate PM1 (from the domain, MDS, or CCRS 85-89
            # pathways) converges with a permutation-significant ClinVar focal
            # hotspot -> upgrade to PM1_strong. The two signals are orthogonal
            # (family/domain constraint vs clinical clustering), so this is
            # corroboration, not double-counting. Pathway is deliberately
            # preserved so the base PM1 keeps its non-circular provenance ("mds").
            #
            # The strength added here IS ClinVar-derived, so record the
            # pre-upgrade tag in the pathway string. strip_clinvar_tags() reads
            # it back and demotes to that tag under Pass-Blind, leaving only the
            # non-circular base strength. Without this the blind arm silently
            # keeps a Strong PM1 that only ClinVar earned.
            prior_pm1 <- intersect("PM1", acmg_tags)[1]
            if (!is.na(prior_pm1))
              pm1_pathway_val <- paste0(pm1_pathway_val, "+hotspot_upgrade(",
                                        prior_pm1, ")")
            acmg_tags <- acmg_tags[!acmg_tags %in% "PM1"]
            acmg_tags <- c(acmg_tags, "PM1_strong")
            message("[PM1] Neighborhood \u00b115aa PS-significant upgrade to PM1_strong: ", n_path_win, " P/LP, ", n_benign_win, " B/LB")
          } else if (!has_pm1_mod &&
                     !(identical(getOption("varviz.pm1_hotspot_alone", "supp_nopfam"), "ps") && !ps_fires)) {
            # no domain/CCRS hit but neighborhood is dense — the hotspot originates PM1.
            # 1.2.17: Supporting where the residue has no Pfam column for MDS to score
            # ("mds_unavailable"), Moderate where MDS scored the change and found it
            # tolerated. Outside scored domains the hotspot point tracked neither
            # constraint nor functional-assay results.
            # options(varviz.pm1_hotspot_alone): "supp_nopfam" when unset; "count" is the
            # pre-1.2.17 rule (always Moderate); "ps" also requires the
            # permutation-significant profile.
            acmg_tags <- c(acmg_tags, if (identical(getOption("varviz.pm1_hotspot_alone", "supp_nopfam"), "supp_nopfam") &&
                                          identical(pm1_pathway_val, "mds_unavailable")) "PM1_supporting" else "PM1")
            pm1_deriv_val <- if ("PM1_supporting" %in% acmg_tags)
              "ClinVar pathogenic hotspot, no Pfam alignment at this residue = 1 point" else "ClinVar pathogenic hotspot = 2 points"
            pm1_pathway_val <- "clinvar_hotspot"
            message("[PM1] Neighborhood \u00b115aa fires PM1: ", n_path_win, " P/LP, ", n_benign_win, " B/LB")
          }
          # else: PM1 present but not PS-significant -> stays moderate PM1
        }
      }
    }

    # PM2: Absent or extremely low frequency
    if (pm2_fires) {
      acmg_tags <- c(acmg_tags, "PM2")
    }

    # PS2 / PM6: De novo variant evidence
    # PS2: confirmed de novo (paternity verified) — Strong Pathogenic (+4 pts)
    # PM6: assumed de novo (paternity not confirmed) — Moderate Pathogenic (+2 pts)
    # Both fire only when variant is absent/ultra-rare (not BA1/BS1)
    if (!ba1_fires && !bs1_fires) {
      if (!is.null(denovo_status) && denovo_status == "denovo_confirmed") {
        acmg_tags <- c(acmg_tags, "PS2")
      } else if (!is.null(denovo_status) && denovo_status == "denovo_assumed") {
        acmg_tags <- c(acmg_tags, "PM6")
      }
    }

    # PP1: Cosegregation with disease in affected family members
    if (!is.null(segregation) && segregation != "none" && !ba1_fires && !bs1_fires) {
      pp1_tag <- switch(segregation,
        pp1          = "PP1",
        pp1_moderate = "PP1_moderate",
        pp1_strong   = "PP1_strong",
        NULL
      )
      if (!is.null(pp1_tag)) acmg_tags <- c(acmg_tags, pp1_tag)
    }

    # BS1/BS2 pre-check: common variants (AF > 1%) cannot also carry pathogenic moderate evidence
    # Compute benign AF flags early so downstream criteria can use them
    # PM4: Protein length change (in-frame indel or stop-loss)
    # Detect from variant name: contains "del", "ins", "dup", "fs", or "ext"
    mut_str <- tolower(as.character(mut))
    if (grepl("del|ins|dup|ext|\\*[0-9]", mut_str) && !grepl("fs|frameshift", mut_str)) {
      acmg_tags <- c(acmg_tags, "PM4")
    }

    # PP2: Missense in gene where missense is common disease mechanism (gene-level, pre-computed)
    # Suppressed when variant is common (BS1/BS2) — a 71% AF variant cannot use PP2
    if (pp2_applies && !bs1_fires) {
      acmg_tags <- c(acmg_tags, "PP2")
    }

    # ── PS1 vs PM5 disambiguation ────────────────────────────────────────────
    # PS1: SAME amino acid change as an established P/LP variant in ClinVar.
    #   - Requires clinvar_match_type == "exact" (same protein change matched)
    #   - Requires "Pathogenic" (not just LP) for full PS1; LP ClinVar → downgrade to PM5
    #   - Cannot co-exist with PM5 (mutually exclusive by definition)
    #   - Note: nucleotide-level distinction not available from protein data;
    #     clinicians should confirm different nucleotide context if relevant.
    #
    # PM5: DIFFERENT amino acid change at the SAME codon as an established P variant.
    #   - Requires clinvar_match_type == "position" (different AA at same codon)
    #   - Or: exact match but ClinVar is only LP (not full Pathogenic)
    #   - Cannot fire if PS1 fires

    ps1_fired <- FALSE
    pm5_fired <- FALSE
    # Initialised here, beside the other per-variant flags, because the BP1 rule
    # near the end of this block reads it and `&&` short-circuits: a variant that
    # never reaches the assignment below would fail only for the genes where BP1
    # applies, which is how an undefined per-variant value hides in testing.
    clinvar_reports_pathogenic <- FALSE
    clinvar_reports_benign     <- FALSE

    .cv_path <- function(sig) nchar(sig) > 0 &&
      grepl("pathogenic", sig, ignore.case = TRUE) &&
      !grepl("conflicting|uncertain", sig, ignore.case = TRUE)

    # PS1: not awarded from an exact amino-acid match. PS1 means a DIFFERENT
    # nucleotide change producing the same amino acid; with protein-only input
    # the exact match cannot be distinguished from the variant's own record, so
    # awarding PS1 here scored the answer back to itself (eRepo 302/302
    # exact matches were self-matches, 2026-11-16).
    # PP5 (opt-in): the variant's own ClinVar P/LP entry, 1 point.
    if (isTRUE(getOption("varviz.pp5_self", FALSE)) && !bs1_fires &&
        clinvar_match_type == "exact" && .cv_path(clinvar_sig) &&
        !grepl("benign", clinvar_sig, ignore.case = TRUE)) {
      acmg_tags <- c(acmg_tags, "PP5")
    }

    # True PS1 (varviz.ps1_nucleotide): Pathogenic reference -> PS1, LP -> PS1_moderate.
    if (!bs1_fires && .cv_path(ps1_sig) && !grepl("benign", ps1_sig, ignore.case = TRUE)) {
      .refs <- trimws(strsplit(ps1_sig, ";")[[1]])
      acmg_tags <- c(acmg_tags, if (any(grepl("^Pathogenic", .refs))) "PS1" else "PS1_moderate")
      ps1_fired <- TRUE
    }

    # Own ClinVar record, >= 1 star, P/LP, no conflict -> PS1 (Pathogenic) or
    # PS1_moderate (LP) in Pass-Full (options(varviz.ps1_own_record)). B/LB own
    # records add no points (BP6 is retired); >= 2 stars is also reported as the
    # established call at card/export level. Withheld in Pass-Blind like any PS1.
    if (clinvar_match_type == "exact") own_cv <- own_clinvar(clinvar_data, clinvar_self_idx)
    # The per-variant ClinVar table is the P/LP arm only, so a Benign/LB own record
    # is looked up in the benign arm. Reporting only: B/LB own records score nothing.
    if (!nzchar(own_cv$tier) && isTRUE(getOption("varviz.clinvar_established", FALSE))) {
      .bn <- tryCatch(extract_clinvar(gene_name_for_api, "benign"), error = function(e) NULL)
      if (!is.null(.bn) && nrow(.bn) > 0 && all(c("name", "prot_pos") %in% names(.bn))) {
        .forms <- unique(gsub("^p\\.", "", c(mut, aa1to3(mut), aa3to1(mut))))
        .bi <- which(.bn$prot_pos == pos & Reduce(`|`, lapply(.forms, function(f)
                 grepl(paste0("p.", f, ")"), .bn$name, fixed = TRUE))))
        if (length(.bi)) own_cv <- own_clinvar(.bn, .bi)
      }
    }
    if (isTRUE(getOption("varviz.ps1_own_record", FALSE)) && !bs1_fires && !ps1_fired &&
        !is.na(own_cv$stars) && own_cv$stars >= 1L &&
        own_cv$tier %in% c("Pathogenic", "Likely Pathogenic")) {
      acmg_tags <- c(acmg_tags, if (own_cv$tier == "Pathogenic") "PS1" else "PS1_moderate")
      ps1_fired <- TRUE
      message("[PS1] own ClinVar record (", own_cv$tier, ", ", own_cv$stars, " star) for ", mut)
    }

    # PM5: a DIFFERENT missense at the same codon is P/LP in ClinVar,
    # star-weighted (>=2 stars Moderate, else Supporting). Not with PS1.
    # 1.2.15: Grantham gate. Applied by vcep_scope() only in genes whose ClinGen VCEP
    # specifies it (TP53, GCK). options(varviz.pm5_grantham = TRUE) extends it to every
    # gene: only references no more different from wild type than this variant count.
    # OFF when unset: against ClinGen expert classifications the all-gene gate removed
    # 515 correct P/LP calls for 150 incorrect ones.
    # pm5_pool_idx stays unfiltered: vcep_scope() applies each VCEP's own form.
    .p5_sig <- pm5_sig; .p5_stars <- pm5_stars; .keep <- pm5_pool_idx
    if (isTRUE(getOption("varviz.pm5_grantham", FALSE)) && length(pm5_pool_idx)) {
      .keep <- pm5_pool_idx[pm5_grantham_keep(mut, clinvar_data$name[pm5_pool_idx])]
      .p5_sig   <- paste(unique(clinvar_data$ClinicalSignificance[.keep]), collapse = "; ")
      .p5_stars <- paste(unique(clinvar_data$clinvar_goldstar[.keep]), collapse = ", ")
    }
    if (!bs1_fires && !ps1_fired && .cv_path(.p5_sig) &&
        (grepl("^[Pp]athogenic", .p5_sig) || grepl("likely pathogenic", .p5_sig, ignore.case = TRUE))) {
      # 1.2.15: strength from the highest-star P/LP reference kept, not the pasted string.
      stars_n <- if (length(.keep)) pm5_max_star(clinvar_data$ClinicalSignificance[.keep],
                                                 clinvar_data$clinvar_goldstar[.keep])
                 else suppressWarnings(as.integer(.p5_stars))
      # varviz.pm5_min_star: stars the best reference needs for Moderate. 2 when unset.
      # No panel row: a Likely Pathogenic reference gives Supporting at most (the
      # 2015 text names a pathogenic reference); Moderate needs a Pathogenic one.
      .p5r <- if (length(.keep)) pm5_panel_rule(gene_name_for_api) else NULL
      if (is.null(.p5r)) .p5r <- list(lp_reference = "supporting", pm5_missense = "yes", spec_id = "default")
      .p5t <- pm5_tag(clinvar_data$ClinicalSignificance[.keep], clinvar_data$clinvar_goldstar[.keep],
                      .p5r, getOption("varviz.pm5_min_star", 2L))
      if (!is.na(.p5t)) { acmg_tags <- c(acmg_tags, .p5t); pm5_fired <- TRUE }
      else message("[PM5] ", gene_name_for_api, " ", mut, ": withheld by panel rule (", .p5r$spec_id, ")")
    }

    # PP5 was retired by the ClinGen SVI in 2018 and scores nothing, so the tag
    # is no longer emitted: listing an unscored criterion beside scored ones in
    # the card, the tag string and the TSV export invites a reader to count it.
    # The condition is still evaluated, because two things downstream need it —
    # the BP1 suppression below, which must still know that ClinVar calls this
    # exact substitution pathogenic. The assertion itself remains visible to the
    # reviewer in the ClinVar column, its review-star count, and the card.
    clinvar_reports_pathogenic <- (!bs1_fires && !ps1_fired &&
        clinvar_match_type == "exact" &&
        nchar(clinvar_sig) > 0 && grepl("pathogenic", clinvar_sig, ignore.case = TRUE) &&
        !grepl("conflicting|uncertain|benign", clinvar_sig, ignore.case = TRUE))

    # PP3 / BP4: Computational evidence — Pejaver 2022 calibrated thresholds
    # Priority order: REVEL (best calibrated) → MetaSVM/MetaLR/MetaRNN → CADD → DANN → vote
    # Conservation scores (GERP, PhyloP, PhastCons, ConSurf, ScoreCons) add independent PP3

    # safe_sc/safe_pd: collapse any length-0/NULL/list to a single NA scalar
    # This is the root fix for "argument is of length zero" from character(0) pred fields
    safe_sc <- function(x) {
      if (is.null(x) || length(x) == 0) return(NA_real_)
      x <- suppressWarnings(as.numeric(x[[1]]))
      if (length(x) == 0 || is.nan(x)) NA_real_ else x
    }
    safe_pd <- function(x) {
      if (is.null(x) || length(x) == 0) return(NA_character_)
      x <- as.character(x[[1]])
      if (length(x) == 0 || is.na(x)) NA_character_ else x
    }

    revel_sc   <- safe_sc(if (dbnsfp$has_data) dbnsfp$ensemble$REVEL$score             else NULL)
    metasvm_pd <- safe_pd(if (dbnsfp$has_data) dbnsfp$ensemble$MetaSVM$pred            else NULL)
    metalr_pd  <- safe_pd(if (dbnsfp$has_data) dbnsfp$ensemble$MetaLR$pred             else NULL)
    metarnn_pd <- safe_pd(if (dbnsfp$has_data) dbnsfp$ensemble$MetaRNN$pred            else NULL)
    cadd_sc    <- safe_sc(if (dbnsfp$has_data) dbnsfp$ensemble$CADD$score              else NULL)
    dann_sc    <- safe_sc(if (dbnsfp$has_data) dbnsfp$ensemble$DANN$score              else NULL)
    # AlphaMissense score: prefer MyVariant (dbnsfp), fall back to AlphaFold CSV exact match
    am_sc <- {
      raw <- safe_sc(if (dbnsfp$has_data) dbnsfp$pathogenicity$AlphaMissense$score else NULL)
      if (!is.na(raw)) raw else am_exact_score   # am_exact_score initialised to NA_real_ above
    }

    # Helper: highest PP3 level seen so far. The level number equals the points
    # the tag awards, so a comparison like pp3_level(acmg_tags) < 2L reads as
    # "nothing has yet given 2 points or more".
    pp3_level <- function(tags) {
      if (isTRUE(any(tags == "PP3_strong")))        return(4L)
      if (isTRUE(any(tags == "PP3_moderate_plus"))) return(3L)
      if (isTRUE(any(tags == "PP3_moderate")))      return(2L)
      if (isTRUE(any(tags == "PP3")))               return(1L)
      return(0L)
    }
    # The 3-point rung is gated: it changes classifications, so it is measured
    # before it is adopted. With it off, a score that falls in a 3-point interval
    # is awarded the moderate tag below it, which is what the engine did before.
    .pp3_3pt <- isTRUE(getOption("varviz.pp3_3pt", FALSE))
    add_pp3 <- function(level) {
      if (identical(as.character(level), "3") && !.pp3_3pt) level <- "2"
      tag <- c("1" = "PP3", "2" = "PP3_moderate",
               "3" = "PP3_moderate_plus", "4" = "PP3_strong")[as.character(level)]
      acmg_tags <<- unique(c(acmg_tags[!grepl("^PP3", acmg_tags)], tag))
    }

    .revel_only <- isTRUE(getOption("varviz.pp3_revel_only", FALSE))
    # 1. REVEL — best single calibrated predictor (Pejaver 2022 Table 2)
    if (!is.na(revel_sc)) {
      if      (revel_sc >= 0.932) add_pp3("4")
      else if (revel_sc >= 0.879) add_pp3("3")
      else if (revel_sc >= 0.773) add_pp3("2")
      else if (revel_sc >= 0.644) add_pp3("1")
    }
    # REVEL-only mode: CADD only when REVEL is missing (Pejaver 2022 Table 2:
    # Moderate >= 28.1, Supporting [25.3, 28.1); no Strong interval).
    if (.revel_only && is.na(revel_sc) && !is.na(cadd_sc)) {
      if (cadd_sc >= 28.1) add_pp3("2") else if (cadd_sc >= 25.3) add_pp3("1")
    }

    # 2. MetaSVM / MetaLR / MetaRNN — consensus meta-predictors
    # A 2-of-3 meta-predictor agreement raises PP3 to moderate when a calibrated
    # predictor (REVEL >= 0.644 or CADD >= 28.1) corroborates; without that
    # corroboration it is capped at supporting regardless of the meta count.
    #
    # This branch is a consensus rule, and Pejaver et al. 2022 name the ACMG/AMP
    # recommendations requiring consensus of multiple predictors as lacking
    # quantitative support, calibrating each of thirteen tools individually
    # instead. The branch predates that calibration and is retained pending the
    # ablation that measures what it contributes; options(varviz.pp3_meta_consensus
    # = FALSE) disables it so the contribution can be measured with everything
    # else held constant. Nothing else reads this option.
    meta_dam <- sum(c(
      isTRUE(!is.na(metasvm_pd) && grepl("^[Dd]", metasvm_pd)),
      isTRUE(!is.na(metalr_pd)  && grepl("^[Dd]", metalr_pd)),
      isTRUE(!is.na(metarnn_pd) && grepl("^[Dd]", metarnn_pd))
    ))
    calibrated_sc <- isTRUE((!is.na(revel_sc) && revel_sc >= 0.644) ||
                             (!is.na(cadd_sc)  && cadd_sc  >= 28.1))
    .meta_ok <- !identical(getOption("varviz.pp3_meta_consensus", TRUE), FALSE)
    if (.revel_only) NULL else if (.meta_ok && meta_dam >= 2 && calibrated_sc  && pp3_level(acmg_tags) < 2L) add_pp3("2") else if (meta_dam >= 1                   && pp3_level(acmg_tags) < 1L) add_pp3("1")

    # 3. CADD (Pejaver 2022: ≥ 28.1 = supporting; ≥ 35 = moderate)
    if (!.revel_only && !is.na(cadd_sc)) {
      # options(varviz.cadd_pejaver = TRUE): Pejaver 2022 Table 2 intervals
      # (Moderate >= 28.1, Supporting [25.3, 28.1), no Strong) in place of 35 / 28.1.
      .cmod <- if (isTRUE(getOption("varviz.cadd_pejaver", FALSE))) 28.1 else 35
      .csup <- if (isTRUE(getOption("varviz.cadd_pejaver", FALSE))) 25.3 else 28.1
      if      (cadd_sc >= .cmod && pp3_level(acmg_tags) < 2L) add_pp3("2") else if (cadd_sc >= .csup && pp3_level(acmg_tags) < 1L) add_pp3("1")
    }

    # 4. DANN (≥ 0.96 = supporting)
    if (!.revel_only && !is.na(dann_sc) && dann_sc >= 0.96 && pp3_level(acmg_tags) < 1L) add_pp3("1")

    # 5. AlphaMissense.
    # Bergquist et al. 2025 (Genet Med 27:101402, ClinGen SVI Working Group)
    # calibrated AlphaMissense by the same local posterior method as Pejaver 2022.
    # Their intervals are supporting 0.792-0.905, moderate 0.906-0.971,
    # +3 0.972-0.989, strong >=0.990; the developer threshold of 0.564 falls
    # inside their indeterminate interval of 0.170-0.791.
    #
    # Default (varviz.am_hybrid = TRUE): the calibrated thresholds with a
    # corroboration requirement.
    #   - No other tool has given PP3: AlphaMissense awards supporting only, at
    #     AM_PP3_SUPPORTING (0.792; option varviz.am_pp3_supporting).
    #   - Another tool has given PP3: the calibrated rungs at moderate and above
    #     may raise that level. A raise that carries the variant into Pathogenic
    #     is undone later (varviz.am_cap_pathogenic).
    # The requirement exists because the calibrated ladder applied alone fires
    # mostly where AlphaMissense is the only tool with a score, on variants
    # ClinVar has never reviewed, so its added calls cannot be checked.
    #
    # Non-default branches, kept for sensitivity runs:
    #   varviz.am_hybrid = FALSE, varviz.am_calibrated = TRUE: the calibrated
    #     ladder without corroboration. With varviz.am_no_override = TRUE it
    #     speaks only when no other tool has given PP3.
    #   varviz.am_hybrid = FALSE, varviz.am_calibrated = FALSE: the pre-1.2.1
    #     rule, supporting at the developer threshold of 0.564, last resort only.
    .am_raised_from <- NA_integer_
    if (!.revel_only && !is.na(am_sc)) {
      .am_cal    <- isTRUE(getOption("varviz.am_calibrated", FALSE))
      .am_defer  <- isTRUE(getOption("varviz.am_no_override", FALSE))
      # Default since 1.2.1. Set FALSE to restore the pre-1.2.1 behaviour, in
      # which AlphaMissense could only award supporting and only as a last resort.
      .am_hybrid <- isTRUE(getOption("varviz.am_hybrid", TRUE))
      if (.am_hybrid) {
        if (pp3_level(acmg_tags) == 0L) {
          if (am_sc >= getOption("varviz.am_pp3_supporting", AM_PP3_SUPPORTING))
            add_pp3("1")
        } else {
          # Remember what another tool had assigned, so a raise that turns out to
          # be the evidence carrying the variant into Pathogenic can be undone.
          .lvl0 <- pp3_level(acmg_tags)
          if      (am_sc >= 0.990 && pp3_level(acmg_tags) < 4L) add_pp3("4")
          else if (am_sc >= 0.972 && pp3_level(acmg_tags) < 3L) add_pp3("3")
          else if (am_sc >= 0.906 && pp3_level(acmg_tags) < 2L) add_pp3("2")
          # `<-`, not `<<-`: the marker is declared in this same function, and
          # `<<-` would skip that binding and write to the enclosing environment,
          # leaving the local NA and the cap below permanently inert.
          if (pp3_level(acmg_tags) > .lvl0) .am_raised_from <- .lvl0
        }
      } else if (.am_cal) {
        if (!.am_defer || pp3_level(acmg_tags) == 0L) {
          if      (am_sc >= 0.990 && pp3_level(acmg_tags) < 4L) add_pp3("4")
          else if (am_sc >= 0.972 && pp3_level(acmg_tags) < 3L) add_pp3("3")
          else if (am_sc >= 0.906 && pp3_level(acmg_tags) < 2L) add_pp3("2")
          else if (am_sc >= 0.792 && pp3_level(acmg_tags) < 1L) add_pp3("1")
        }
      } else {
        if (am_sc >= 0.564 && pp3_level(acmg_tags) < 1L) add_pp3("1")
      }
    }

    # ── PS3 / BS3: Functional evidence ───────────────────────────────────────
    # PS3: well-established functional studies show damaging effect (+4 pts, Strong Pathogenic)
    # BS3: well-established functional studies show no damaging effect (-4 pts, Strong Benign)
    #
    # Ideal: direct DMS (deep mutational scanning) functional scores for the gene under study.
    # For PPP2R5C and related B56 subunit genes, saturation mutagenesis data would provide At near-saturation DMS coverage, each
    # variant has an experimentally measured functional score that maps directly to PS3/BS3.
    # VarViz does not yet ingest DMS data tables, so these criteria cannot fire from
    # experimental data. This is the core limitation identified for PPP2R5C analysis.
    #
    # Proxy tier (interim, lower confidence): AlphaMissense structural predictions.
    # AlphaMissense pathogenicity > 0.90 with REVEL >= 0.773 provides convergent structural +
    # evolutionary evidence approaching functional-study-level confidence for some variants,
    # but this is NOT equivalent to experimentally measured DMS scores.
    # PS3_supporting (not full PS3) is awarded; add a note in the comment.
    # BS3_supporting: AM < 0.10 with REVEL <= 0.290 — benign structural + computational.
    #
    # When DMS data are integrated, replace this block with direct Pd-score thresholds:
    #   PS3       : Pd >= 0.90  (damaging, high confidence)
    #   PS3_moderate: Pd >= 0.75
    #   BS3       : Pd <= 0.10  (functional, high confidence)
    #   BS3_supporting: Pd <= 0.25
    ps3_proxy_fired <- FALSE
    bs3_proxy_fired <- FALSE
    if (!bs1_fires && !ba1_fires) {
      am_high <- isTRUE(!is.na(am_sc) && am_sc >= 0.90)
      am_low  <- isTRUE(!is.na(am_sc) && am_sc <= 0.10)
      revel_dam  <- isTRUE(!is.na(revel_sc) && revel_sc >= 0.773)
      revel_ben  <- isTRUE(!is.na(revel_sc) && revel_sc <= 0.290)
      # The proxy exists only because experimental functional data is absent.
      # When UniProt reports published mutagenesis at this residue, real
      # PS3_supporting already fires through the PTM_ACMG channel — applying the
      # proxy on top would count the same functional-evidence slot twice.
      if (am_high && revel_dam && nchar(uniprot_mutagen) == 0) {
        # Convergent structural + ensemble evidence. Noted in the narrative
        # only: two in-silico predictors are one evidence line (PP3), so this
        # no longer upgrades PP3 to Strong as a "PS3 proxy". PP3 strength is
        # set solely by the Pejaver 2022 calibrated thresholds above.
        #
        # options(varviz.pp3_ps3_proxy = TRUE) restores the retired upgrade so
        # its effect can be measured on the current engine. Default FALSE; the
        # shipped configuration never applies it.
        if (isTRUE(getOption("varviz.pp3_ps3_proxy", FALSE)) &&
            pp3_level(acmg_tags) < 4L) add_pp3("4")
        ps3_proxy_fired <- TRUE
      } else if (am_low && revel_ben) {
        # Convergent benign structural + ensemble evidence — BS3_supporting proxy
        # Flag for comment generation; does not add a new ACMG tag at this time
        bs3_proxy_fired <- TRUE
      }
    }

    # ── Pre-compute BP4 votes BEFORE conservation gate ───────────────────────
    # BP4 votes must be tallied here so the conservation gate can check whether
    # benign predictors are contradicting pathogenic conservation evidence.
    # Actual BP4 tag assignment happens after conservation (see below).
    # AlphaMissense benign cut: 0.34 is the developer's ambiguous boundary; the
    # Bergquist 2025 calibration puts BP4 supporting at <= 0.169 and leaves
    # 0.170-0.791 indeterminate. Tied to the same option as the PP3 side so a
    # run cannot use a calibrated pathogenic ladder with an uncalibrated benign cut.
    # Hybrid deliberately leaves this at the developer cut: BP4 moved only 105
    # variants under the full calibration, so the benign side is untested here.
    # The default here must match the PP3 side's read of the same option above,
    # which defaults to TRUE. It used to default to FALSE, so a caller that set
    # only varviz.am_calibrated scored PP3 off the hybrid ladder (supporting at
    # the developer threshold) while taking the benign cut from the calibrated
    # one. No shipped run reached it, because the harness sets both flags, but
    # the pairing was incoherent and reachable.
    .am_bp4_cut <- if (isTRUE(getOption("varviz.am_calibrated", FALSE)) &&
                       !isTRUE(getOption("varviz.am_hybrid", TRUE))) 0.169 else 0.34
    bp4_votes <- sum(c(
      isTRUE(!is.na(revel_sc)   && revel_sc   <= 0.290),
      isTRUE(!is.na(metasvm_pd) && grepl("^[Tt]", metasvm_pd)),
      isTRUE(!is.na(metalr_pd)  && grepl("^[Tt]", metalr_pd)),
      isTRUE(!is.na(metarnn_pd) && grepl("^[Tt]", metarnn_pd)),
      isTRUE(!is.na(cadd_sc)    && cadd_sc    < 15),
      isTRUE(!is.na(dann_sc)    && dann_sc    < 0.5),
      isTRUE(!is.na(am_sc)      && am_sc      <= .am_bp4_cut)
    ))
    benign_predictors_active <- bp4_votes >= 2   # would BP4 fire?

    # 6. Conservation scores — independent evidence stream
    # Per Pejaver 2022 + ClinGen SVI guidance:
    #
    # Upgrade PP3→PP3_moderate:
    #   Requires ≥2 conservation tools AND calibrated seq predictor (REVEL ≥ 0.644
    #   or CADD ≥ 28.1) already fired PP3. Conservation corroborates, does NOT lead.
    #
    # Add PP3 supporting:
    #   Requires ≥1 conservation hit AND benign predictors are NOT contradicting
    #   (i.e. BP4 would not fire). If predictors call benign, conservation is
    #   overridden — conflicting computational signals cancel out.
    #
    # PP3_strong via conservation: NOT allowed (requires REVEL ≥ 0.932 alone).
    cs_grade_cons <- { cg <- suppressWarnings(as.integer(consurf_grade)); if (length(cg)==0) NA_integer_ else cg[1] }
    phylop_pp3    <- safe_sc(if (dbnsfp$has_data) dbnsfp$conservation$PhyloP_100V    else NA_real_)
    phastcons_pp3 <- safe_sc(if (dbnsfp$has_data) dbnsfp$conservation$PhastCons_100V else NA_real_)
    gerp_pp3      <- safe_sc(if (dbnsfp$has_data) dbnsfp$conservation$GERP_RS        else NA_real_)
    scorecons_pp3 <- { sv <- suppressWarnings(as.numeric(scorecons_val)); if (length(sv)==0) NA_real_ else sv[1] }

    n_cons_hits <- sum(c(
      isTRUE(!is.na(cs_grade_cons)  && cs_grade_cons  >= 8),
      isTRUE(!is.na(phylop_pp3)     && phylop_pp3      > 4.0),
      isTRUE(!is.na(phastcons_pp3)  && phastcons_pp3   > 0.9),
      isTRUE(!is.na(gerp_pp3)       && gerp_pp3        > 4.4),
      isTRUE(!is.na(scorecons_pp3)  && scorecons_pp3   > 0.8)
    ))

    calibrated_seq_fired <- calibrated_sc
    if (.revel_only) NULL else if (n_cons_hits >= 2 && calibrated_seq_fired && pp3_level(acmg_tags) < 2L &&
        !cons_used_for_pm1) {
      # ≥2 conservation + calibrated predictor → upgrade to moderate
      # Suppressed if conservation already spent on PM1_strong (double-dipping)
      add_pp3("2")
    } else if (n_cons_hits >= 1 && !benign_predictors_active && pp3_level(acmg_tags) < 1L &&
               !cons_used_for_pm1) {
      # ≥1 conservation, benign predictors silent → add supporting PP3
      # Suppressed if same conservation signal already contributed to PM1_strong
      add_pp3("1")
    }
    # If n_cons_hits >= 1 BUT benign_predictors_active: conflicting computational
    # signals — conservation says conserved, predictors say benign. Neither PP3
    # nor BP4 fires from conservation in this case. The predictor-based BP4 will
    # be handled below (PP3 vs BP4 mutual exclusion step).

    # BP1: Missense in gene where ONLY truncating variants cause disease
    # Cannot auto-assess without gene-level LOF mechanism knowledge — not implemented

    # BP3: In-frame indel in repeat region (no known function)
    if (grepl("del|ins|dup", mut_str) && !grepl("fs|frameshift", mut_str)) {
      in_repeat <- FALSE
      if (!is.null(uniprot_data) && is.data.frame(uniprot_data) && nrow(uniprot_data) > 0 &&
          "type" %in% colnames(uniprot_data)) {
        rep_rows <- uniprot_data[uniprot_data$type == "repeat" &
                                   !is.na(uniprot_data$start) & !is.na(uniprot_data$end) &
                                   uniprot_data$start <= cpos & uniprot_data$end >= cpos, , drop = FALSE]
        in_repeat <- nrow(rep_rows) > 0
      }
      if (in_repeat) acmg_tags <- c(acmg_tags, "BP3")
    }

    # ── PP3 vs BP4 mutual exclusion (InterVar conflict resolution) ────────────
    # PP3 and BP4 represent opposing computational verdicts and CANNOT co-exist.
    # Precedence rule (strongest evidence wins):
    #
    #   PP3_strong  fired → PP3 wins unconditionally; BP4 suppressed
    #   PP3_moderate fired → PP3 wins; BP4 suppressed
    #   PP3         fired → PP3 wins; BP4 suppressed
    #   PP3 not fired AND bp4_votes ≥ 2 → BP4 added
    #   PP3 not fired AND bp4_votes < 2 → neither fires
    #
    # This prevents the misleading tag list PP3+BP4 with net 0 pts.
    pp3_active <- isTRUE(any(grepl("^PP3", acmg_tags)))
    if (.revel_only) {
      # Graded BP4, Pejaver 2022 Table 2. REVEL: Supporting (0.183, 0.290],
      # Moderate (0.016, 0.183], Strong <= 0.016 (Very Strong <= 0.003 is
      # scored as Strong). CADD when REVEL missing: Supporting (17.3, 22.7],
      # Moderate (0.15, 17.3], Strong <= 0.15 — CADD benign column read from
      # the PMC table, alignment flagged as hard to read; recheck vs the PDF.
      if (!pp3_active) {
        .bp4 <- if (!is.na(revel_sc)) {
          if (revel_sc <= 0.016) "BP4_strong" else if (revel_sc <= 0.183) "BP4_moderate" else if (revel_sc <= 0.290) "BP4" else NA
        } else if (!is.na(cadd_sc)) {
          if (cadd_sc <= 0.15) "BP4_strong" else if (cadd_sc <= 17.3) "BP4_moderate" else if (cadd_sc <= 22.7) "BP4" else NA
        } else NA
        if (!is.na(.bp4)) acmg_tags <- c(acmg_tags, .bp4)
      }
    } else if (!pp3_active && bp4_votes >= 2) {
      acmg_tags <- c(acmg_tags, "BP4")
    }
    # pp3_active + bp4_votes ≥ 2 → PP3 wins, BP4 silently discarded

    # BA1: gnomAD AF > 5% — standalone Benign (Richards 2015 ACMG rule 2a)
    # This criterion alone is sufficient for Benign classification.
    # Remove ALL pathogenic tags; BA1 takes precedence.
    if (ba1_fires) {
      acmg_tags <- c(acmg_tags, "BA1")
      acmg_tags <- acmg_tags[!acmg_tags %in% c(
        "PM1", "PM1_strong", "PM2", "PM4", "PM5",
        "PP2", "PP3", "PP3_moderate", "PP3_strong", "PS1", "PS1_moderate", "PS1_supporting",
        "PM5_supporting", "PP5", "PP3_moderate_plus", "PM5_strong"
      )]
    }

    # BS1: Allele frequency greater than expected for disorder (gnomAD AF 1–5%)
    # Note: variants with AF > 5% are already BA1; BS1 is the 1–5% range.
    # Also remove pathogenic moderate/supporting tags — a common variant cannot be PM/PP.
    if (bs1_fires && !ba1_fires) {
      acmg_tags <- c(acmg_tags, "BS1")
      acmg_tags <- acmg_tags[!acmg_tags %in% c("PM1", "PM1_strong", "PP2", "PP3", "PP3_moderate", "PP3_strong", "PM5", "PS1", "PS1_moderate", "PS1_supporting", "PM5_supporting", "PP5", "PP3_moderate_plus", "PM5_strong")]
    }

    if (bs1_sup_fires && !bs1_fires && !ba1_fires) acmg_tags <- c(acmg_tags, "BS1_supporting")

    # BS2: Observed in unaffected adults (gnomAD homozygotes > 0, or AF > 5% as proxy)
    # Independent of BS1/BA1 — evaluates carrier observation in healthy population.
    if (bs2_fires) {
      acmg_tags <- c(acmg_tags, "BS2")
    }

    # BP6 was retired alongside PP5 and is likewise no longer emitted. Nothing
    # downstream consumes this flag today; it is kept next to its PP5 counterpart
    # so the pair of retired criteria stays visible as one decision, and so a
    # future benign-side rule has the condition already written and tested.
    clinvar_reports_benign <- (clinvar_match_type == "exact" &&
        nchar(clinvar_sig) > 0 &&
        grepl("benign", clinvar_sig, ignore.case = TRUE) &&
        !grepl("pathogenic|conflicting", clinvar_sig, ignore.case = TRUE) &&
        !ps1_fired)

    # BP7: Synonymous variant with no predicted splice impact
    # Detect from variant name: same ref and alt AA (e.g. p.Pro72Pro)
    syn_match <- regmatches(mut, regexec("^p\\.([A-Z][a-z]{0,2})(\\d+)([A-Z][a-z]{0,2})$", mut))[[1]]
    if (length(syn_match) == 4) {
      ref_aa_bp7 <- toupper(syn_match[2])   # full AA code, not first char
      alt_aa_bp7 <- toupper(syn_match[4])   # (Asn/Asp both start "A" — first-char compare mis-fires BP7)
      if (ref_aa_bp7 == alt_aa_bp7) acmg_tags <- c(acmg_tags, "BP7")
    }

    # BP1: Missense variant in gene where missense is NOT a common disease mechanism
    # Triggered by GeVIR_pct > 75 — gene accumulates missense variants freely in gnomAD
    # population, indicating missense variation is generally tolerated.
    # Suppressed when:
    #   - BA1/BS1 already fire (frequency evidence supersedes mechanism evidence)
    #   - PS1 fired (ClinVar confirms pathogenic at this exact position)
    #   - ClinVar reports this exact substitution pathogenic (contradicts BP1).
    #     This used to test for the PP5 tag; PP5 is no longer emitted, so it
    #     reads the flag the same condition now sets.
    #   - ClinGen validity is Definitive/Strong (missense IS established mechanism)
    if (bp1_gene_applies &&
        !ba1_fires && !bs1_fires &&
        !any(c("PS1","PS1_moderate","PS1_supporting") %in% acmg_tags) &&
        !isTRUE(clinvar_reports_pathogenic)) {
      acmg_tags <- c(acmg_tags, "BP1")
      message("[BP1] Fired for ", mut, " — GeVIR_pct=", round(gevir_pct, 1))
    }

    acmg_tags <- unique(acmg_tags)

    # The cap is decided per pass. Applying it once here and letting the blind
    # pass inherit the result withholds the raise from a pass that was never at
    # the Pathogenic boundary: HRAS p.G12S is Pathogenic under Pass-Full and
    # VUS-High under Pass-Blind, and a single application dropped the blind call
    # to VUS-Mid for a crossing that only happened in the other pass. Keep the
    # pre-cap PP3 tag so acmg_blind() can start from the unreverted evidence.
    if (isTRUE(getOption("varviz.vcep_scope", FALSE))) {
      .sc <- vcep_scope(acmg_tags, gene_name_for_api, pos, clinvar_data, pm5_pool_idx,
                        allow_path = !ba1_fires && !bs1_fires && !ps1_fired, mut = mut,
                        allow_pm1 = !ba1_fires && !bs1_fires)
      if (!identical(.sc$tags, acmg_tags))
        message("[VCEP scope] ", gene_name_for_api, " ", mut, ": ",
                paste(acmg_tags, collapse = ","), " -> ", paste(.sc$tags, collapse = ","))
      acmg_tags <- .sc$tags
      if (!is.null(.sc$pm1_pathway)) { pm1_pathway_val <- .sc$pm1_pathway; pm1_deriv_val <- .sc$pm1_deriv }
    }
    acmg_tags <- curated_rules(acmg_tags, gene_name_for_api, pos, revel_sc)
    acmg_tags <- vcep_cap(acmg_tags, gene_name_for_api)
    .am_pp3_precap <- {
      p <- acmg_tags[grepl("^PP3", acmg_tags)]
      if (length(p)) p[1] else ""
    }
    acmg_tags <- cap_am_pathogenic(acmg_tags, .am_raised_from)
    acmg_tags <- vcep_cap(acmg_tags, gene_name_for_api)  # AM revert may restore a level above the VCEP max
    .am_pp3_precap <- if (!is.na(.am_raised_from) &&
                          !identical(.am_pp3_precap,
                                     { p <- acmg_tags[grepl("^PP3", acmg_tags)]
                                       if (length(p)) p[1] else "" })) .am_pp3_precap else ""
    acmg_str <- if (length(acmg_tags) > 0) paste(acmg_tags, collapse = ", ") else ""
    
    # Serialize the full dbNSFP scores as JSON for the detail card rendering
    dbnsfp_json <- if (dbnsfp$has_data) {
      tryCatch(jsonlite::toJSON(dbnsfp, auto_unbox = TRUE, null = "null", na = "null"),
               error = function(e) "")
    } else ""
    
    # ── Generate ACMG clinical comment ────────────────────────────────────────
    acmg_comment <- generate_acmg_comment(
      acmg_tags_str   = acmg_str,
      gene             = highlight_df$gene[1],
      mut              = mut,
      gnomad_af        = gnomad_af,
      gnomad_ac        = gnomad_ac,
      gnomad_nhomalt   = gnomad_nhomalt,
      clinvar_sig      = clinvar_sig,
      clinvar_name     = clinvar_name,
      clinvar_vcv      = clinvar_vcv,
      clinvar_vcv_pos  = clinvar_vcv_pos,
      pm5_ref_name     = pm5_refs(clinvar_data, pm5_pool_idx)$name,
      pm5_ref_vcv      = pm5_refs(clinvar_data, pm5_pool_idx)$vcv,
      pm1_pathway      = pm1_pathway_val,
      clinvar_trait    = clinvar_trait,
      clinvar_match_type = clinvar_match_type,
      domain           = domain,
      pp2_applies      = pp2_applies,
      revel_score      = if (dbnsfp$has_data) dbnsfp$ensemble$REVEL$score else NA,
      am_score         = if (dbnsfp$has_data) dbnsfp$pathogenicity$AlphaMissense$score else NA,
      cadd_score       = if (dbnsfp$has_data) dbnsfp$ensemble$CADD$score else NA,
      metasvm_v        = if (dbnsfp$has_data) dbnsfp$ensemble$MetaSVM$pred else "",
      phylop_val       = if (dbnsfp$has_data) dbnsfp$conservation$PhyloP_100V else NA,
      phastcons_val    = if (dbnsfp$has_data) dbnsfp$conservation$PhastCons_100V else NA,
      gerp_val         = if (dbnsfp$has_data) dbnsfp$conservation$GERP_RS else NA,
      consurf_grade    = consurf_grade,
      variant_pos      = pos,
      clingen_class    = clingen_class,
      clingen_disease  = if (!is.null(clingen_validity$disease))  clingen_validity$disease  else "",
      clingen_moi      = if (!is.null(clingen_validity$moi))      clingen_validity$moi      else "",
      ps3_proxy        = ps3_proxy_fired,
      bs3_proxy        = bs3_proxy_fired,
      gevir_gene_pct   = gevir_pct,
      uniprot_site     = uniprot_site_desc,
      ptm_note         = ptm_info,
      clinvar_stars    = clinvar_stars
    )

    data.frame(
      Variant = mut,
      Position = pos,
      GeVIR_Gene_Pct = if (!is.na(gevir_pct)) round(gevir_pct, 1) else "",
      pLDDT = ifelse(is.na(plddt_val), "", round(plddt_val, 1)),
      pLDDT_Category = plddt_cat,
      AF_Mean_Pathogenicity = ifelse(is.na(af_mean_path), "", af_mean_path),
      AF_Path_Category = af_path_cat,
      gnomAD_AF = ifelse(is.na(gnomad_af), "", gnomad_af),
      gnomAD_AC = ifelse(is.na(gnomad_ac), "", gnomad_ac),
      gnomAD_Match = if (exists("gnomad_match_type")) gnomad_match_type else "",
      gnomAD_Filter = gnomad_filter,
      gnomAD_Nhomalt = ifelse(is.na(gnomad_nhomalt), "", as.integer(gnomad_nhomalt)),
      Density_gnomAD = ifelse(is.na(gnomad_dens_val), "", signif(gnomad_dens_val, 4)),
      Density_ClinVar = ifelse(is.na(clinvar_dens_val), "", signif(clinvar_dens_val, 4)),
      Density_Dominant = dens_dominant,
      ClinVar = clinvar_sig,
      ClinVar_Stars = clinvar_stars,
      ClinVar_Own_Class = own_cv$tier,
      ClinVar_Own_Stars = ifelse(is.na(own_cv$stars), "", own_cv$stars),
      ClinVar_Own_VCV = own_cv$vcv,
      ClinVar_Name = clinvar_name,
      ClinVar_VCV = clinvar_vcv,
      ClinVar_VCV_Pos = clinvar_vcv_pos,
      RSID = rsid_val,
      # Cleaned at the boundary, not only in the narrative comment: clean_trait()
      # existed but was applied to the comment text alone, so the raw value still
      # reached the variant card, the evidence card and the export.
      ClinVar_Trait = clean_trait(clinvar_trait, gene_name_for_api),
      ClinVar_Match = clinvar_match_type,
      Domain = domain,
      CCRS = in_ccrs,
      ScoreCons = scorecons_val,
      PTM = ptm_info,
      PTM_ACMG = ptm_acmg,
      PTM_Strength = ptm_strength,
      UniProt_Site = uniprot_site_desc,
      ConSurf_Score = consurf_score_val,
      ConSurf_Grade = consurf_grade,
      ConSurf_Burial = consurf_burial,
      # ── Group 1: Pathogenicity ──
      SIFT_Score = sift$s, SIFT_V = sift$v,
      PP2_HDIV_Score = pp2_hdiv$s, PP2_HDIV_V = pp2_hdiv$v,
      PP2_HVAR_Score = pp2_hvar$s, PP2_HVAR_V = pp2_hvar$v,
      LRT_Score = lrt$s, LRT_V = lrt$v,
      FATHMM_Score = fathmm$s, FATHMM_V = fathmm$v,
      PROVEAN_Score = provean$s, PROVEAN_V = provean$v,
      MutTaster_Score = mt$s, MutTaster_V = mt$v,
      # ── Group 2: Ensemble ──
      REVEL_Score = revel$s, REVEL_V = revel$v,
      MetaSVM_Score = metasvm$s, MetaSVM_V = metasvm$v,
      MetaLR_Score = metalr$s, MetaLR_V = metalr$v,
      MetaRNN_Score = metarnn$s, MetaRNN_V = metarnn$v,
      CADD_Score = cadd$s, CADD_V = cadd$v,
      DANN_Score = dann$s, DANN_V = dann$v,
      AM_Score  = if (!is.na(am_exact_score)) round(am_exact_score, 4) else am$s,
      AM_V      = if (!is.na(am_exact_class)) am_exact_class  else am$v,
      # nzchar, not !is.na: sv() returns s = "" for an absent score and is.na("")
      # is FALSE, so the old guard attributed a source that supplied nothing to
      # 10,570 of 90,701 rows in ps_am792_v123_final.
      AM_Source = if (!is.na(am_exact_score)) "AlphaFold" else if (!is.na(am$s) && nzchar(am$s)) "MyVariant" else NA_character_,
      dbscSNV_ADA = dbscsnv_ada_sv$s,
      dbscSNV_RF  = dbscsnv_rf_sv$s,
      # ── Group 3: Conservation ──
      GERP_RS = gerp_rs,
      PhyloP_100V = phylop100,
      PhyloP_470M = phylop30,
      PhastCons = phastcons,
      # ── Group 4: Population ──
      Pop_gnomAD = pop_gnomad,
      Pop_AFR = pop_afr,
      Pop_NFE = pop_nfe,
      Pop_EAS = pop_eas,
      Pop_SAS = pop_sas,
      Pop_FIN = pop_fin,
      Pop_1KG = pop_1kg,
      Pop_ExAC = pop_exac,
      # ── ACMG + Comment + JSON ──
      ACMG_Tags = acmg_str,
      ACMG_PM1_Pathway = pm1_pathway_val,
      ACMG_AM_PP3_Precap = .am_pp3_precap,
      ACMG_AM_Raised_From = if (is.na(.am_raised_from)) "" else as.character(.am_raised_from),
      # Inputs the PP3/BP4 rules read that no other column carries exactly: the
      # scores before display rounding, whether conservation was already spent on
      # PM1, and the mutagenesis text that blocks the PS3 proxy. They let a stored
      # table be re-scored under another PP3 setting without re-fetching. The app
      # does not display them. The seven Raw_* scores repeat displayed scores at
      # full precision and are left out of the app TSV export; the two flags are
      # exported. They move no call.
      ACMG_Cons_Used_PM1 = isTRUE(cons_used_for_pm1),
      UniProt_Mutagenesis = uniprot_mutagen,
      Raw_REVEL = revel_sc, Raw_CADD = cadd_sc, Raw_DANN = dann_sc, Raw_AM = am_sc,
      Raw_PhyloP_100V = phylop_pp3, Raw_PhastCons = phastcons_pp3, Raw_GERP_RS = gerp_pp3,
      PM1_Derivation   = pm1_deriv_val,
      MDS_Score = if (exists("mds_val") && !is.na(mds_val)) round(mds_val, 2) else NA_real_,
      Comment = acmg_comment,
      dbNSFP_JSON = as.character(dbnsfp_json),
      # ── Session analysis parameters (same for all variants in run) ──
      Analysis_Inheritance = inh_param,
      Analysis_Cutoff_Method = cutoff_method,
      Analysis_PM2_Threshold = signif(pm2_thresh, 4),
      Analysis_BS1_Threshold = bs1_thresh,
      Freq_Basis = freq_basis_val,
      Freq_AF = ifelse(is.na(freq_af_val), "", signif(freq_af_val, 4)),
      Freq_GrpmaxFAF = ifelse(is.na(freq_faf_val), "", signif(freq_faf_val, 4)),
      Analysis_AF_Cutoff = ifelse(!is.null(af_cutoff) && !is.na(af_cutoff), signif(as.numeric(af_cutoff), 4), ""),
      Analysis_AC_Cutoff = ifelse(!is.null(ac_cutoff) && !is.na(ac_cutoff), as.integer(ac_cutoff), ""),
      Analysis_Prevalence = paste0("1 in ", prevalence_1_in_n),
      Analysis_Allelic_Het = allelic_het,
      Analysis_Genetic_Het = genetic_het,
      Analysis_Penetrance = penetrance,
      Analysis_Pop_Size = pop_size,
      Analysis_CI = conf_interval,
      ClinGen_Disease = clingen_disease_param,
      ClinGen_MOI = clingen_moi_param,
      ClinGen_Class = clingen_class,
      ConSurf_File = consurf_file_name,
      stringsAsFactors = FALSE
    )
  })
  
  rows <- rows[!sapply(rows, is.null)]
  if (length(rows) == 0) return(NULL)
  do.call(rbind, rows)
}


shinyServer(function(input, output, session) {
  
  # Serve static files (help.html) from app directory
  addResourcePath("static", getwd())
  session$onFlushed(function() {
    # Load choices server-side (fast — just the gene name list).
    # Do NOT pre-select a default gene: selecting "TP53" here immediately triggers
    # all downstream eventReactives (gnomAD, ClinVar, AlphaFold CSV download, etc.)
    # which makes every session cold-start slow regardless of what the user wants.
    # The user picks a gene, then presses Go — nothing heavy runs before that.
    updateSelectizeInput(session, "gene_name", choices = gene_list,
                         selected = "CASR", server = TRUE,
                         options = list(placeholder = "Type or select a gene..."))
  }, once = TRUE)
  
  # ── Variant file upload -> populate text area ──────────────────────────
  observeEvent(input$variant_file, {
    req(input$variant_file)
    tryCatch({
      lines <- readLines(input$variant_file$datapath)
      lines <- trimws(lines[nchar(trimws(lines)) > 0])
      all_vars <- unlist(strsplit(paste(lines, collapse = ","), "[,\n\r]+"))
      all_vars <- trimws(all_vars[nchar(trimws(all_vars)) > 0])
      all_vars <- ifelse(grepl("^p\\.", all_vars, ignore.case = TRUE),
                         all_vars, paste0("p.", all_vars))
      updateTextAreaInput(session, "variants", value = paste(all_vars, collapse = ", "))
      message("[VariantFile] Loaded ", length(all_vars), " variants from: ", input$variant_file$name)
    }, error = function(e) {
      message("[VariantFile] Error: ", e$message)
    })
  })
  
  observeEvent(input$launchApp,  { updateTabsetPanel(session, "nav", selected = "Protein View") })
  observeEvent(input$launchApp2, { updateTabsetPanel(session, "nav", selected = "Protein View") })
  
  # Advanced section now integrated into Calculate AF / AC Filter panels
  
    # consurf_state: tracks fetch status for UI status panel
    # Values: "idle" | "loading" | list(status="ok", source, pdb_id, chain, resolution)
    #       | list(status="absent", uid) | list(status="file_ok", rows)
    #       | list(status="file_error", msg)
    consurf_state <- reactiveVal("idle")

    # parse_consurf_file: shared parser for both file upload and auto-fetch
    # Handles real ConSurf grades files which use TAB separators with a blank
    # column between SCORE and COLOR, and variable column positions for B/E.
    # Strategy: find the header row, map column NAMES to indices, then extract
    # by name rather than fixed position so blank/extra columns don't break it.
  parse_consurf_file <- function(lines) {
    # Find header line — matches " POS", "#POS", "# POS", "\tPOS" etc.
    # POSIX [:space:] works in base R grep without perl=TRUE
    header_index <- grep("^[[:space:]#]*POS\\b", lines)[1]
    if (is.na(header_index)) stop("Header line with POS column not found.")

    # Strip leading whitespace/# from header, split on TAB
    header_raw  <- gsub("^[#[:space:]]+", "", lines[header_index])
    hdr_cols    <- trimws(strsplit(header_raw, "\\t")[[1]])

    # Locate the columns we need by name
    pos_col   <- which(hdr_cols == "POS")[1]
    seq_col   <- which(hdr_cols == "SEQ")[1]
    score_col <- which(hdr_cols == "SCORE")[1]
    color_col <- which(hdr_cols == "COLOR")[1]
    be_col    <- which(hdr_cols %in% c("B/E", "BE"))[1]
    if (any(is.na(c(pos_col, seq_col, score_col, color_col))))
      stop("Required columns (POS, SEQ, SCORE, COLOR) not all found in header.")

    # Data lines: skip the units row (contains "normalized") and blank/comment lines
    data_lines <- lines[(header_index + 1):length(lines)]
    data_lines <- data_lines[!grepl("normalized|^[[:space:]]*#|^[[:space:]]*$", data_lines)]
    if (length(data_lines) == 0) stop("No data lines found after header.")

    # Parse each data row by TAB — extract by column index
    safe_col <- function(row, idx) {
      if (is.na(idx) || length(row) < idx) NA_character_ else row[idx]
    }
    rows <- lapply(data_lines, function(line) {
      row <- strsplit(line, "\\t")[[1]]
      c(safe_col(row, pos_col),
        safe_col(row, seq_col),
        safe_col(row, score_col),
        safe_col(row, color_col),
        safe_col(row, be_col))
    })
    rows <- rows[sapply(rows, function(r) !is.na(r[1]) && nchar(trimws(r[1])) > 0)]
    if (length(rows) == 0) stop("No valid data rows extracted.")

    df <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
    colnames(df) <- c("POS", "SEQ", "SCORE", "COLOR", "BE")
    df$POS   <- suppressWarnings(as.integer(gsub("[^0-9]",     "", trimws(df$POS))))
    df$SEQ   <- gsub("[^A-Za-z]",                                  "", trimws(df$SEQ))
    df$SCORE <- suppressWarnings(as.numeric(gsub("[^0-9.\\-]", "", trimws(df$SCORE))))
    df$COLOR <- suppressWarnings(as.numeric(gsub("[^0-9.]",       "", trimws(df$COLOR))))
    df$BE    <- tolower(gsub("[^A-Za-z]",                          "", trimws(df$BE)))
    df[!is.na(df$POS) & !is.na(df$COLOR), ]
  }

  consurf_score <- reactive({
    # Depend on both Go button and file upload so uploading a ConSurf file
    # after Go is clicked immediately updates the plot without re-clicking Go
    if (input$goButton == 0) return(data.frame())
    input$consurf_file  # reactive dependency — invalidates when file changes
    consurf_state("idle")

    # Priority 1: user-uploaded file (explicit user choice always wins)
    if (!is.null(input$consurf_file)) {
      message("[ConSurf] Reading uploaded file: ", input$consurf_file$name)
      lines <- tryCatch(readLines(input$consurf_file$datapath),
                        error = function(e) { message("[ConSurf] File read error: ", e$message); NULL })
      if (!is.null(lines)) {
        df <- tryCatch(parse_consurf_file(lines),
                       error = function(e) { message("[ConSurf] Parse error: ", e$message); NULL })
        if (!is.null(df) && nrow(df) > 0) {
          message("[ConSurf] Loaded ", nrow(df), " residues from uploaded file")
          consurf_state(list(status = "file_ok", rows = nrow(df),
                             fname = input$consurf_file$name))
          return(df)
        }
      }
      consurf_state(list(status = "file_error",
                         msg = paste0("Could not parse '", input$consurf_file$name, "'")))
      return(data.frame())
    }

    # Priority 2: auto-fetch disabled — ConSurf track shows only when file is uploaded
    return(data.frame())
  })

  user_path_variants <- eventReactive(input$goButton, {
    # Read custom pathogenic positions file.
    # Accepts two formats:
    #   (a) p.notation variant names (p.Arg175His, one per line or TSV)
    #       -> numeric position extracted via extract_protein_position()
    #   (b) raw numeric positions (one per line or TSV V1 column)
    # Returns data.frame with column V1 containing numeric positions.
    if (!is.null(input$user_file)) {
      tryCatch({
        raw_lines <- readLines(input$user_file$datapath)
        raw_lines <- trimws(raw_lines[nchar(trimws(raw_lines)) > 0])
        # Detect p.notation format
        if (any(grepl("^p\\.", raw_lines, ignore.case = TRUE))) {
          # Extract numeric positions from p.notation strings
          positions <- sapply(raw_lines, extract_protein_position)
          positions <- as.numeric(positions[!is.na(positions)])
          message("[UserFile] Parsed ", length(positions), " p.notation variants -> positions")
        } else {
          # Try as TSV with numeric positions in first column
          df <- tryCatch(
            data.table::fread(input$user_file$datapath, sep = "\t", header = FALSE, quote = ""),
            error = function(e) NULL
          )
          positions <- if (!is.null(df) && nrow(df) > 0)
            suppressWarnings(as.numeric(df$V1))
          else as.numeric(raw_lines)
          positions <- positions[!is.na(positions)]
          message("[UserFile] Parsed ", length(positions), " numeric positions from TSV")
        }
        if (length(positions) == 0) return(data.frame())
        data.frame(V1 = positions)
      }, error = function(e) {
        message("[UserFile] Parse error: ", e$message)
        data.frame()
      })
    } else {
      data.frame()
    }
  })

  # Reset uploaded files when gene changes — ignoreInit=TRUE so startup
  # auto-selection of CASR does not wipe files uploaded before clicking Go
  observeEvent(input$gene_name, {
    req(!is.null(input$gene_name) && nchar(trimws(input$gene_name)) > 0)
    shinyjs::reset("consurf_file")
  }, ignoreInit = TRUE)
  observeEvent(input$gene_name, {
    req(!is.null(input$gene_name) && nchar(trimws(input$gene_name)) > 0)
    shinyjs::reset("user_file")
  }, ignoreInit = TRUE)

  # ── Gated opt-in PP3 override (session-only) ─────────────────────────────
  # calib_override, when set, replaces the Pejaver PP3 tag with the gene-
  # specific tier (from gene_calibration_live) in the ACMG tag path below.
  # Keyed to gene; clears whenever a different gene is queried so a stale
  # override never leaks onto an unrelated gene's call.
  calib_override <- reactiveVal(NULL)   # list(gene, predictor, min_sens) or NULL
                                        # threshold/tier are recomputed per row (LOO) in apply_calib_override

  observeEvent(input$gene_name, { calib_override(NULL) }, ignoreInit = TRUE)

  observeEvent(input$calib_apply, {
    req(input$gene_name, input$calib_pred)
    cal <- gene_calibration_live(as.character(input$gene_name),
                                  min_sens = input$calib_min_sens %||% 0.90)
    pred <- input$calib_pred
    p <- cal$predictors[[pred]]
    req(p, p$optimal)
    if (isTRUE(p$confident)) {
      calib_override(list(gene = as.character(input$gene_name), predictor = pred,
                          min_sens = input$calib_min_sens %||% 0.90))
    } else {
      showModal(modalDialog(
        title = "Low-confidence gene calibration",
        paste0("This gene has n=", p$n_pos, "/", p$n_neg,
               " per arm (< 20 per arm floor). Apply the gene-specific PP3 tier anyway?"),
        footer = tagList(modalButton("Cancel"),
                         actionButton("calib_confirm", "Apply anyway"))
      ))
    }
  })

  observeEvent(input$calib_confirm, {
    removeModal()
    req(input$gene_name, input$calib_pred)
    cal <- gene_calibration_live(as.character(input$gene_name),
                                  min_sens = input$calib_min_sens %||% 0.90)
    p <- cal$predictors[[input$calib_pred]]
    req(p, p$optimal)
    calib_override(list(gene = as.character(input$gene_name), predictor = input$calib_pred,
                        min_sens = input$calib_min_sens %||% 0.90))
  })

  # Every gene-level fetch below is keyed on the Go button, not on variants(),
  # so a submission rejected for bad notation still spent a UniProt, UCSC,
  # ClinVar and gnomAD round trip before the user saw the modal. Validate the
  # notation before any network call: no usable variant list, no API traffic.
  require_valid_variants <- function() {
    parsed <- split_variant_input(input$variants %||% "")
    req(length(parsed$ok) > 0, length(parsed$bad) == 0)
  }

  variants <- eventReactive(input$goButton,{
    raw <- split_variant_input(input$variants)$ok
    # Drop variants that disagree with the canonical sequence. Filtering here
    # rather than only warning in the observer is what keeps them out of the
    # table, the plot and the export: every one of those reads variants().
    # pfam_data() is safe to call from here -- it depends on input$variants
    # through require_valid_variants(), not on this reactive.
    seq <- tryCatch({
      pf <- pfam_data()
      if (!is.null(pf) && !is.null(pf$sequence)) pf$sequence$value else NULL
    }, error = function(e) NULL)
    mm <- check_reference_residues(raw, seq, isolate(input$gene_name))
    if (!is.null(mm)) raw <- raw[!raw %in% mm$variant]
    raw <- raw[is.na(non_missense_class(raw))]   # reported by the Go observer
    as.data.frame(raw, stringsAsFactors = FALSE) |>
      setNames("x")
  })
  highlight = eventReactive(input$goButton,{ 
    v <- variants()
    # Every variant can be filtered out by the reference check, and
    # data.frame() then pairs a 0-length column with a length-1 gene name:
    # "arguments imply differing number of rows: 0, 1".
    if (nrow(v) == 0) {
      return(data.frame(Mutation = character(0), prot_pos = numeric(0),
                        gene = character(0), stringsAsFactors = FALSE))
    }
    highlight=data.frame(v, sapply(v, extract_protein_position), input$gene_name) 
    colnames(highlight) <- c("Mutation","prot_pos","gene")
    highlight
  })
  
  # ============================================================
  # METHOD 1: Calculate AF (by prevalence / genetic architecture)
  # ============================================================
  maxAF_calc <- reactive({
    myPrev = 1/input$prev
    if(input$inh=="monoallelic"){
      myMaxAF = (1/2) * myPrev * input$hetA * input$hetG * (1/input$pen)
    }
    if(input$inh=="biallelic"){
      myMaxAF = sqrt(myPrev) * input$hetA * sqrt(input$hetG) * (1/sqrt(input$pen))
    }
    myMaxAF
  })
  
  maxAC_from_AF <- reactive({
    qpois(p = as.numeric(input$CI_af), lambda = input$popSize_af * maxAF_calc())
  })
  
  # ============================================================
  # METHOD 2: AC Filter (direct max population AF input)
  # ============================================================
  maxAC_calc <- reactive({
    qpois(p = as.numeric(input$CI), lambda = input$popSize * input$maxPopAF)
  })
  
  # ============================================================
  # Compact summary (always visible below dropdown)
  # ============================================================
  output$cutoff_summary <- renderText({
    if (input$cutoff_method == "calc_af") {
      af <- maxAF_calc()
      ac <- maxAC_from_AF()
      paste0(
        '<div style="background:#fff; border:1px solid #e2e8f0; border-radius:8px; padding:10px; margin:6px 0; display:flex; justify-content:space-around; text-align:center;">',
        '<div><span style="font-size:11px; color:#475569;">Max AF</span><br>',
        '<span style="font-size:18px; font-weight:700; color:#ef4444;">', signif(af, 3), '</span></div>',
        '<div><span style="font-size:11px; color:#475569;">Max AC</span><br>',
        '<span style="font-size:18px; font-weight:700; color:#ef4444;">', ac, '</span></div>',
        '</div>')
    } else {
      ac <- maxAC_calc()
      paste0(
        '<div style="background:#fff; border:1px solid #e2e8f0; border-radius:8px; padding:10px; margin:6px 0; text-align:center;">',
        '<span style="font-size:11px; color:#475569;">Max tolerated AC</span><br>',
        '<span style="font-size:18px; font-weight:700; color:#ef4444;">', ac, '</span>',
        '</div>')
    }
  })
  
  # Toggle cutoff details panel
  shinyjs::onclick("toggleCutoff", {
    shinyjs::toggle(id = "cutoff_details", anim = TRUE)
    shinyjs::runjs('
      var lnk = document.getElementById("toggleCutoff");
      var spans = lnk.querySelectorAll("span:not(.fa)");
      var txt = lnk.textContent.trim();
      if (txt.indexOf("Hide") !== -1) {
        lnk.childNodes[lnk.childNodes.length-1].textContent = " Edit parameters";
      } else {
        lnk.childNodes[lnk.childNodes.length-1].textContent = " Hide parameters";
      }
    ')
  })
  
  # ============================================================
  # UNIFIED: data() reactive routes to the selected method for plotting
  # ============================================================
  data <- reactive({
    if (input$cutoff_method == "calc_af") {
      list(maxAF_calc(), maxAC_from_AF())
    } else {
      list(input$maxPopAF, maxAC_calc())
    }
  }) 
  
  gene_attrib <- eventReactive(input$goButton,{ require_valid_variants(); gene_data[gene_data$gene_name==input$gene_name, ] })
  uniprotID <- eventReactive(input$goButton,{ as.character(gene_attrib()$uniprot_id)  })
  uniprot_data <- eventReactive(input$goButton,{ extract_uniprot_feature_data(uniprotID())  })
  
  # AlphaFold data extraction - FIXED
  af <- eventReactive(input$goButton, { 
    extract_alphafold_plddt(uniprotID()) 
  })
  
  # AlphaFold Mean Pathogenicity - FIXED
  mean_data <- eventReactive(input$goButton, {
    get_mean_pathogenicity(uniprotID())
  })
  # afs_data: raw per-substitution AlphaMissense CSV rows, loaded separately
  # (same file that get_mean_pathogenicity downloads — read from disk cache)
  afs_data <- eventReactive(input$goButton, {
    uid <- uniprotID()
    dest <- am_csv_path(uid)
    if (!file.exists(dest)) {
      # Try to download if not present (may already be there from mean_data fetch)
      urls <- c(
        paste0("https://alphafold.ebi.ac.uk/files/AF-", uid, "-F1-aa-substitutions.csv"),
        paste0("https://alphafold.ebi.ac.uk/files/AF-", uid, "-F1-aa-substitutions-v1.csv")
      )
      for (url in urls) {
        ok <- tryCatch({
          download.file(url, dest, mode = "wb", quiet = TRUE)
          file.exists(dest) && file.size(dest) > 0
        }, error = function(e) FALSE, warning = function(w) FALSE)
        if (ok) break
      }
    }
    if (file.exists(dest) && file.size(dest) > 0) {
      tryCatch(data.table::fread(dest), error = function(e) NULL)
    } else NULL
  })
  
  pfam_data <- eventReactive(input$goButton,{ extract_pfam(uniprotID()) })

  # ── Numbering-consistency banner ───────────────────────────────────────────
  # VarViz numbers everything on the UniProt canonical isoform (AlphaFold,
  # AlphaMissense, UniProt features all come from AF-<acc>-F1-* / UniProt REST,
  # which are canonical). ClinVar and dbNSFP number on the MANE/RefSeq transcript.
  # When gene_data flags numbering_ok == FALSE those two disagree, so a position
  # a user copies from ClinVar can land on a different residue than the plot and
  # the site/domain evidence. For a gene in MANE_MAP the engine moves a
  # MANE-numbered variant to the canonical residue, and the banner says so; for
  # any other flagged gene it warns. Columns come from the MANE join in VarViz.RData;
  # if an older RData without them is loaded the banner silently no-ops.
  output$numbering_warning <- renderUI({
    ga <- tryCatch(gene_attrib(), error = function(e) NULL)
    if (is.null(ga) || !nrow(ga) || !("numbering_ok" %in% colnames(ga))) return(NULL)

    box <- function(inner) HTML(paste0(
      '<div style="background:#fef3c7;border:1px solid #f59e0b;border-left:5px solid #f59e0b;',
      'border-radius:8px;padding:10px 14px;margin:4px 0 14px;font-size:13px;color:#78350f;line-height:1.5;">',
      inner, '</div>'))

    up_len   <- suppressWarnings(as.integer(ga$mane_uniprot_len[1]))
    mane_len <- suppressWarnings(as.integer(ga$mane_prot_len[1]))
    iso      <- if ("mane_isoform_id" %in% colnames(ga))  as.character(ga$mane_isoform_id[1])  else ""
    refseq   <- if ("mane_refseq_nuc" %in% colnames(ga))  as.character(ga$mane_refseq_nuc[1])  else ""
    new_acc  <- if ("mane_uniprot_id" %in% colnames(ga))  as.character(ga$mane_uniprot_id[1])  else ""
    cur_acc  <- as.character(ga$uniprot_id[1])
    cur_len  <- suppressWarnings(as.integer(ga$uniprot_len[1]))
    agrees   <- if ("accession_agrees" %in% colnames(ga)) as.logical(ga$accession_agrees[1])   else NA

    # Case 1 (more severe): VarViz is fetching a DIFFERENT UniProt entry than the
    # one MANE ties to this gene. Every protein-level layer (AlphaFold pLDDT,
    # AlphaMissense, domains, sites) is then for the wrong isoform/entry. Fires
    # until the accession swap is applied (accession_agrees becomes TRUE).
    if (isFALSE(agrees) && nzchar(new_acc)) {
      return(box(paste0(
        '<b>&#9888;&#65039; This gene may be mapped to the wrong UniProt entry.</b> ',
        'VarViz is using <b>', cur_acc, '</b> (',
        if (!is.na(cur_len)) paste0(cur_len, " aa") else "unknown length",
        '), but the MANE transcript', if (nzchar(refseq)) paste0(" (", refseq, ")") else "",
        ' corresponds to <b>', new_acc, '</b> (',
        if (!is.na(mane_len)) paste0(mane_len, " aa") else "different length",
        '). AlphaFold, AlphaMissense and the domain/site annotations shown are for ',
        cur_acc, ', so they may not describe this gene’s canonical protein. ',
        'Treat protein-level evidence for this gene with caution.')))
    }

    # Case 2: right entry, but its UniProt canonical numbering differs from MANE.
    if (!isFALSE(as.logical(ga$numbering_ok[1]))) return(NULL)   # TRUE or NA -> no banner
    delta <- if (!is.na(up_len) && !is.na(mane_len)) mane_len - up_len else NA
    detail <- if (nzchar(iso)) {
      paste0("UniProt maps the MANE transcript to isoform <b>", iso,
             "</b> (", mane_len, " aa), not the canonical sequence VarViz plots (",
             up_len, " aa).")
    } else if (!is.na(delta)) {
      paste0("The UniProt canonical sequence (", up_len,
             " aa) and the MANE protein (", mane_len, " aa) differ in length by ",
             abs(delta), " residue", if (abs(delta) != 1) "s" else "", ".")
    } else "The UniProt canonical and MANE sequences differ."

    if (!is.null(MANE_MAP[[isolate(as.character(input$gene_name))]])) return(box(paste0(
      '<b>This gene has two residue numberings.</b> ', detail,
      ' Enter variants on the MANE Select protein',
      if (nzchar(refseq)) paste0(" (", refseq, ")") else "", ', as ClinVar does. ',
      'VarViz moves each one to the matching canonical residue before it reads ',
      'AlphaMissense, domains and sites, CCRS and MDS. The plot axis shows canonical ',
      'numbering, so a variant can sit at a different position there.')))

    box(paste0(
      '<b>&#9888;&#65039; Residue numbering may not align for this gene.</b> ', detail,
      ' Positions from ClinVar or dbNSFP',
      if (nzchar(refseq)) paste0(" (numbered on ", refseq, ")") else "",
      ' can be offset from the plot, the domain/site evidence and AlphaMissense, ',
      'which are on the UniProt canonical numbering. Cross-check the residue before ',
      'trusting a PM1/PS1/PM5 call on this gene.'))
  })

  # Gene info from UniProt (for GeneInfo tab)
  gene_info_uniprot <- eventReactive(input$goButton, {
    require_valid_variants()
    extract_gene_info_uniprot(uniprotID(), input$gene_name)
  })
  
  gene_clinvar_data <- eventReactive(input$goButton,{ require_valid_variants(); extract_clinvar(input$gene_name) })

  # ClinGen gene validity — fetched once per gene at top level so Gene Info card can show badge
  clingen_validity_reactive <- eventReactive(input$goButton, {
    # req() here rather than inside the tryCatch below: that handler would
    # otherwise swallow the silent error and fetch anyway.
    require_valid_variants()
    # Get HGNC ID from UniProt gi (most reliable — fetched from UniProt cross-refs)
    # Falls back to NULL if gene_info_uniprot not yet available
    hgnc_for_clingen <- tryCatch({
      gi <- gene_info_uniprot()
      if (!is.null(gi$hgnc_id) && nchar(gi$hgnc_id) > 0) gi$hgnc_id else NULL
    }, error = function(e) NULL)
    tryCatch(
      fetch_clingen_validity(input$gene_name, hgnc_id = hgnc_for_clingen),
      error = function(e) list(classification = NA_character_, moi = "", disease = "", source = "ClinGen LDH")
    )
  })
  gene_gnomad_data <- eventReactive(input$goButton,{ require_valid_variants(); extract_gnomad(input$gene_name) })
  gene_ccrs_data <- eventReactive(input$goButton,{ require_valid_variants(); extract_ccrs(input$gene_name, pfam_data()$primaryAccession) })

  # Multi-conservation track: UCSC REST API for true per-base PhyloP/PhastCons/GERP++ scores
  # Conservation scores: reactive on EITHER Go button OR multiconservation checkbox toggle.
  # Using reactiveVal + observeEvent so checking the box after Go also triggers fetch.
  conservation_scores_val <- reactiveVal(NULL)
  multicons_state         <- reactiveVal("idle")  # idle|loading|ok|absent|error


  observe({
    # Re-evaluate whenever Go is clicked OR multiconservation checkbox changes
    input$goButton
    input$plotselection

    isolate({
      if (!"multiconservation" %in% input$plotselection) {
        multicons_state("idle")
        return()
      }
      if (input$goButton == 0) return()
      parsed <- split_variant_input(input$variants %||% "")
      if (!length(parsed$ok) || length(parsed$bad)) return()
      gene <- trimws(input$gene_name)
      if (nchar(gene) == 0) return()

      # Cache hit — instant
      cached <- cache_get("ucsc_cons", gene)
      if (!is.null(cached)) {
        conservation_scores_val(cached)
        n_ok <- sum(!is.na(cached$phylop100))
        multicons_state(list(status = "ok", gene = gene, covered = n_ok,
                             total = nrow(cached)))
        return()
      }

      # Get protein length
      prot_len <- tryCatch(pfam_data()$sequence$length, error = function(e) NULL)
      if (is.null(prot_len) || prot_len == 0) {
        prot_len <- tryCatch({
          gd <- gene_gnomad_data()
          if (!is.null(gd) && nrow(gd) > 0) max(gd$prot_pos, na.rm = TRUE) else NULL
        }, error = function(e) NULL)
      }
      if (is.null(prot_len) || prot_len == 0 || !is.finite(prot_len)) {
        message("[UCSC Cons] No protein length available, skipping conservation fetch")
        multicons_state(list(status = "error", msg = "Protein length unavailable"))
        return()
      }

      multicons_state("loading")
      withProgress(message = "Fetching conservation scores from UCSC…", value = 0.5, {
        result <- tryCatch(
          fetch_conservation_scores(gene, as.integer(prot_len)),
          error = function(e) { message("[UCSC Cons] Fetch error: ", e$message); NULL }
        )
        conservation_scores_val(result)
        if (!is.null(result) && nrow(result) > 0) {
        n_ok   <- sum(!is.na(result$phylop100))
        n_gerp <- sum(!is.na(result$gerp_raw))
        multicons_state(list(status = "ok", gene = gene, covered = n_ok,
                             total = nrow(result)))
        } else {
          multicons_state(list(status = "absent", gene = gene))
        }
      })
    })
  })

  conservation_scores <- reactive({ conservation_scores_val() })

  # ============================================================
  # BACKGROUND PREFETCH: On Go click, start all API calls and
  # show GeneInfo tab immediately. Data is cached for plotting.
  # ============================================================
  prefetch_state <- reactiveValues(
    done = FALSE,
    variant_table = NULL
  )
  
  observeEvent(input$goButton, {
    # Guard: require both gene and at least one variant before doing any work
    missing_gene <- is.null(input$gene_name) || nchar(trimws(input$gene_name)) == 0
    missing_vars <- is.null(input$variants)  || nchar(trimws(input$variants))  == 0

    # Refuse coding/genomic HGVS before any work starts -- see
    # split_variant_input(). Checked here as well as in variants() so the user
    # gets told why, instead of silently getting a shorter table.
    parsed <- if (missing_vars) list(ok = character(0), bad = character(0)) else
              split_variant_input(input$variants)
    if (!missing_gene && !missing_vars && length(parsed$bad)) {
      showModal(modalDialog(
        title = tags$span(
          tags$span(style = "color:#dc2626; margin-right:8px;", HTML("&#9888;")),
          "Protein notation required"
        ),
        HTML(paste0(
          '<div style="font-size:14px; line-height:1.7; color:#374151;">',
          '<p style="margin:0 0 10px;">VarViz classifies on the UniProt canonical protein sequence, ',
          'so variants must be given as protein substitutions ',
          '(<code>p.Arg175His</code> or <code>R175H</code>). ',
          'These entries could not be read that way:</p>',
          '<ul style="margin:0 0 10px; padding-left:20px; color:#1e3a5f;">',
          paste0("<li><code>", htmltools::htmlEscape(parsed$bad), "</code></li>", collapse = ""),
          '</ul>',
          '<p style="margin:0; color:#6b7280; font-size:13px;">Coding (<code>c.</code>) and genomic ',
          '(<code>g.</code>) HGVS are not accepted: translating them needs a transcript choice, ',
          'and guessing one would place the variant on the wrong residue.</p>',
          '</div>'
        )),
        footer = modalButton("Got it"),
        easyClose = TRUE,
        size = "m"
      ))
      return()
    }

    if (missing_gene || missing_vars) {
      missing_items <- c(
        if (missing_gene) "<li><strong>Gene symbol</strong> — select a gene from the dropdown</li>",
        if (missing_vars) "<li><strong>Variant(s)</strong> — enter at least one pMut (e.g. p.Arg175His)</li>"
      )
      showModal(modalDialog(
        title = tags$span(
          tags$span(style = "color:#dc2626; margin-right:8px;", HTML("&#9888;")),
          "Required fields missing"
        ),
        HTML(paste0(
          '<div style="font-size:14px; line-height:1.7; color:#374151;">',
          '<p style="margin:0 0 10px;">Please fill in the following before running the analysis:</p>',
          '<ul style="margin:0; padding-left:20px; color:#1e3a5f;">',
          paste(missing_items, collapse = ""),
          '</ul>',
          '</div>'
        )),
        footer = modalButton("Got it"),
        easyClose = TRUE,
        size = "s"
      ))
      return()
    }

    # Reset state
    prefetch_state$done <- FALSE
    prefetch_state$variant_table <- NULL
    
    # Stay on GeneInfo tab so user sees gene info while data loads
    updateTabsetPanel(session, "main_tabs", selected = "GeneInfo")
    
    # Show persistent notification toast (bottom-right) like the plot loading bar
    nid <- showNotification(
      HTML('<div style="font-size:13px;"><strong>Loading gene data...</strong> Fetching UniProt info...</div>'),
      duration = NULL, closeButton = TRUE, type = "message"
    )
    
    # Helper to update the notification toast
    update_note <- function(detail) {
      showNotification(
        HTML(paste0('<div style="font-size:13px;"><strong>Loading gene data...</strong> ', detail, '</div>')),
        id = nid, duration = NULL, closeButton = TRUE, type = "message"
      )
    }
    
    # Kick off all API calls sequentially (they cache internally)
    # This warms the cache so the Plot tab renders instantly
    tryCatch({
      gi <- gene_info_uniprot()    # Fast - shows GeneInfo immediately
    }, error = function(e) { message("[Prefetch] UniProt error: ", e$message) })
    
    update_note("Fetching protein domains...")
    tryCatch({
      pfam_data()
    }, error = function(e) { message("[Prefetch] Pfam error: ", e$message) })
    
    # The sequence is now in hand, so the stated reference residues can be
    # checked before anything is scored against them.
    mismatches <- tryCatch({
      pf <- pfam_data()
      # The raw list, not variants(): that reactive has already dropped the
      # mismatches, so checking it finds nothing and the gate never fires.
      check_reference_residues(split_variant_input(input$variants)$ok,
                               if (!is.null(pf) && !is.null(pf$sequence)) pf$sequence$value else NULL,
                               isolate(input$gene_name))
    }, error = function(e) { message("[RefCheck] skipped: ", e$message); NULL })

    if (!is.null(mismatches)) {
      gene_lbl <- isolate(as.character(input$gene_name))
      n_ok <- tryCatch(nrow(variants()), error = function(e) 0)
      rows_html <- paste0(
        "<li><code>", htmltools::htmlEscape(mismatches$variant), "</code> &mdash; position ",
        mismatches$pos, " carries <strong>", htmltools::htmlEscape(mismatches$found),
        "</strong>, not <strong>", htmltools::htmlEscape(mismatches$stated), "</strong></li>",
        collapse = "")
      cause_txt <- paste0(
        'Usually the position is numbered on another isoform or transcript.')

      if (n_ok == 0) {
        # Nothing survives, so there is no run to report on.
        removeNotification(nid)
        showModal(modalDialog(
          title = tags$span(
            tags$span(style = "color:#dc2626; margin-right:8px;", HTML("&#9888;")),
            "Reference residue does not match"
          ),
          HTML(paste0(
            '<div style="font-size:14px; line-height:1.7; color:#374151;">',
            '<p style="margin:0 0 10px;">These variants name a residue that neither the MANE Select ',
            'protein nor the UniProt canonical sequence of <strong>', htmltools::htmlEscape(gene_lbl),
            '</strong> carries at that position:</p>',
            '<ul style="margin:0 0 10px; padding-left:20px; color:#1e3a5f;">', rows_html, '</ul>',
            '<p style="margin:0; color:#6b7280; font-size:13px;">', cause_txt, ' Nothing was scored: ',
            'every track is read at the position alone, so classifying these would describe the ',
            'wrong residue.</p>',
            '</div>'
          )),
          footer = modalButton("Got it"), easyClose = TRUE, size = "m"
        ))
        return()
      }

      # Some variants are usable. Skip only the mismatches and say so, rather
      # than discarding a good list because one entry is numbered wrong. The
      # toast persists until dismissed: the results that follow cover fewer
      # variants than were pasted, and that must not scroll past unnoticed.
      showNotification(
        HTML(paste0(
          '<div style="font-size:13px; line-height:1.6;">',
          '<strong>&#9888; ', nrow(mismatches), ' variant',
          if (nrow(mismatches) == 1) '' else 's', ' skipped</strong> &mdash; not what the ',
          htmltools::htmlEscape(gene_lbl), ' canonical sequence carries:',
          '<ul style="margin:6px 0 0; padding-left:18px;">', rows_html, '</ul>',
          '<div style="margin-top:6px; color:#6b7280;">', cause_txt, ' Continuing with the other ',
          n_ok, '.</div></div>'
        )),
        duration = NULL, closeButton = TRUE, type = "warning"
      )
    }

    .nm_in <- non_missense_class(parsed$ok)
    syn_in <- paste0(parsed$ok, " (", .nm_in, ")")[!is.na(.nm_in)]
    if (length(syn_in)) {
      n_left <- tryCatch(nrow(variants()), error = function(e) 0)
      showNotification(
        HTML(paste0(
          '<div style="font-size:13px; line-height:1.6;">',
          '<strong>&#9888; ', length(syn_in), ' non-missense variant',
          if (length(syn_in) == 1) '' else 's', ' skipped</strong> &mdash; ',
          '<code>', paste(htmltools::htmlEscape(syn_in), collapse = '</code>, <code>'), '</code>. ',
          'VarViz scores missense substitutions only; synonymous and nonsense changes need ',
          'splicing and loss-of-function evidence it does not model.',
          if (n_left > 0) paste0(' Continuing with the other ', n_left, '.') else ' Nothing left to score.',
          '</div>')),
        duration = NULL, closeButton = TRUE, type = "warning"
      )
      if (n_left == 0) { removeNotification(nid); return() }
    }

    update_note("Fetching gnomAD variants...")
    tryCatch({
      gd <- gene_gnomad_data()
      if (is.null(gd) || nrow(gd) == 0) {
        showNotification(
          HTML('<div style="font-size:13px;">&#9888; <strong>gnomAD</strong> returned no variants for this gene.</div>'),
          duration = 8, closeButton = TRUE, type = "warning"
        )
      }
    }, error = function(e) { message("[Prefetch] gnomAD error: ", e$message) })
    
    update_note("Fetching ClinVar variants...")
    tryCatch({
      cv <- gene_clinvar_data()
      if (is.null(cv) || nrow(cv) == 0) {
        showNotification(
          HTML('<div style="font-size:13px;">&#9888; <strong>ClinVar</strong> returned no pathogenic variants for this gene.</div>'),
          duration = 8, closeButton = TRUE, type = "warning"
        )
      }
    }, error = function(e) { message("[Prefetch] ClinVar error: ", e$message) })
    
    update_note("Fetching AlphaFold pLDDT...")
    af_ok <- tryCatch({
      af_result <- af()
      !is.null(af_result) && is.data.frame(af_result) && nrow(af_result) > 0
    }, error = function(e) { message("[Prefetch] AlphaFold pLDDT error: ", e$message); FALSE })
    if (!af_ok) {
      showNotification(
        HTML('<div style="font-size:13px;">&#9888; <strong>AlphaFold pLDDT</strong> data not available for this protein. Track will show placeholder.</div>'),
        duration = 8, closeButton = TRUE, type = "warning"
      )
    }
    
    update_note("Fetching AF Pathogenicity...")
    afm_ok <- tryCatch({
      md_result <- mean_data()
      !is.null(md_result) && is.data.frame(md_result) && nrow(md_result) > 0
    }, error = function(e) { message("[Prefetch] AF Pathogenicity error: ", e$message); FALSE })
    if (!afm_ok) {
      showNotification(
        HTML('<div style="font-size:13px;">&#9888; <strong>AlphaFold Pathogenicity</strong> data not available for this protein. Track will show placeholder.</div>'),
        duration = 8, closeButton = TRUE, type = "warning"
      )
    }
    
    update_note("Fetching constrained regions (CCRS)...")
    tryCatch({
      gene_ccrs_data()
    }, error = function(e) { message("[Prefetch] CCRS error: ", e$message) })
    
    # Prefetch dbNSFP scores for each variant via MyVariant.info
    update_note("Fetching dbNSFP pathogenicity scores...")
    tryCatch({
      h <- highlight()
      if (nrow(h) > 0) {
        for (vi in seq_len(nrow(h))) {
          tryCatch({
            fetch_dbnsfp(input$gene_name, as.character(h$Mutation[vi]))
          }, error = function(e) message("[Prefetch] dbNSFP error for ", h$Mutation[vi], ": ", e$message))
        }
      }
    }, error = function(e) { message("[Prefetch] dbNSFP batch error: ", e$message) })
    
    # Now build the variant intersection table
    update_note("Building variant annotation table + ACMG tags...")
    tryCatch({
      h <- highlight()
      message("[VariantTable] highlight has ", nrow(h), " variants")
      if (nrow(h) > 0) {
        # Get cutoff values for gnomAD filter color-coding
        cutoff_vals <- tryCatch(data(), error = function(e) list(NA, NA))
        current_af_cutoff <- cutoff_vals[[1]]
        current_ac_cutoff <- cutoff_vals[[2]]
        
        # Get ClinVar missense subset for red density curve
        cv_data <- tryCatch(gene_clinvar_data(), error = function(e) NULL)
        cv_missense <- NULL
        if (!is.null(cv_data) && is.data.frame(cv_data) && nrow(cv_data) > 0 && "type" %in% colnames(cv_data)) {
          cv_missense <- cv_data[cv_data$type == "missense_variant", , drop = FALSE]
        }
        
        cs_data <- tryCatch(consurf_score(), error = function(e) { 
          message("[VariantTable] ConSurf error: ", e$message); NULL 
        })
        if (!is.null(cs_data) && is.data.frame(cs_data) && nrow(cs_data) > 0) {
          message("[VariantTable] ConSurf data available: ", nrow(cs_data), " positions, cols: ", 
                  paste(colnames(cs_data), collapse=", "))
        } else {
          message("[VariantTable] No ConSurf data available")
        }
        
        # Capture all session analysis parameters for provenance tracking.
        # clingen_validity_reactive(), not clingen_validity(): the latter is a
        # local inside build_variant_table(), so this call found no function,
        # the tryCatch swallowed the error, and ClinGen_Disease / ClinGen_MOI
        # went out empty on every export while ClinGen_Class -- computed inside
        # build_variant_table from its own local -- was populated.
        cg_res     <- tryCatch(clingen_validity_reactive(), error = function(e) NULL)
        cg_disease <- if (!is.null(cg_res) && length(cg_res$disease) > 0) cg_res$disease[1] else ""
        cg_moi     <- if (!is.null(cg_res) && length(cg_res$moi)     > 0) cg_res$moi[1]     else ""
        cs_fname   <- if (!is.null(input$consurf_file)) input$consurf_file$name else ""

        # Snapshot of the run itself, taken at Go. The per-variant Analysis_*
        # columns already hold the parameters; this adds what they cannot -- when
        # the run happened and what was asked for -- so an export can be tied to
        # the run that produced it rather than to the moment it was downloaded.
        prefetch_state$run_params <- list(
          run_time  = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
          gene      = isolate(as.character(input$gene_name)),
          variants  = isolate(as.character(input$variants)),
          n_variants = nrow(h)
        )

        vtbl <- build_variant_table(
          h, af(), mean_data(), afs_data(), gene_gnomad_data(), cv_data,
          pfam_data(), uniprot_data(), gene_ccrs_data(),
          af_cutoff             = current_af_cutoff,
          ac_cutoff             = current_ac_cutoff,
          clinvar_missense       = cv_missense,
          consurf_data           = cs_data,
          denovo_status          = "not_denovo",  # handled per-variant in card dropdowns
          inh_param              = isolate(input$inh),
          cutoff_method          = isolate(input$cutoff_method),
          prevalence_1_in_n      = isolate(input$prev),
          allelic_het            = isolate(input$hetA),
          genetic_het            = isolate(input$hetG),
          penetrance             = isolate(input$pen),
          pop_size               = isolate(if (input$cutoff_method == "calc_af") input$popSize_af else input$popSize),
          conf_interval          = isolate(if (input$cutoff_method == "calc_af") input$CI_af else input$CI),
          clingen_disease_param  = cg_disease,
          clingen_moi_param      = cg_moi,
          consurf_file_name      = cs_fname
        )
        message("[VariantTable] Built table with ", 
                if(!is.null(vtbl)) nrow(vtbl) else 0, " rows")
        prefetch_state$variant_table <- vtbl
      }
    }, error = function(e) {
      message("[VariantTable] Error building table: ", e$message)
      prefetch_state$variant_table <- paste("Error:", e$message)
    })
    
    prefetch_state$done <- TRUE

    # The fetches are finished, but the GeneInfo outputs -- word cloud, disease
    # table, prevalence lookups -- are computed in the flush that follows this
    # observer, and some of them are slow. Announcing completion here left the
    # user reading "All data loaded" over a still-empty panel. onFlushed fires
    # once those outputs have been computed and sent to the client, so hold the
    # loading toast until then.
    update_note("Rendering gene info...")
    session$onFlushed(function() {
      message("[Prefetch] GeneInfo outputs flushed -- announcing completion")
      showNotification(
        HTML('<div style="font-size:13px;"><strong>&#10003; All data loaded</strong> \u2014 Plot tab ready!</div>'),
        id = nid, duration = 4, closeButton = TRUE, type = "message"
      )
    }, once = TRUE)
  })


  # --- Variant Intersection Table (below GeneInfo) ---
  output$variant_table_section <- renderUI({
    if (input$goButton == 0) return(NULL)
    if (!prefetch_state$done) return(NULL)
    
    vtbl <- prefetch_state$variant_table
    
    # Handle error case (string message stored)
    if (is.character(vtbl)) {
      return(HTML(paste0(
        '<div style="background:#fef2f2; border:1px solid #fecaca; border-radius:12px; padding:18px; margin-bottom:18px;">',
        '<h4 style="color:#ef4444; margin:0 0 8px;">Variant Table Error</h4>',
        '<p style="color:#991b1b; font-size:13px;">', htmltools::htmlEscape(vtbl), '</p>',
        '</div>'
      )))
    }
    
    if (is.null(vtbl) || !is.data.frame(vtbl) || nrow(vtbl) == 0) {
      return(HTML(paste0(
        '<div style="background:#f8fafc; border:1px solid #e2e8f0; border-radius:12px; padding:18px; margin-bottom:18px;">',
        '<p style="color:#94a3b8; font-style:italic;">No variant annotation data to display. ',
        'Ensure variants are entered in pMut format (e.g., p.I554N) before clicking Go.</p>',
        '</div>'
      )))
    }
    
    # Build a styled HTML table
    esc <- function(x) {
      x <- as.character(x)
      x <- gsub("&", "&amp;", x, fixed = TRUE)
      x <- gsub("<", "&lt;", x, fixed = TRUE)
      x <- gsub(">", "&gt;", x, fixed = TRUE)
      x
    }
    
    # Color coding helpers
    plddt_color <- function(val) {
      v <- suppressWarnings(as.numeric(val))
      if (is.na(v)) return("#64748b")
      if (v >= 90) return("#0053d6")
      if (v >= 70) return("#65cbf3")
      if (v >= 50) return("#ffdb13")
      return("#ff7d45")
    }
    
    table_html <- ""   # Removed — all data shown in Variant Summary cards below

    # ── Variant Summary Cards (one per variant, grouped field sections) ─────
    comment_html <- ""
    if (nrow(vtbl) > 0) {

      # ── helper: render one label+value cell ──────────────────────────────
      # Score/numeric cells — nowrap, compact (predictor scores, population AFs)
      sum_cell <- function(label, value, color = "#374151", note = "", bold = FALSE) {
        bw <- if (bold) "font-weight:700;" else "font-weight:400;"
        note_html <- if (nchar(note) > 0)
          paste0('<br><span style="font-size:11px;color:#94a3b8;white-space:nowrap;">', note, '</span>') else ""
        paste0(
          '<td style="padding:5px 8px; vertical-align:top; border:1px solid #e5e7eb; ',
          'background:#fff; min-width:64px; max-width:130px;">',
          '<div style="font-size:10px;color:#111827;text-transform:uppercase;',
          'letter-spacing:0.3px;margin-bottom:2px;white-space:nowrap;overflow:hidden;text-overflow:ellipsis;">', label, '</div>',
          '<div style="font-size:14px;color:', color, ';', bw, 'white-space:nowrap;">', value, note_html, '</div>',
          '</td>'
        )
      }
      # Info/text cells — wrapping allowed, used for Variant Info row fields
      info_cell <- function(label, value, color = "#374151", note = "", bold = FALSE) {
        bw <- if (bold) "font-weight:700;" else "font-weight:400;"
        note_html <- if (nchar(note) > 0)
          paste0('<br><span style="font-size:11px;color:#94a3b8;">', note, '</span>') else ""
        paste0(
          '<td style="padding:5px 9px; vertical-align:top; border:1px solid #e5e7eb; ',
          'background:#fff; min-width:82px; max-width:175px; word-break:break-word;">',
          '<div style="font-size:10px;color:#111827;text-transform:uppercase;',
          'letter-spacing:0.3px;margin-bottom:2px;white-space:nowrap;">', label, '</div>',
          '<div style="font-size:14px;color:', color, ';', bw, 'line-height:1.35;">', value, note_html, '</div>',
          '</td>'
        )
      }

      # ── helper: score verdict color ──────────────────────────────────────
      vd_col <- function(v) switch(v, damaging="#ef4444", benign="#10b981", ambiguous="#f59e0b", "#94a3b8")

      # ── helper: format score+verdict pair ────────────────────────────────
      score_val <- function(s, v) {
        if (is.na(s) || nchar(as.character(s)) == 0) return('<span style="color:#cbd5e1;">—</span>')
        vc <- vd_col(as.character(v))
        paste0('<span style="color:', vc, ';font-weight:600;">', s,
               '</span> <span style="font-size:9px;color:', vc, ';">', substr(v,1,3), '</span>')
      }

      # ── helper: ACMG tag badge ────────────────────────────────────────────
      acmg_badge <- function(tag) {
        tag <- trimws(tag)
        tc <- if (grepl("_strong$", tag) && grepl("^P", tag)) "#9b1c1c" else if (grepl("_moderate$", tag) && grepl("^P", tag)) "#dc2626" else if (grepl("^PS", tag)) "#dc2626" else if (grepl("^PM", tag)) "#ef4444" else if (grepl("^PP", tag)) "#f97316" else if (grepl("^BS", tag)) "#065f46" else if (grepl("^BP", tag)) "#059669" else if (tag == "BA1") "#1d4ed8" else "#64748b"
        disp <- sub("_strong$", "\u2b06", sub("_moderate$", "\u2191", tag))
        paste0('<span title="', tag, '" style="display:inline-block;background:', tc, '22;color:', tc,
               ';padding:2px 7px;border-radius:4px;font-weight:700;font-size:11px;',
               'margin:2px 2px;white-space:nowrap;border:1px solid ', tc, '44;">', disp, '</span>')
      }

      # ── VarSome-style criterion grid ─────────────────────────────────────
      # Same table classify_acmg() scores with, so the card grid cannot drift.
      tag_pts_map <- ACMG_TAG_PTS
      strength_label <- function(tag) {
        # Checked before _moderate, since "_moderate_plus" also ends in a
        # strength word and would otherwise be labelled Moderate.
        if (grepl("_moderate_plus$", tag)) return("Moderate+")
        if (grepl("_strong$", tag))     return("Strong")
        if (grepl("_moderate$", tag))   return("Moderate")
        if (grepl("_supporting$", tag)) return("Supporting")
        if (tag %in% c("PVS1"))        return("Very Strong")
        if (tag %in% c("PS1","PS2","PS3","PS4","BS1","BS2","BS3","BS4")) return("Strong")
        if (tag %in% c("PM1","PM2","PM4","PM5","PM6")) return("Moderate")
        if (tag == "PM3_strong")   return("Strong")
        if (tag == "PM3_moderate") return("Moderate")
        if (tag == "PM3")          return("Supporting")
        if (tag %in% c("PP1","PP2","PP3","PP4","BP1","BP2","BP3","BP4","BP5","BP7")) return("Supporting")
        if (tag == "BA1") return("Stand Alone")
        return("Supporting")
      }
      # Strip every strength suffix, not just _strong/_moderate: without the
      # _supporting case, PS1_supporting / PS3_supporting / PM5_supporting render
      # as raw tag names on the badge AND miss the tooltip switch below, which
      # keys on the base tag.
      tag_display <- function(tag) sub("_(strong|moderate_plus|moderate|supporting)$", "", tag)
      tag_color <- function(tag, is_path) {
        if (!is_path) return(list(bg="#dcfce7", border="#16a34a", text="#14532d", badge_bg="#16a34a"))
        if (grepl("^PVS",tag)||grepl("_strong$",tag)) return(list(bg="#fee2e2",border="#dc2626",text="#7f1d1d",badge_bg="#dc2626"))
        if (grepl("^PS",tag))  return(list(bg="#fee2e2",border="#dc2626",text="#7f1d1d",badge_bg="#dc2626"))
        if (grepl("^PM",tag))  return(list(bg="#fff7ed",border="#ea580c",text="#7c2d12",badge_bg="#ea580c"))
        if (grepl("^PP",tag))  return(list(bg="#fef9c3",border="#ca8a04",text="#713f12",badge_bg="#ca8a04"))
        return(list(bg="#f1f5f9",border="#64748b",text="#1e293b",badge_bg="#64748b"))
      }

      make_criterion_card <- function(tag, gevir_pct_val = NA,
                                       site_ctx = "", ptm_ctx = "", pm1_ctx = "") {
        tag  <- trimws(tag)
        pts  <- if (tag %in% names(tag_pts_map)) tag_pts_map[[tag]] else 0
        is_p <- pts > 0
        lbl  <- strength_label(tag)
        disp <- tag_display(tag)
        col  <- tag_color(tag, is_p)
        pts_str <- if (pts > 0) paste0("+", pts, "pts") else paste0(pts, "pts")
        # Tooltip: switch on the BASE tag (strength suffixes stripped) so PP3_strong,
        # PM1_strong, PP1_moderate etc. still resolve to their description instead of
        # falling through to the bare tag string.
        base_tag <- tag_display(tag)
        tip_body <- switch(base_tag,
          BP1 = if (!is.na(gevir_pct_val))
                  paste0("Missense variant in gene tolerant to missense variation. ",
                         "GeVIR percentile = ", round(gevir_pct_val, 1),
                         " (>75 = tolerant → BP1)")
                else "Missense variant in gene where only truncating variants cause disease (BP1)",
          PP2 = if (!is.na(gevir_pct_val))
                  paste0("Missense variant in gene intolerant to missense variation. ",
                         "GeVIR percentile = ", round(gevir_pct_val, 1),
                         " (<25 = intolerant → PP2)")
                else "Missense variant in gene with high rate of pathogenic missense variants (PP2)",
          PS1 = "Same amino acid change as an established pathogenic variant in ClinVar (PS1)",
          PS3 = if (grepl("Mutagenesis:", ptm_ctx, fixed = TRUE))
                  paste0("Published mutagenesis of THIS substitution reports loss of function (",
                         sub("^.*Mutagenesis: ", "", ptm_ctx),
                         "); UniProt-curated experimental evidence (PS3)")
                else "Published experimental evidence that this substitution disrupts function (PS3)",
          PM1 = if (nchar(site_ctx) > 0)
                  paste0("This residue IS a UniProt-annotated functional site (", site_ctx,
                         "), the criterion's canonical example; conservation evidence may upgrade strength (PM1)")
                else "Located in a functional domain / mutational hotspot (UniProt); conservation evidence may upgrade strength (PM1)",
          PM2 = "Absent or very rare in gnomAD at the disease-prevalence-adjusted (Whiffin) threshold (PM2)",
          PM5 = "Novel missense at a codon where a DIFFERENT amino-acid change is established pathogenic in ClinVar (PM5)",
          PP1 = paste0("Cosegregation with disease in affected family members (PP1). ",
                       "Strength scales with the number of informative meioses: Supporting → Moderate → Strong as more affected relatives are shown to carry the variant and unaffected relatives do not. ",
                       "Set via the Cosegregation dropdown on this card."),
          PP3 = paste0("Convergent in-silico evidence of a deleterious effect, scored against Pejaver 2022 gene-agnostic calibrated thresholds: ",
                       "REVEL ≥ 0.644 / 0.773 / 0.932 → Supporting / Moderate / Strong; CADD ≥ 28.1 / 35; DANN ≥ 0.96. ",
                       "AlphaMissense ≥ 0.792 gives Supporting only when no other predictor has contributed PP3; at ≥ 0.906 / 0.990 it can raise a PP3 level another predictor assigned to Moderate / Strong (Bergquist 2025 calibration). ",
                       "Each predictor contributes calibrated (not raw-score) evidence; see the Gene-specific calibration panel for this gene's own LR+ recalibration."),
          PP4 = paste0("Patient's phenotype or family history is highly specific for a disease with a single genetic etiology (PP4). ",
                       "Applies only when the presentation is characteristic enough that this gene is the expected cause; ",
                       "not appropriate for genetically heterogeneous or non-specific phenotypes. ",
                       "Set via the Phenotype dropdown on this card."),
          BA1 = "Allele frequency >5% in gnomAD, standalone Benign (BA1)",
          BS1 = "Allele frequency above the disease-prevalence-adjusted threshold (BS1)",
          BS2 = "Observed homozygous in gnomAD in healthy individuals (BS2)",
          BP3 = "In-frame indel in a repetitive region without known function (BP3)",
          BP4 = "Multiple computational tools predict a benign/tolerated effect (BP4)",
          BP7 = "Synonymous variant with no predicted splice impact (BP7)",
          tag  # fallback: show tag name
        )
        # PM1 carries a strength ladder rather than a single rule, so say how this
        # variant reached its points instead of only which criterion fired.
        if (base_tag == "PM1" && nzchar(pm1_ctx))
          tip_body <- paste0(tip_body, " -- How this strength was reached: ", pm1_ctx)

        # Append the applied evidence strength for strength-suffixed tags (e.g. PP3_Strong).
        str_q <- if (grepl("_strong$", tag)) ". Applied at STRONG evidence strength." else
                 if (grepl("_moderate$", tag)) ". Applied at MODERATE evidence strength." else
                 if (grepl("_supporting$", tag)) ". Downgraded to SUPPORTING evidence strength (ClinVar review status below 2 stars)." else ""
        # The PM1 context carries no final period: the strength suffix opens with
        # one, and a context already ending in one printed "..".
        tip <- paste0(tip_body, str_q,
                      if (!nzchar(str_q) && base_tag == "PM1" && nzchar(pm1_ctx)) "." else "")
        paste0(
          '<div title="', gsub('"', "&quot;", tip), '" ',
          'style="display:inline-flex;flex-direction:column;align-items:center;',
          'background:', col$bg, ';border:2px solid ', col$border, ';',
          'border-radius:10px;padding:5px 10px;margin:3px;min-width:62px;',
          'box-shadow:0 1px 3px rgba(0,0,0,0.08);vertical-align:top;cursor:help;">',
          # Tag name
          '<div style="font-weight:800;font-size:13px;color:', col$text, ';',
          'letter-spacing:0.3px;margin-bottom:2px;">', disp, '</div>',
          # Strength label
          '<div style="font-size:9px;color:', col$text, ';opacity:0.8;',
          'margin-bottom:3px;white-space:nowrap;">', lbl, '</div>',
          # Points badge
          '<div style="background:', col$badge_bg, ';color:#fff;',
          'font-size:9px;font-weight:700;padding:1px 6px;border-radius:10px;',
          'white-space:nowrap;">', pts_str, '</div>',
          '</div>'
        )
      }

      # ── section header row ────────────────────────────────────────────────
      sec_hdr <- function(label, bg, icon = "", fg = "#fff") {
        paste0('<tr><td colspan="99" style="padding:5px 10px;background:', bg,
               ';color:', fg, ';font-size:10px;font-weight:700;text-transform:uppercase;',
               'letter-spacing:0.6px;border:none;white-space:nowrap;">', icon, ' ', label, '</td></tr>')
      }

      # ── classification badge ──────────────────────────────────────────────
      cls_colors <- list(
        "Pathogenic"        = list(bg="#fee2e2", col="#9b1c1c"),
        "Likely Pathogenic" = list(bg="#fef3c7", col="#b45309"),
        "VUS-High"          = list(bg="#fff7ed", col="#c2410c"),   # warm orange — leans pathogenic
        "VUS-Mid"           = list(bg="#f1f5f9", col="#475569"),   # neutral grey — truly uncertain
        "VUS-Low"           = list(bg="#f0fdf4", col="#166534"),   # cool green — leans benign
        "VUS"               = list(bg="#f1f5f9", col="#475569"),   # fallback legacy
        "Likely Benign"     = list(bg="#d1fae5", col="#047857"),
        "Benign"            = list(bg="#dcfce7", col="#065f46")
      )
      class_badge <- function(acmg_res) {
        lbl <- acmg_res$classification
        pal <- if (lbl %in% names(cls_colors)) cls_colors[[lbl]] else list(bg="#f1f5f9", col="#475569")
        # Classification label sits at Big tier per SK Comment 3(ii); rule sits at Medium tier.
        paste0('<span class="txt-big" style="background:', pal$bg, ';color:', pal$col,
               ';padding:3px 10px;border-radius:6px;font-weight:800;">',
               lbl, '</span>',
               ' <span style="font-size:15px;font-weight:700;color:', pal$col,
               ';background:', pal$bg,
               ';padding:4px 10px;border-radius:5px;margin-left:5px;',
               'border:1px solid ', pal$col, '44;">',
               esc(acmg_res$rule), '</span>'
        )
      }

      summary_blocks <- lapply(seq_len(nrow(vtbl)), function(i) {
        r <- vtbl[i, ]

        # ── Per-card cosegregation input (unique ID per variant) ──────────
        seg_input_id <- paste0("seg_", i)
        card_seg     <- if (!is.null(input[[seg_input_id]])) input[[seg_input_id]] else "none"
        pm3_input_id <- paste0("pm3_", i)
        card_pm3     <- if (!is.null(input[[pm3_input_id]])) input[[pm3_input_id]] else "none"
        dn_input_id  <- paste0("dn_", i)
        card_dn      <- if (!is.null(input[[dn_input_id]])) input[[dn_input_id]] else "not_denovo"
        pp4_input_id <- paste0("pp4_", i)
        card_pp4     <- if (!is.null(input[[pp4_input_id]])) input[[pp4_input_id]] else "none"

        # ── classify using shared engine + per-card PP1 ───────────────────
        tags_vec <- if (nchar(as.character(r$ACMG_Tags)) > 0)
                      trimws(strsplit(as.character(r$ACMG_Tags), ",")[[1]]) else character(0)
        # Add PP1 tag dynamically based on per-card segregation input
        pp1_tag <- switch(card_seg,
          pp1          = "PP1",
          pp1_moderate = "PP1_moderate",
          pp1_strong   = "PP1_strong",
          NULL
        )
        if (!is.null(pp1_tag)) tags_vec <- c(tags_vec, pp1_tag)
        pm3_tag <- switch(card_pm3,
          pm3          = "PM3",
          pm3_moderate = "PM3_moderate",
          pm3_strong   = "PM3_strong",
          NULL
        )
        if (!is.null(pm3_tag)) tags_vec <- c(tags_vec, pm3_tag)
        # PP4 is Supporting-only in ACMG/AMP — no strength tiers to switch on.
        if (identical(card_pp4, "pp4")) tags_vec <- c(tags_vec, "PP4")
        # PTM hit — add PS3_supporting to tags if strong PTM site
        if (nchar(as.character(r$PTM_ACMG)) > 0 && r$PTM_ACMG == "PS3_supporting")
          tags_vec <- c(tags_vec, "PS3_supporting")
        # Per-card de novo — overrides global denovo_status for this variant
        dn_tag <- switch(card_dn,
          denovo_confirmed = "PS2",
          denovo_assumed   = "PM6",
          NULL
        )
        if (!is.null(dn_tag)) tags_vec <- c(tags_vec, dn_tag)
        # Gated opt-in PP3 override — only fires once the user has applied it
        # for this exact gene (see calib_apply/calib_confirm observers above),
        # AND only for rows whose own score clears the gene-optimal threshold
        # that produced the tier (apply_calib_override gates on r$<predictor>_Score).
        # Default (no override, or row below threshold): tags_vec is untouched.
        ovr <- calib_override()
        if (!is.null(ovr) && identical(ovr$gene, isolate(as.character(input$gene_name)))) {
          tags_vec <- apply_calib_override(tags_vec, ovr, r)
        }
        acmg_res <- classify_acmg(tags_vec)
        pts      <- acmg_res$pts
        # Same tags scored again without the ClinVar-derived criteria, so the card
        # can show how much of this call depends on a prior clinical assertion.
        blind_res <- tryCatch(
          acmg_blind(tags_vec,
                     if ("ACMG_PM1_Pathway" %in% names(r)) as.character(r$ACMG_PM1_Pathway) else "",
                     if ("ACMG_AM_PP3_Precap" %in% names(r)) as.character(r$ACMG_AM_PP3_Precap) else "",
                     if ("ACMG_AM_Raised_From" %in% names(r) && nzchar(as.character(r$ACMG_AM_Raised_From)))
                       as.integer(r$ACMG_AM_Raised_From) else NA_integer_,
                     isolate(as.character(input$gene_name))),
          error = function(e) NULL)

        # ── gnomAD AF color — uses same inheritance-aware thresholds as ACMG engine ─
        # Re-derive thresholds from current UI inputs for display consistency
        card_inh_mode <- if (isTRUE(card_dn %in% c("denovo_confirmed","denovo_assumed"))) "monoallelic" else
                         if (isTRUE(input$inh == "biallelic")) "biallelic" else "monoallelic"
        card_bs1_thresh <- if (card_inh_mode == "biallelic") 0.05 else 0.01
        # Pull data() ONCE per card — used for both colour coding and pill display
        cutoff_card   <- tryCatch(data(), error = function(e) list(NA_real_, NA_real_))
        cutoff_live_af <- tryCatch(as.numeric(cutoff_card[[1]]), error = function(e) NA_real_)
        cutoff_live_ac <- tryCatch(as.numeric(cutoff_card[[2]]), error = function(e) NA_real_)
        card_pm2_thresh <- if (card_inh_mode == "biallelic") 0.01 else
                           if (!is.na(cutoff_live_af) && cutoff_live_af > 0) cutoff_live_af else 0.0001
        # Prefer the thresholds and frequency the engine actually applied (frequency fix,
        # VCEP frequency rules, ClinGen exceptions); the UI re-derivation above is the fallback.
        .rv <- function(col) if (col %in% names(r)) as.character(r[[col]]) else ""
        .eng_pm2 <- suppressWarnings(as.numeric(.rv("Analysis_PM2_Threshold")))
        .eng_bs1 <- suppressWarnings(as.numeric(.rv("Analysis_BS1_Threshold")))
        if (length(.eng_pm2) == 1 && !is.na(.eng_pm2)) card_pm2_thresh <- .eng_pm2
        if (length(.eng_bs1) == 1 && !is.na(.eng_bs1)) card_bs1_thresh <- .eng_bs1
        freq_basis <- .rv("Freq_Basis")
        freq_vcep  <- startsWith(freq_basis, "VCEP")

        gaf_v   <- suppressWarnings(as.numeric(if (nzchar(.rv("Freq_AF"))) .rv("Freq_AF") else r$gnomAD_AF))
        # Colour and note follow the criteria that actually fired, not a re-applied cutoff
        gaf_col <- if ("BA1" %in% tags_vec)                                   "#2563eb" else
                   if (any(c("BS1", "BS1_supporting") %in% tags_vec))         "#f59e0b" else
                   if (!is.na(gaf_v) && gaf_v > 0)                            "#ef4444" else "#94a3b8"
        gaf_disp <- if (!is.na(gaf_v) && gaf_v > 0) formatC(gaf_v, format="g", digits=3) else if (nchar(as.character(r$gnomAD_AF)) > 0) as.character(r$gnomAD_AF) else "Absent"

        # ── pLDDT color ───────────────────────────────────────────────────
        plddt_v   <- suppressWarnings(as.numeric(r$pLDDT))
        plddt_col <- if (!is.na(plddt_v) && plddt_v >= 90) "#1d4ed8" else if (!is.na(plddt_v) && plddt_v >= 70) "#0d9488" else if (!is.na(plddt_v) && plddt_v >= 50) "#f59e0b" else "#ef4444"

        # ── ClinVar color ─────────────────────────────────────────────────
        cv_sig  <- as.character(r$ClinVar)
        cv_col  <- if (grepl("pathogenic", tolower(cv_sig)) && !grepl("benign", tolower(cv_sig))) "#ef4444" else if (grepl("benign", tolower(cv_sig)) && !grepl("pathogenic", tolower(cv_sig))) "#10b981" else if (grepl("uncertain|conflicting", tolower(cv_sig))) "#f59e0b" else "#64748b"

        # Matched ClinVar variant — may be a same-codon (PM5) match, not this exact variant.
        # cv_pch = the matched record's protein change; cv_link hyperlinks it to its ClinVar page.
        cv_match <- as.character(r$ClinVar_Match)
        cv_pch   <- { nm <- as.character(r$ClinVar_Name)
                      m  <- regmatches(nm, regexpr("p\\.[A-Za-z]{3}[0-9]+[A-Za-z]{3}", nm))
                      if (length(m)) m[1] else "" }
        cv_vid   <- { v <- regmatches(as.character(r$ClinVar_VCV),
                                      regexpr("[0-9]+", as.character(r$ClinVar_VCV)))
                      if (length(v)) v[1] else "" }
        cv_link  <- if (nzchar(cv_pch)) {
          if (nzchar(cv_vid))
            paste0('<a href="https://www.ncbi.nlm.nih.gov/clinvar/variation/', as.integer(cv_vid),
                   '/" target="_blank" style="color:#0369a1;">', esc(cv_pch), ' &#8599;</a>')
          else esc(cv_pch)
        } else ""

        # ── Section rows ──────────────────────────────────────────────────

        # — Row 0: title bar —
        # The card header names the gene as well as the protein change: a card
        # read on its own, or pasted into a report, is ambiguous without it.
        gene_lbl <- tryCatch(as.character(isolate(input$gene_name)), error = function(e) "")
        variant_lbl <- if (nzchar(gene_lbl))
          paste0(esc(gene_lbl), ' ', esc(as.character(r$Variant))) else
          esc(as.character(r$Variant))
        # Own line beneath the variant rather than trailing it, so the protein
        # change reads first and the dbSNP id does not compete with it.
        # The header id opens LitVar2, which indexes the literature by dbSNP id;
        # the dbSNP record is linked from the RSID cell of the variant table.
        rsid_link <- if (nchar(as.character(r$RSID)) > 0 && !is.na(r$RSID))
          paste0('<div><a href="https://www.ncbi.nlm.nih.gov/research/litvar2/docsum?variant=litvar@',
                 esc(r$RSID), '%23%23&query=', esc(r$RSID),
                 '" target="_blank" rel="noopener" title="Search this rsID in LitVar2" style="font-size:16px;font-weight:600;color:#93c5fd;',
                 'text-decoration:none;">', esc(r$RSID), '</a></div>') else ""

        # ── PubMed MeSH variant search link ───────────────────────────────
        # Query: humans[MeSH Terms] AND GENE AND (variation OR variant OR mutation) AND Ref###Alt
        # Handles both 1-letter (p.R175H) and 3-letter (p.Arg175His) input forms.
        pubmed_link <- tryCatch({
          gene_name_card <- isolate(input$gene_name)
          var_bare <- sub("^p\\.", "", as.character(r$Variant))
          pos_n    <- gsub("[^0-9]", "", var_bare)
          aa1to3_m <- c(A="Ala",R="Arg",N="Asn",D="Asp",C="Cys",E="Glu",Q="Gln",G="Gly",
                        H="His",I="Ile",L="Leu",K="Lys",M="Met",F="Phe",P="Pro",S="Ser",
                        T="Thr",W="Trp",Y="Tyr",V="Val")
          if (grepl("^[A-Z][a-z]{2}[0-9]", var_bare)) {
            m3 <- regmatches(var_bare,
                    regexec("^([A-Z][a-z]{2,})([0-9]+)([A-Z][a-z]{2,}|Ter|del|dup|ins|fs|ext)",
                            var_bare))[[1]]
            ref3 <- if (length(m3) == 4) m3[2] else substr(var_bare, 1, 3)
            alt3 <- if (length(m3) == 4) m3[4] else substr(var_bare, nchar(pos_n) + 4, nchar(var_bare))
          } else {
            ref1 <- substr(var_bare, 1, 1)
            alt1 <- substr(var_bare, nchar(var_bare), nchar(var_bare))
            ref3 <- if (!is.na(aa1to3_m[ref1])) aa1to3_m[[ref1]] else ref1
            alt3 <- if (!is.na(aa1to3_m[alt1])) aa1to3_m[[alt1]] else alt1
          }
          three_letter <- paste0(ref3, pos_n, alt3)
          mesh_query <- paste0("humans[MeSH Terms] AND ", gene_name_card,
                               " AND (variation OR variant OR mutation) AND ", three_letter)
          pubmed_url <- paste0("https://pubmed.ncbi.nlm.nih.gov/?term=",
                               URLencode(mesh_query, reserved = TRUE))
          paste0('<div><a href="', pubmed_url, '" target="_blank" rel="noopener" ',
                 'style="font-size:14px;color:#bfdbfe;text-decoration:none;',
                 'background:rgba(255,255,255,0.12);border-radius:5px;',
                 'padding:5px 12px;white-space:nowrap;border:1px solid rgba(255,255,255,0.2);',
                 'display:inline-block;">',
                 '&#128269; Search supporting literature in PubMed</a></div>')
        }, error = function(e) "")

        title_bar <- paste0(
          '<tr><td colspan="99" style="padding:8px 14px;background:#003f5c;border:none;">',
          # The call belongs beside the variant it describes, not a line below it:
          # line one answers "what is this and what did it score", and the
          # identifiers and the literature link sit underneath as support.
          '<span style="display:inline-block;vertical-align:top;margin-right:12px;">',
          # Three columns on two lines: the variant, both calls, then the
          # identifiers. Stacking the identifiers under the calls made the
          # header four lines tall and pushed the evidence table down the page.
          '<div style="display:flex;align-items:flex-start;flex-wrap:wrap;gap:8px 18px;">',
          '<span class="txt-big" style="font-weight:800;color:#fff;font-size:20px;',
          'line-height:1.6;">', variant_lbl, '</span>',
          # Both passes, stacked and labelled, in one style. The blinded call is
          # the engine's own differentiator, so it is shown next to the full
          # call rather than relegated to a footnote on the right.
          local({
            pass_lab <- function(txt) paste0(
              '<span style="font-size:11px;font-weight:700;letter-spacing:0.08em;',
              'text-transform:uppercase;color:#93c5fd;min-width:74px;',
              'display:inline-block;text-align:right;">', txt, '</span>')
            row <- function(lab, res, note = "") paste0(
              '<span style="display:inline-flex;align-items:center;gap:7px;">',
              pass_lab(lab), class_badge(res), note, '</span>')
            # A withheld PM1_strong that blinding demotes to PM1 is not a lost
            # criterion: the base strength survives on non-ClinVar evidence. Say
            # so, and name the MDS delta when that is what carried it.
            blind_note <- if (!is.null(blind_res) && length(blind_res$withheld) > 0) {
              kept_pm1 <- intersect(blind_res$tags, c("PM1", "PM1_strong"))
              mds_txt <- suppressWarnings(as.numeric(
                if ("MDS_Score" %in% names(r)) r$MDS_Score else NA))
              pw_txt <- if ("ACMG_PM1_Pathway" %in% names(r)) as.character(r$ACMG_PM1_Pathway) else ""
              lab <- vapply(blind_res$withheld, function(t) {
                if (t %in% c("PM1", "PM1_strong") && length(kept_pm1)) {
                  via <- if (!is.na(mds_txt) && grepl("mds", pw_txt))
                           paste0(" via MDS ", formatC(mds_txt, format = "f", digits = 2)) else ""
                  paste0(t, "\u2192", kept_pm1[1], via)
                } else t
              }, character(1))
              paste0('<span style="font-size:12px;color:#93c5fd;letter-spacing:0.2px;">',
                     '(Withheld Tags: ', esc(paste(lab, collapse = ", ")), ')</span>')
            } else ""
            paste0(
              '<span style="display:inline-flex;flex-direction:column;gap:6px;">',
              local({
                est <- clinvar_established(r)
                # The established call is checked against Pass-Blind (computed evidence
                # plus the clinical inputs entered on this card, no ClinVar), so entering
                # segregation / de novo / in-trans / phenotype evidence can resolve it.
                ref <- if (!is.null(blind_res)) blind_res else acmg_res
                dif <- !is.null(est) && tier3(est$classification) != tier3(ref$classification)
                if (is.null(est)) row('Pass-Full', acmg_res) else
                  row('Pass-Full', list(classification = est$classification,
                                        rule = paste0("ClinVar ", strrep("\u2605", est$stars), " established")),
                      paste0('<span style="font-size:12px;color:', if (dif) '#fca5a5' else '#93c5fd',
                             ';">(Pass-Full ', acmg_res$pts, ' pts', if (nzchar(est$vcv)) paste0('; ', esc(est$vcv)) else '',
                             if (dif) paste0('; Pass-Blind ', esc(ref$classification),
                                             ' &mdash; differs: add case evidence (segregation, de novo, in trans, phenotype) if available')
                             else '; Pass-Blind agrees', ')</span>'))
              }),
              if (!is.null(blind_res)) row('Pass-Blind', blind_res, blind_note) else "",
              '</span>')
          }),
          # Identifiers ride alongside the calls rather than beneath them.
          if (nzchar(rsid_link) || nzchar(pubmed_link))
            paste0('<span style="display:inline-flex;flex-direction:column;gap:6px;',
                   'justify-content:center;">', rsid_link, pubmed_link, '</span>') else "",
          '</div>',
          '</span>',
          '<span style="float:right;font-size:15px;color:#7dd3fc;margin-top:2px;text-align:right;">',
          'Score: <strong style="font-size:26px;font-weight:800;color:#ffa600;',
          'letter-spacing:0.2px;">', acmg_res$pts, ' pts</strong>',
          if (nchar(acmg_res$pts_str) > 0)
            paste0(' <span style="font-size:14px;font-weight:600;color:#bae6fd;',
                   'letter-spacing:0.2px;">', esc(acmg_res$pts_str), '</span>') else "",
          local({
            pp <- acmg_posterior(acmg_res$pts)
            if (is.finite(pp))
              paste0('<br><span style="font-size:14px;color:#bae6fd;letter-spacing:0.2px;" ',
                     'title="calibrated posterior at prior_P=0.10 (OddsPath; Tavtigian 2018)">',
                     'P(path) &#8776; ', formatC(pp, format = "f", digits = 2), '</span>')
            else ""
          }),
          '</span>',
          '</td></tr>'
        )

        # — Gene-specific calibration (advisory only — never mutates acmg_res/PP3) —
        calib_section <- tryCatch({
          gene_nm <- isolate(input$gene_name)
          q_hgvsp <- aa3to1(as.character(r$Variant))   # normalize to dbNSFP-style "p.<Ref1><pos><Alt1>"
          cal <- gene_calibration_live(gene_name = gene_nm,
                                       query_hgvsp = q_hgvsp,
                                       min_sens = input$calib_min_sens %||% 0.90)

          # LR+ 1.0 with no support on any predictor arm means there's no usable
          # gene-specific ClinVar data — show a note, not three fake placeholder rows.
          has_data <- any(vapply(cal$predictors,
                                 function(p) p$n_pos > 0 || p$n_neg > 0, logical(1)))

          pred_rows <- lapply(names(cal$predictors), function(pn) {
            p <- cal$predictors[[pn]]
            val <- p$validation
            # Index the data.frame column-wise, not apply(,1,): apply coerces the mixed-type
            # frame to a character matrix, so threshold would print via as.character rather
            # than formatC like the other numeric fields.
            vrows <- lapply(seq_len(nrow(val)), function(i) {
              agree <- identical(val$gene_tier[i], val$pejaver_tier[i])
              paste0('<tr><td>', pn, ' &ge; ', formatC(val$threshold[i], format="f", digits=3), '</td>',
                     '<td>LR+ ', formatC(val$lr[i], format="f", digits=1),
                     ' (', formatC(val$lo[i], format="f", digits=1), '&ndash;',
                     formatC(val$hi[i], format="f", digits=1), ')</td>',
                     '<td>', val$gene_tier[i], '</td>',
                     '<td>', if (agree) '=' else '&ne;', ' Pejaver ', val$pejaver_tier[i], '</td></tr>')
            })
            opt <- p$optimal
            opt_row <- if (is.null(opt)) '' else
              paste0('<tr><td>', pn, ' optimal &ge; ', formatC(opt$threshold, format="f", digits=3), '</td>',
                     '<td>LR+ ', formatC(as.numeric(opt$lr), format="f", digits=1),
                     ' (', formatC(as.numeric(opt$lo), format="f", digits=1), '&ndash;',
                     formatC(as.numeric(opt$hi), format="f", digits=1), ')</td>',
                     '<td>', opt$gene_tier, '</td><td>max LR+ @ sens floor</td></tr>')
            conf_flag <- if (isTRUE(p$confident)) '' else
              paste0('<tr><td colspan="4" style="color:#b45309;font-size:10px;">',
                     '&#9888; low confidence (n=', p$n_pos, '/', p$n_neg, ' per arm)</td></tr>')
            paste0(paste0(vrows, collapse = ""), opt_row, conf_flag)
          })

          loo_note <- if (isTRUE(cal$loo_applied))
            '<div style="font-size:10px;color:#64748b;">Queried variant removed from its own calibration arm (leave-one-out).</div>' else ''

          n_stars_cal <- suppressWarnings(as.integer(r$ClinVar_Stars))
          stars_html <- if (!is.na(n_stars_cal) && n_stars_cal >= 0)
            paste0(paste(rep("⭐", n_stars_cal), collapse = ""),
                   paste(rep("☆", 4L - n_stars_cal), collapse = "")) else ""
          # Distinguish an exact ClinVar record for THIS variant from a same-codon (PM5)
          # match on a different residue change — the latter is not this variant's own entry.
          clinvar_line <- if (identical(cv_match, "exact")) paste0(
            '<div style="font-size:11px;margin-top:4px;">',
            '<strong>This variant in ClinVar:</strong> <span style="color:', cv_col, ';font-weight:600;">',
            esc(cv_sig), '</span> ', stars_html,
            if (nzchar(cv_link)) paste0(' (', cv_link, ')') else '',
            ' <span style="color:#94a3b8;font-size:10px;">(independent of the calibration above &mdash; not double-counted)</span>',
            '</div>')
          else if (identical(cv_match, "position") && nzchar(cv_sig)) paste0(
            '<div style="font-size:11px;margin-top:4px;">',
            '<strong>Same-codon variant in ClinVar (PM5):</strong> <span style="color:', cv_col, ';font-weight:600;">',
            esc(cv_sig), '</span> ', stars_html,
            if (nzchar(cv_link)) paste0(' ', cv_link) else '',
            ' <span style="color:#94a3b8;font-size:10px;">&mdash; this exact variant is not in ClinVar; a different residue change at the same codon (independent of the calibration above, not double-counted)</span>',
            '</div>')
          else paste0(
            '<div style="font-size:11px;margin-top:4px;color:#64748b;">',
            '<strong>This variant:</strong> not found in ClinVar.</div>')

          body <- if (!has_data)
            '<div style="font-size:11px;color:#64748b;">Insufficient gene-specific data &mdash; using genome-wide Pejaver thresholds.</div>'
          else
            paste0(
              '<table style="width:100%;font-size:11px;border-collapse:collapse;">',
              paste0(pred_rows, collapse = ""),
              '</table>',
              loo_note,
              '<div style="font-size:10px;color:#94a3b8;">match rate ',
              formatC(100 * (cal$match_rate %||% 0), format = "f", digits = 0),
              '% of ClinVar variants scored.</div>')

          paste0(
            sec_hdr("Gene-specific calibration", "#334155", "&#9878;"),
            '<tr><td colspan="99">',
            body,
            clinvar_line,
            '</td></tr>'
          )
        }, error = function(e) "")

        # — Row 1: Variant Info (Variant → PTM) —
        row1 <- paste0(
          sec_hdr("Variant Info", "#1e3a5f", "&#9432;"),
          '<tr>',
          info_cell("Variant",   esc(as.character(r$Variant)), "#003f5c", bold=TRUE),
          info_cell("Position",  esc(as.character(r$Position))),
          info_cell("rsID",      if (nchar(as.character(r$RSID))>0 && !is.na(r$RSID))
                                  paste0('<a href="https://www.ncbi.nlm.nih.gov/snp/',esc(r$RSID),
                                         '" target="_blank" style="color:#0369a1;">',esc(r$RSID),'</a>') else '<span style="color:#cbd5e1;">—</span>'),
          info_cell("pLDDT",     if (nchar(as.character(r$pLDDT))>0)
                                  paste0('<span style="color:',plddt_col,';font-weight:600;">',r$pLDDT,'</span> <span style="font-size:9px;color:',plddt_col,';">',r$pLDDT_Category,'</span>') else '<span style="color:#cbd5e1;">—</span>'),
          info_cell("AF Path",   if (nchar(as.character(r$AF_Mean_Pathogenicity))>0)
                                  paste0(r$AF_Mean_Pathogenicity,' <span style="font-size:9px;color:#94a3b8;">',r$AF_Path_Category,'</span>') else '<span style="color:#cbd5e1;">—</span>'),
          info_cell("Density",   if (nchar(as.character(r$Density_Dominant))>0)
                                  paste0('<span style="color:', if(r$Density_Dominant=="red")"#ef4444" else "#3b82f6", ';font-weight:600;">',
                                         if(r$Density_Dominant=="red") r$Density_ClinVar else r$Density_gnomAD,
                                         '</span> <span style="font-size:9px;color:#94a3b8;">',r$Density_Dominant,'</span>') else '<span style="color:#cbd5e1;">—</span>'),
          info_cell("Domain",    if (nchar(as.character(r$Domain))>0) esc(r$Domain) else '<span style="color:#cbd5e1;">—</span>'),
          info_cell("CCRS",      esc(as.character(r$CCRS))),
          info_cell("ScoreCons", if (nchar(as.character(r$ScoreCons))>0) {
                                  sc <- suppressWarnings(as.numeric(r$ScoreCons))
                                  sc_col <- if (!is.na(sc) && sc>=0.7)"#a02560" else if (!is.na(sc) && sc>=0.4)"#f59e0b" else "#10b981"
                                  paste0('<span style="color:',sc_col,';font-weight:600;">',r$ScoreCons,'</span>')
                                } else '<span style="color:#cbd5e1;">—</span>'),
          # One cell for both UniProt residue-level annotations: the PTM/mutagenesis
          # note (PS3_supporting) and the functional-site label (PM1).
          info_cell("PTM / Site", {
            site_txt <- if ("UniProt_Site" %in% colnames(vtbl)) as.character(r$UniProt_Site) else ""
            bits <- c(if (nchar(as.character(r$PTM)) > 0) esc(r$PTM),
                      if (nchar(site_txt) > 0) esc(site_txt))
            if (length(bits)) paste(bits, collapse = "; ") else '<span style="color:#cbd5e1;">—</span>'
          }),
          # A position match reports the OTHER variant's assertion: this variant is
          # absent from ClinVar. Name whose call it is and drop the red, so the
          # significance is not read as belonging to the queried variant.
          info_cell("ClinVar",
                    if (identical(cv_match, "position"))
                      paste0('<span style="color:#64748b;font-weight:600;">',
                             if (nzchar(cv_pch)) paste0(esc(cv_pch), ": ") else "",
                             esc(cv_sig), '</span>',
                             ' <span style="color:#94a3b8;font-size:10px;">&mdash; same codon, not this variant</span>')
                    else
                      paste0('<span style="color:',cv_col,';font-weight:600;">',esc(cv_sig),'</span>'),
                                note=paste0(
                                  {
                                    n_stars <- suppressWarnings(as.integer(r$ClinVar_Stars))
                                    if (!is.na(n_stars) && n_stars >= 0) {
                                      star_labels <- c("0"="No assertion criteria",
                                                        "1"="Criteria provided, single submitter",
                                                        "2"="Criteria provided, multiple submitters",
                                                        "3"="Reviewed by expert panel",
                                                        "4"="Practice guideline")
                                      star_tip <- if (as.character(n_stars) %in% names(star_labels))
                                                    star_labels[[as.character(n_stars)]] else ""
                                      filled   <- paste(rep("\u2b50", n_stars),      collapse="")
                                      empty    <- paste(rep("\u2606", 4L - n_stars), collapse="")
                                      paste0('<span title="', star_tip, '" style="font-size:11px;letter-spacing:1px;">',
                                             filled, empty, '</span> ')
                                    } else ""
                                  },
                                  if (nzchar(cv_link)) paste0(" · ", cv_link) else "",
                                  if(nchar(as.character(r$ClinVar_Trait))>0) paste0(" · ", esc(r$ClinVar_Trait)) else ""
                                )),
          '</tr>'
        )

        # — Row 2: Pathogenicity —
        row2 <- paste0(
          sec_hdr("&#9881; Pathogenicity", "#e88e8e", fg = "#1f2937"),
          '<tr>',
          sum_cell("SIFT",      score_val(r$SIFT_Score, r$SIFT_V)),
          sum_cell("PP2 HDIV",  score_val(r$PP2_HDIV_Score, r$PP2_HDIV_V)),
          sum_cell("PP2 HVAR",  score_val(r$PP2_HVAR_Score, r$PP2_HVAR_V)),
          sum_cell("LRT",       score_val(r$LRT_Score, r$LRT_V)),
          sum_cell("FATHMM",    score_val(r$FATHMM_Score, r$FATHMM_V)),
          sum_cell("PROVEAN",   score_val(r$PROVEAN_Score, r$PROVEAN_V)),
          sum_cell("MutTaster", score_val(r$MutTaster_Score, r$MutTaster_V)),
          '</tr>'
        )

        # — Row 3: Ensemble —
        row3 <- paste0(
          sec_hdr("&#9733; Ensemble", "#c5b0e8", fg = "#1f2937"),
          '<tr>',
          sum_cell("REVEL",     score_val(r$REVEL_Score, r$REVEL_V)),
          sum_cell("MetaSVM",   score_val(r$MetaSVM_Score, r$MetaSVM_V)),
          sum_cell("MetaLR",    score_val(r$MetaLR_Score, r$MetaLR_V)),
          sum_cell("MetaRNN",   score_val(r$MetaRNN_Score, r$MetaRNN_V)),
          sum_cell("CADD",      score_val(r$CADD_Score, r$CADD_V)),
          sum_cell("DANN",      score_val(r$DANN_Score, r$DANN_V)),
          sum_cell("AlphaMiss", score_val(r$AM_Score, r$AM_V),
                   note = if (!is.na(r$AM_Source)) as.character(r$AM_Source) else ""),
          {
            ada_v <- suppressWarnings(as.numeric(r$dbscSNV_ADA))
            rf_v  <- suppressWarnings(as.numeric(r$dbscSNV_RF))
            ada_col <- if (!is.na(ada_v) && ada_v>0.6)"#ef4444" else if (!is.na(ada_v))"#10b981" else "#94a3b8"
            rf_col  <- if (!is.na(rf_v)  && rf_v >0.6)"#ef4444" else if (!is.na(rf_v)) "#10b981" else "#94a3b8"
            paste0(
              sum_cell("dbscSNV ADA", if (!is.na(ada_v)) paste0('<span style="color:',ada_col,';font-weight:600;">',round(ada_v,3),'</span>') else '<span style="color:#cbd5e1;">—</span>',
                       note=if (!is.na(ada_v) && ada_v>0.6)"splice" else ""),
              sum_cell("dbscSNV RF",  if (!is.na(rf_v))  paste0('<span style="color:',rf_col, ';font-weight:600;">',round(rf_v,3),'</span>') else '<span style="color:#cbd5e1;">—</span>',
                       note=if (!is.na(rf_v)  && rf_v >0.6)"splice" else "")
            )
          },
          '</tr>'
        )

        # — Row 4: Conservation —
        gerp_v <- suppressWarnings(as.numeric(r$GERP_RS))
        gerp_col <- if (!is.na(gerp_v) && gerp_v>4.4)"#059669" else if (!is.na(gerp_v) && gerp_v>2)"#0d9488" else "#64748b"
        row4 <- paste0(
          sec_hdr("&#127795; Conservation", "#a1e3cf", fg = "#1f2937"),
          '<tr>',
          sum_cell("PhyloP 100V", {
            v <- suppressWarnings(as.numeric(r$PhyloP_100V))
            if (!is.na(v)) paste0('<span style="color:',if(abs(v)>4)"#059669" else if(abs(v)>2)"#0d9488" else "#64748b",';font-weight:600;">',round(v,3),'</span>') else '<span style="color:#cbd5e1;">—</span>'
          }),
          sum_cell("PhyloP 470M", {
            v <- suppressWarnings(as.numeric(r$PhyloP_470M))
            if (!is.na(v)) paste0('<span style="color:',if(abs(v)>4)"#059669" else if(abs(v)>2)"#0d9488" else "#64748b",';font-weight:600;">',round(v,3),'</span>') else '<span style="color:#cbd5e1;">—</span>'
          }),
          sum_cell("PhastCons", {
            v <- suppressWarnings(as.numeric(r$PhastCons))
            if (!is.na(v)) paste0('<span style="color:',if(v>0.9)"#059669" else if(v>0.5)"#0d9488" else "#64748b",';font-weight:600;">',round(v,3),'</span>') else '<span style="color:#cbd5e1;">—</span>'
          }),
          sum_cell("GERP++",    if (!is.na(gerp_v)) paste0('<span style="color:',gerp_col,';font-weight:600;">',round(gerp_v,2),'</span>') else '<span style="color:#cbd5e1;">—</span>',
                                note=if (!is.na(gerp_v) && gerp_v>4.4)"conserved (PP3)" else ""),
          sum_cell("ScoreCons", if (nchar(as.character(r$ScoreCons))>0) {
                                  sc <- suppressWarnings(as.numeric(r$ScoreCons))
                                  sc_col <- if (!is.na(sc)&&sc>=0.7)"#a02560" else if (!is.na(sc)&&sc>=0.4)"#f59e0b" else "#10b981"
                                  paste0('<span style="color:',sc_col,';font-weight:600;">',r$ScoreCons,'</span>')
                                } else '<span style="color:#cbd5e1;">—</span>',
                                note="inter-species"),
          if (nchar(as.character(r$ConSurf_Grade))>0) {
            cs_colors <- c("1"="#10c8d1","2"="#8cffff","3"="#d7ffff","4"="#eaffff",
                           "5"="#ffffff","6"="#fcedf4","7"="#fac9de","8"="#f07dab","9"="#a02560")
            cs_fg     <- c("1"="#0a7a80","2"="#2a8a8a","3"="#4a8a8a","4"="#6a8a8a",
                           "5"="#888","6"="#8a4a6a","7"="#9a2a5a","8"="#8b0057","9"="#fff")
            csg <- as.character(r$ConSurf_Grade)
            bg_c <- if (csg %in% names(cs_colors)) cs_colors[[csg]] else "#e2e8f0"
            fg_c <- if (csg %in% names(cs_fg))     cs_fg[[csg]]     else "#333"
            paste0(
              sum_cell("ConSurf",
                paste0('<span style="background:',bg_c,';color:',fg_c,
                       ';padding:1px 8px;border-radius:4px;font-weight:700;border:1px solid #ccc;">',
                       csg,'</span>'),
                note=paste0("score: ",r$ConSurf_Score," · ",r$ConSurf_Burial))
            )
          } else "",
          '</tr>'
        )

        # — Row 5: Population —
        fmt_pop <- function(v) {
          n <- suppressWarnings(as.numeric(v))
          if (is.na(n) || length(n)==0) return('<span style="color:#cbd5e1;">—</span>')
          if (n == 0) return('<span style="color:#6b7280;font-style:italic;font-size:10px;">Absent</span>')
          col <- if (n < 0.0001)"#ef4444" else if (n < 0.01)"#f59e0b" else "#3b82f6"
          paste0('<span style="color:',col,';font-weight:600;">',formatC(n,format="e",digits=2),'</span>')
        }
        nhom_v <- suppressWarnings(as.integer(r$gnomAD_Nhomalt))
        row5 <- paste0(
          sec_hdr("&#127758; Population", "#86b5a7", fg = "#1f2937"),
          '<tr>',
          {
            gv <- suppressWarnings(as.numeric(r$GeVIR_Gene_Pct))
            gv_col  <- if (!is.na(gv) && gv < 25)  "#ef4444" else
                       if (!is.na(gv) && gv > 75)  "#3b82f6" else "#64748b"
            gv_note <- if (!is.na(gv) && gv < 25)  "intolerant → PP2" else
                       if (!is.na(gv) && gv > 75)  "tolerant → BP1"  else ""
            gv_disp <- if (!is.na(gv)) paste0('<span style="color:',gv_col,
                         ';font-weight:600;">',round(gv,1),'th pct</span>') else
                         '<span style="color:#cbd5e1;">—</span>'
            sum_cell("GeVIR", gv_disp, note=gv_note)
          },
          sum_cell("gnomAD AF",  paste0('<span style="color:',gaf_col,';font-weight:600;">',gaf_disp,'</span>'),
                                 note=if ("BA1" %in% tags_vec) "BA1 (common)" else if ("BS1" %in% tags_vec) "BS1" else
                                      if ("BS1_supporting" %in% tags_vec) "BS1_supporting" else if ("PM2" %in% tags_vec) "PM2" else ""),
          sum_cell("gnomAD AC",  if (nchar(as.character(r$gnomAD_AC))>0) esc(as.character(r$gnomAD_AC)) else '<span style="color:#cbd5e1;">—</span>'),
          sum_cell("Nhomalt",    if (!is.na(nhom_v) && nchar(as.character(r$gnomAD_Nhomalt))>0)
                                   paste0('<span style="color:',if(nhom_v>0)"#2563eb" else "#94a3b8",';font-weight:600;">',nhom_v,'</span>') else '<span style="color:#cbd5e1;">—</span>',
                                 note=if (!is.na(nhom_v) && nhom_v>0) "BS2" else ""),
          sum_cell("AFR",  fmt_pop(r$Pop_AFR)),
          sum_cell("NFE",  fmt_pop(r$Pop_NFE)),
          sum_cell("EAS",  fmt_pop(r$Pop_EAS)),
          sum_cell("SAS",  fmt_pop(r$Pop_SAS)),
          sum_cell("FIN",  fmt_pop(r$Pop_FIN)),
          sum_cell("1000G",fmt_pop(r$Pop_1KG)),
          sum_cell("ExAC", fmt_pop(r$Pop_ExAC)),
          '</tr>'
        )

        # — Row 6: ACMG — VarSome-style criterion grid
        path_tags  <- tags_vec[tags_vec %in% names(tag_pts_map) & sapply(tags_vec, function(t) if(t %in% names(tag_pts_map)) tag_pts_map[[t]] > 0 else FALSE)]
        benign_tags <- tags_vec[tags_vec %in% names(tag_pts_map) & sapply(tags_vec, function(t) if(t %in% names(tag_pts_map)) tag_pts_map[[t]] < 0 else FALSE)]

        path_grid  <- if (length(path_tags) > 0)
          paste0('<div style="margin-bottom:4px;">',
                 '<div style="font-size:9px;font-weight:700;color:#dc2626;text-transform:uppercase;',
                 'letter-spacing:0.5px;margin-bottom:3px;">&#9650; Pathogenic</div>',
                 paste(sapply(path_tags,  function(t) make_criterion_card(t, gevir_pct_val=r$GeVIR_Gene_Pct,
                   site_ctx = if ("UniProt_Site" %in% colnames(vtbl)) as.character(r$UniProt_Site) else "",
                   ptm_ctx  = as.character(r$PTM),
                   pm1_ctx  = if ("PM1_Derivation" %in% colnames(vtbl)) as.character(r$PM1_Derivation) else "")), collapse=""),
                 '</div>') else ""

        benign_grid <- if (length(benign_tags) > 0)
          paste0('<div>',
                 '<div style="font-size:9px;font-weight:700;color:#16a34a;text-transform:uppercase;',
                 'letter-spacing:0.5px;margin-bottom:3px;">&#9660; Benign</div>',
                 paste(sapply(benign_tags, function(t) make_criterion_card(t, gevir_pct_val=r$GeVIR_Gene_Pct,
                   site_ctx = if ("UniProt_Site" %in% colnames(vtbl)) as.character(r$UniProt_Site) else "",
                   ptm_ctx  = as.character(r$PTM),
                   pm1_ctx  = if ("PM1_Derivation" %in% colnames(vtbl)) as.character(r$PM1_Derivation) else "")), collapse=""),
                 '</div>') else ""

        badges_html <- if (nchar(path_grid) > 0 || nchar(benign_grid) > 0)
          paste0(path_grid, benign_grid)
        else '<span style="color:#cbd5e1;font-size:12px;">No ACMG criteria fired</span>'

        # De novo context label
        denovo_note <- if (!is.null(card_dn) && card_dn != "not_denovo") {
          dn_label <- if (card_dn == "denovo_confirmed") "De Novo (confirmed) — PS2 applied" else "De Novo (assumed) — PM6 applied"
          dn_color <- if (card_dn == "denovo_confirmed") "#1e40af" else "#6d28d9"
          paste0(
            '<span style="display:inline-flex;align-items:center;gap:4px;',
            'background:', dn_color, '15;color:', dn_color,
            ';padding:2px 9px;border-radius:12px;font-size:11px;font-weight:700;',
            'border:1px solid ', dn_color, '44;margin-bottom:4px;margin-right:6px;">',
            '&#9698; ', dn_label, '</span>'
          )
        } else ""

        seg_note <- if (card_seg != "none") {
          seg_label <- switch(card_seg,
            pp1          = "1\u20132 affected relatives \u2014 PP1 (Supporting)",
            pp1_moderate = "3\u20134 affected relatives \u2014 PP1 Moderate",
            pp1_strong   = "\u22655 affected relatives \u2014 PP1 Strong",
            ""
          )
          paste0(
            '<span style="display:inline-flex;align-items:center;gap:4px;',
            'background:#f0fdf415;color:#15803d;',
            'padding:2px 9px;border-radius:12px;font-size:11px;font-weight:700;',
            'border:1px solid #16a34a44;margin-bottom:4px;margin-right:6px;">',
            '&#9651; Cosegregation: ', seg_label, '</span>'
          )
        } else ""

        # Inheritance mode context label — show actual computed AF/AC cutoffs from data() reactive
        live_af     <- cutoff_live_af   # already fetched above
        live_ac     <- cutoff_live_ac
        .pct <- function(x) paste0(trimws(formatC(100 * x, format = "fg", digits = 2)), "%")
        live_af_str  <- if (freq_vcep) "BA1/BS1/PM2 per expert-panel spec" else paste0("PM2 &lt; ", .pct(card_pm2_thresh))
        live_bs1_str <- if (freq_vcep) sub(";.*", "", freq_basis) else
                          paste0("BS1 &gt; ", .pct(card_bs1_thresh), if (grepl("grpmax FAF", freq_basis)) " (grpmax FAF)" else "")
        if (grepl("exception", freq_basis)) live_af_str <- paste0(live_af_str, " | ", sub(".*; ", "", freq_basis))
        live_ac_str  <- if (!is.na(live_ac) && live_ac > 0)
                          paste0(" | Max AC: ", as.integer(live_ac)) else ""

        inh_note <- paste0(
          '<span style="display:inline-flex;align-items:center;gap:4px;',
          'background:#f1f5f9;color:#475569;',
          'padding:2px 9px;border-radius:12px;font-size:11px;',
          'border:1px solid #cbd5e1;margin-bottom:4px;">',
          if (card_inh_mode == "biallelic") "&#9898; Biallelic" else "&#9898; Monoallelic",
          ' | ', live_bs1_str, ' | ', live_af_str, live_ac_str,
          '</span>'
        )

        # ── Regenerate comment live from current tags (includes PP1/PS2/PM3) ──
        # Derive clingen_class from PP2 tag presence + ClinVar data
        # (clingen_class is not stored in vtbl, infer from tags and GeVIR)
        live_clingen_class <- if ("PP2" %in% tags_vec) {
          gv <- suppressWarnings(as.numeric(r$GeVIR_Gene_Pct))
          if (!is.na(gv) && gv < 25) "Definitive" else ""
        } else ""
        cmt <- tryCatch(
          generate_acmg_comment(
            acmg_tags_str      = paste(tags_vec, collapse = ", "),
            gene               = tryCatch(as.character(isolate(input$gene_name)), error = function(e) ""),
            mut                = as.character(r$Variant),
            gnomad_af          = suppressWarnings(as.numeric(r$gnomAD_AF)),
            gnomad_ac          = suppressWarnings(as.integer(r$gnomAD_AC)),
            gnomad_nhomalt     = suppressWarnings(as.integer(r$gnomAD_Nhomalt)),
            clinvar_sig        = as.character(r$ClinVar),
            clinvar_name       = as.character(r$ClinVar_Name),
            clinvar_vcv        = as.character(r$ClinVar_VCV),
            clinvar_vcv_pos    = as.character(r$ClinVar_VCV_Pos),
            clinvar_trait      = as.character(r$ClinVar_Trait),
            clinvar_match_type = as.character(r$ClinVar_Match),
            domain             = as.character(r$Domain),
            pp2_applies        = isTRUE("PP2" %in% tags_vec),
            revel_score        = suppressWarnings(as.numeric(r$REVEL_Score)),
            am_score           = suppressWarnings(as.numeric(r$AM_Score)),
            cadd_score         = suppressWarnings(as.numeric(r$CADD_Score)),
            metasvm_v          = as.character(r$MetaSVM_V),
            phylop_val         = suppressWarnings(as.numeric(r$PhyloP_100V)),
            phastcons_val      = suppressWarnings(as.numeric(r$PhastCons)),
            gerp_val           = suppressWarnings(as.numeric(r$GERP_RS)),
            consurf_grade      = as.character(r$ConSurf_Grade),
            variant_pos        = suppressWarnings(as.integer(r$Position)),
            clingen_class      = if ("ClinGen_Class" %in% colnames(vtbl)) as.character(r$ClinGen_Class) else live_clingen_class,
            clingen_disease    = as.character(r$ClinGen_Disease),
            clingen_moi        = as.character(r$ClinGen_MOI),
            ps3_proxy          = isTRUE("PS3_supporting" %in% tags_vec),
            gevir_gene_pct     = suppressWarnings(as.numeric(r$GeVIR_Gene_Pct)),
            uniprot_site       = if ("UniProt_Site" %in% colnames(vtbl)) as.character(r$UniProt_Site) else "",
            ptm_note           = as.character(r$PTM),
            clinvar_stars      = if ("ClinVar_Stars" %in% colnames(vtbl)) as.character(r$ClinVar_Stars) else NA,
            pm1_pathway        = if ("ACMG_PM1_Pathway" %in% colnames(vtbl)) as.character(r$ACMG_PM1_Pathway) else ""
          ),
          error = function(e) {
            message("[Comment] Live regen error: ", e$message)
            if ("Comment" %in% colnames(vtbl)) as.character(r$Comment) else ""
          }
        )

        # Established ClinVar call as a closing paragraph.
        .en <- established_note(r, acmg_res$classification, acmg_res$pts)
        if (length(.en)) cmt <- paste0(cmt, "<br><br>", paste(.en, collapse = " "))

        # VUS reclassification note (fires for any VUS tier)
        vus_note <- if (grepl("^VUS", acmg_res$classification)) {
          subtier_msg <- switch(acmg_res$classification,
            "VUS-High" = " This VUS leans pathogenic — prioritize for functional follow-up.",
            "VUS-Mid"  = " Evidence is balanced — monitor literature every 12–18 months.",
            "VUS-Low"  = " This VUS leans benign — unlikely to require immediate action.",
            ""
          )
          paste0(
            '<div style="margin-top:6px;padding:5px 9px;background:#fef9c3;border-left:3px solid #ca8a04;',
            'border-radius:0 5px 5px 0;font-size:11px;color:#78350f;line-height:1.5;">',
            '<strong>&#9203; VUS Reclassification:</strong> Studies show 20–30% of VUS are reclassified ',
            'within 2 years (PMID: 32803765). Re-evaluate every 12–18 months or when new evidence emerges.',
            subtier_msg,
            '</div>'
          )
        } else ""
        # ── Analysis Parameters card row ──────────────────────────────
        inh_label  <- switch(as.character(r$Analysis_Inheritance),
          monoallelic = "Monoallelic (AD / XL)",
          biallelic   = "Biallelic (AR)",
          as.character(r$Analysis_Inheritance))
        pm2_disp   <- if (nchar(as.character(r$Analysis_PM2_Threshold)) > 0)
                        paste0("PM2 AF < ", r$Analysis_PM2_Threshold) else ""
        prev_disp  <- if (nchar(as.character(r$Analysis_Prevalence)) > 0)
                        paste0("Prevalence ", r$Analysis_Prevalence) else ""
        param_pills <- paste0(
          '<span style="background:#f0f9ff;border:1px solid #bae6fd;border-radius:4px;',
          'padding:2px 7px;font-size:10px;color:#0369a1;margin-right:4px;">', inh_label, '</span>',
          if (nchar(pm2_disp) > 0) paste0(
            '<span style="background:#fef9c3;border:1px solid #fde68a;border-radius:4px;',
            'padding:2px 7px;font-size:10px;color:#854d0e;margin-right:4px;">', pm2_disp, '</span>') else "",
          if (nchar(prev_disp) > 0) paste0(
            '<span style="background:#f0fdf4;border:1px solid #bbf7d0;border-radius:4px;',
            'padding:2px 7px;font-size:10px;color:#166534;margin-right:4px;">', prev_disp, '</span>') else "",
          if (nchar(as.character(r$ClinGen_Disease)) > 0) paste0(
            '<span style="background:#fdf4ff;border:1px solid #e9d5ff;border-radius:4px;',
            'padding:2px 7px;font-size:10px;color:#7e22ce;margin-right:4px;">',
            r$ClinGen_Disease,
            if (nchar(as.character(r$ClinGen_MOI)) > 0) paste0(" (", r$ClinGen_MOI, ")") else "",
            '</span>') else "",
          if (nchar(as.character(r$ConSurf_File)) > 0) paste0(
            '<span style="background:#fff7ed;border:1px solid #fed7aa;border-radius:4px;',
            'padding:2px 7px;font-size:10px;color:#9a3412;margin-right:4px;">ConSurf: ',
            r$ConSurf_File, '</span>') else ""
        )
        row5b <- paste0(
          '<tr><td colspan="99" style="padding:4px 10px 4px;border:1px solid #e5e7eb;',
          'background:#f8fafc;font-size:11px;color:#64748b;">',
          '<strong style="color:#374151;">&#9881; Analysis parameters:</strong> ',
          param_pills,
          '</td></tr>'
        )

        row6 <- paste0(
          sec_hdr("&#9670; ACMG Classification", "#ba9973", fg = "#1f2937"),
          '<tr>',
          '<td colspan="99" style="padding:8px 10px;border:1px solid #e5e7eb;background:#fff;">',
          if (nchar(denovo_note) > 0 || nchar(seg_note) > 0 || TRUE)
            paste0('<div style="margin-bottom:5px;">', denovo_note, seg_note, inh_note, '</div>') else "",
          # Per-card de novo selector
          '<div style="margin-bottom:8px;display:flex;align-items:center;gap:8px;">',
          '<span style="font-size:11px;font-weight:600;color:#374151;white-space:nowrap;">',
          '&#9800; De novo:</span>',
          as.character(selectInput(
            inputId  = paste0("dn_", i),
            label    = NULL,
            choices  = list(
              "Not assessed"                                  = "not_denovo",
              "Confirmed de novo — both parents tested (PS2 +4)"  = "denovo_confirmed",
              "Assumed de novo — parents not tested (PM6 +2)"     = "denovo_assumed"
            ),
            selected = card_dn,
            width    = "320px"
          )),
          '</div>',
          # Per-card cosegregation selector
          '<div style="margin-bottom:8px;display:flex;align-items:center;gap:8px;">',
          '<span style="font-size:11px;font-weight:600;color:#374151;white-space:nowrap;">',
          '&#9651; Cosegregation:</span>',
          as.character(selectInput(
            inputId  = paste0("seg_", i),
            label    = NULL,
            choices  = list(
              "Not assessed"                   = "none",
              "1\u20132 affected relatives (PP1 Supporting)" = "pp1",
              "3\u20134 relatives (PP1 Moderate)"           = "pp1_moderate",
              "\u22655 relatives (PP1 Strong)"              = "pp1_strong"
            ),
            selected = card_seg,
            width    = "280px"
          )),
          '</div>',
          '<div style="margin-bottom:8px;display:flex;align-items:center;gap:8px;">',
          '<span style="font-size:11px;font-weight:600;color:#374151;white-space:nowrap;">',
          '&#9650; In trans (PM3 — AR genes):</span>',
          as.character(selectInput(
            inputId  = paste0("pm3_", i),
            label    = NULL,
            choices  = list(
              "Not assessed (PM3 N/A)"                          = "none",
              "1 compound het observation (PM3 Supporting +1)"  = "pm3",
              "2 compound het observations (PM3 Moderate +2)"   = "pm3_moderate",
              "\u22653 compound het observations (PM3 Strong +4)" = "pm3_strong"
            ),
            selected = card_pm3,
            width    = "320px"
          )),
          '</div>',
          '<div style="margin-bottom:8px;display:flex;align-items:center;gap:8px;">',
          '<span style="font-size:11px;font-weight:600;color:#374151;white-space:nowrap;">',
          '&#9679; Phenotype (PP4):</span>',
          as.character(selectInput(
            inputId  = paste0("pp4_", i),
            label    = NULL,
            choices  = list(
              "Not assessed (PP4 N/A)"                                      = "none",
              "Phenotype/family history highly specific for this gene (PP4 +1)" = "pp4"
            ),
            selected = card_pp4,
            width    = "320px"
          )),
          '</div>',
          '<div style="margin-bottom:6px;">', badges_html, '</div>',
          if (nchar(trimws(cmt)) > 0)
            paste0('<div style="font-size:12px;color:#374151;line-height:1.7;',
                   'border-top:1px solid #f1f5f9;padding-top:6px;margin-top:4px;">',
                   cmt, '</div>') else "",
          vus_note,
          '</td>',
          '</tr>'
        )

        # — Assemble card —
        paste0(
          '<div style="background:#fff;border:1px solid #e5e7eb;border-radius:14px;',
          'margin-bottom:16px;box-shadow:0 1px 4px rgba(0,0,0,0.06);overflow:hidden;">',
          # title bar always full-width (no scroll)
          '<table style="width:100%;border-collapse:collapse;">', title_bar, '</table>',
          # scrollable body for data rows
          '<div style="overflow-x:auto;-webkit-overflow-scrolling:touch;">',
          '<table style="border-collapse:collapse;table-layout:auto;width:auto;">',
          row1, row2, row3, row4, row5, row5b, row6, calib_section,
          '</table>',
          '</div>',
          '</div>'
        )
      })

      summary_blocks <- summary_blocks[nchar(summary_blocks) > 0]
      if (length(summary_blocks) > 0) {

        # ── Collapsible cards: show first 2 expanded, rest hidden behind toggle ──
        n_blocks   <- length(summary_blocks)
        first_two  <- paste(summary_blocks[seq_len(min(2, n_blocks))], collapse = "\n")
        rest_cards <- if (n_blocks > 2) paste(summary_blocks[3:n_blocks], collapse = "\n") else ""
        n_hidden   <- max(0, n_blocks - 2)

        collapsed_section <- if (n_hidden > 0) {
          paste0(
            # Toggle button row
            '<div id="vv-more-toggle" ',
            'onclick="',
              'var s=document.getElementById(\'vv-more-cards\');',
              'var b=document.getElementById(\'vv-more-btn\');',
              'var open=s.style.display!==\'none\';',
              'if(open){s.style.display=\'none\';}else{s.style.display=\'block\';}',
              'b.innerHTML=open',
              '?\'&#9660; Show ', n_hidden, ' more variant', if(n_hidden!=1)"s" else "", '\'',
              ':\'&#9650; Hide ', n_hidden, ' variant', if(n_hidden!=1)"s" else "", '\';',
            '" ',
            'style="cursor:pointer;margin:4px 0 12px;padding:10px 18px;',
            'background:#f8fafc;border:1px dashed #cbd5e1;border-radius:10px;',
            'display:flex;align-items:center;justify-content:space-between;',
            'user-select:none;">',
              '<span style="font-size:13px;font-weight:600;color:#475569;">',
                '<span id="vv-more-btn">&#9660; Show ', n_hidden, ' more variant', if(n_hidden!=1)"s" else "", '</span>',
              '</span>',
              '<span style="font-size:11px;color:#94a3b8;">click to expand</span>',
            '</div>',
            # Hidden cards container
            '<div id="vv-more-cards" style="display:none;">',
            rest_cards,
            '</div>'
          )
        } else ""

        comment_html <- paste0(
          '<div style="background:#f8fafc;border:1px solid #e5e7eb;border-radius:16px;',
          'padding:22px;margin-top:14px;margin-bottom:18px;">',
          '<div style="display:flex;align-items:center;margin-bottom:14px;">',
          '<div style="height:6px;width:72px;border-radius:6px;background:#bc5090;margin-right:14px;"></div>',
          '<h4 style="color:#003f5c;margin:0;font-size:17px;">Variant Summary</h4>',
          '</div>',
          '<p style="font-size:11px;color:#64748b;margin:0 0 12px;">',
          'Cross-referencing input variants with all tracks + dbNSFP scores (MyVariant.info). ',
          'ACMG evidence tags per ',
          '<strong>Richards et al. (2015)</strong> criteria, scored on the ',
          '<strong>Tavtigian et al. (2020)</strong> point scale with ',
          '<strong>Pejaver et al. (2022)</strong> PP3/BP4 calibration. ',
          'Strength tiers shown with arrows: ↑ moderate, ⬆ strong (e.g. PM1_strong, PP3_strong). ',
          'Score verdicts: ',
          '<span style="color:#ef4444;font-weight:700;">dam</span>=damaging &nbsp;',
          '<span style="color:#f59e0b;font-weight:700;">amb</span>=ambiguous &nbsp;',
          '<span style="color:#10b981;font-weight:700;">ben</span>=benign. &nbsp;',
          'Sections: ',
          '<span style="background:#b91c1c;color:#fff;padding:1px 5px;border-radius:3px;font-size:10px;">Pathogenicity</span> ',
          '<span style="background:#6d28d9;color:#fff;padding:1px 5px;border-radius:3px;font-size:10px;">Ensemble</span> ',
          '<span style="background:#047857;color:#fff;padding:1px 5px;border-radius:3px;font-size:10px;">Conservation</span> ',
          '<span style="background:#1d4ed8;color:#fff;padding:1px 5px;border-radius:3px;font-size:10px;">Population</span> ',
          '<span style="background:#334155;color:#fff;padding:1px 5px;border-radius:3px;font-size:10px;">Gene-Specific Calibration</span>. ',
          'Clinical review required.',
          '</p>',
          first_two,
          collapsed_section,
          '</div>'
        )
      }
    }
    HTML(paste0(table_html, comment_html))
  })
  
  # --- Variant Table: Download as TSV ---
  output$variant_table_ready <- reactive({
    vtbl <- prefetch_state$variant_table
    !is.null(vtbl) && is.data.frame(vtbl) && nrow(vtbl) > 0
  })
  outputOptions(output, "variant_table_ready", suspendWhenHidden = FALSE)
  
  output$download_variant_table <- downloadHandler(
    filename = function() {
      gene <- tryCatch(input$gene_name, error = function(e) "variants")
      paste0("VarViz_", gene, "_variant_summary_", format(Sys.Date(), "%Y%m%d"), ".tsv")
    },
    content = function(file) {
      vtbl <- prefetch_state$variant_table
      if (is.null(vtbl) || !is.data.frame(vtbl) || nrow(vtbl) == 0) {
        writeLines("No variant data available.", file)
        return()
      }

      # ── Enrich with per-card cosegregation selections ─────────────────────
      seg_labels <- c(
        none         = "Not assessed",
        pp1          = "1-2 affected relatives (PP1 Supporting)",
        pp1_moderate = "3-4 affected relatives (PP1 Moderate)",
        pp1_strong   = ">=5 affected relatives (PP1 Strong)"
      )
      vtbl$Cosegregation <- sapply(seq_len(nrow(vtbl)), function(i) {
        val <- tryCatch(input[[paste0("seg_", i)]], error = function(e) "none")
        if (is.null(val) || !val %in% names(seg_labels)) val <- "none"
        seg_labels[[val]]
      })
      vtbl$PP1_Applied <- sapply(seq_len(nrow(vtbl)), function(i) {
        val <- tryCatch(input[[paste0("seg_", i)]], error = function(e) "none")
        switch(val, pp1="PP1", pp1_moderate="PP1_moderate", pp1_strong="PP1_strong", "")
      })
      dn_labels <- c(
        not_denovo       = "Not assessed",
        denovo_confirmed = "Confirmed de novo, both parents tested (PS2)",
        denovo_assumed   = "Assumed de novo, parents not tested (PM6)"
      )
      vtbl$DeNovo_Evidence <- sapply(seq_len(nrow(vtbl)), function(i) {
        val <- tryCatch(input[[paste0("dn_", i)]], error = function(e) "not_denovo")
        if (is.null(val) || !val %in% names(dn_labels)) val <- "not_denovo"
        dn_labels[[val]]
      })
      vtbl$DeNovo_Applied <- sapply(seq_len(nrow(vtbl)), function(i) {
        val <- tryCatch(input[[paste0("dn_", i)]], error = function(e) "not_denovo")
        switch(val, denovo_confirmed="PS2", denovo_assumed="PM6", "")
      })
      pm3_labels <- c(
        none         = "Not assessed",
        pm3          = "1 compound het observation (PM3 Supporting)",
        pm3_moderate = "2 compound het observations (PM3 Moderate)",
        pm3_strong   = ">=3 compound het observations (PM3 Strong)"
      )
      vtbl$PM3_Evidence <- sapply(seq_len(nrow(vtbl)), function(i) {
        val <- tryCatch(input[[paste0("pm3_", i)]], error = function(e) "none")
        if (is.null(val) || !val %in% names(pm3_labels)) val <- "none"
        pm3_labels[[val]]
      })
      vtbl$PM3_Applied <- sapply(seq_len(nrow(vtbl)), function(i) {
        val <- tryCatch(input[[paste0("pm3_", i)]], error = function(e) "none")
        switch(val, pm3="PM3", pm3_moderate="PM3_moderate", pm3_strong="PM3_strong", "")
      })
      pp4_labels <- c(
        none = "Not assessed",
        pp4  = "Phenotype/family history highly specific for this gene (PP4)"
      )
      vtbl$PP4_Evidence <- sapply(seq_len(nrow(vtbl)), function(i) {
        val <- tryCatch(input[[paste0("pp4_", i)]], error = function(e) "none")
        if (is.null(val) || !val %in% names(pp4_labels)) val <- "none"
        pp4_labels[[val]]
      })
      vtbl$PP4_Applied <- sapply(seq_len(nrow(vtbl)), function(i) {
        val <- tryCatch(input[[paste0("pp4_", i)]], error = function(e) "none")
        switch(val, pp4="PP4", "")
      })

      # Gated opt-in PP3 override — mirrors the exact gate applied to the
      # on-screen card (server.R ~6451-6458) so the exported "Final" columns
      # match what the user actually saw, instead of silently reverting to
      # the pre-override Pejaver PP3 call.
      ovr <- isolate(calib_override())
      ovr_active <- !is.null(ovr) && identical(ovr$gene, isolate(as.character(input$gene_name)))

      # Recompute Final_ACMG_Tags and Final_Classification with PP1
      vtbl$Final_ACMG_Tags <- sapply(seq_len(nrow(vtbl)), function(i) {
        base_tags <- if (nchar(as.character(vtbl$ACMG_Tags[i])) > 0)
                       trimws(strsplit(as.character(vtbl$ACMG_Tags[i]), ",")[[1]])
                     else character(0)
        pp1 <- vtbl$PP1_Applied[i]
        if (nchar(pp1) > 0) base_tags <- c(base_tags, pp1)
        pm3 <- vtbl$PM3_Applied[i]
        if (nchar(pm3) > 0) base_tags <- c(base_tags, pm3)
        dn <- vtbl$DeNovo_Applied[i]
        if (nchar(dn) > 0) base_tags <- c(base_tags, dn)
        pp4 <- vtbl$PP4_Applied[i]
        if (nchar(pp4) > 0) base_tags <- c(base_tags, pp4)
        ptm_tag_export <- if ("PTM_ACMG" %in% colnames(vtbl) &&
                              nchar(as.character(vtbl$PTM_ACMG[i])) > 0 &&
                              vtbl$PTM_ACMG[i] == "PS3_supporting")
                            "PS3_supporting" else ""
        if (nchar(ptm_tag_export) > 0) base_tags <- c(base_tags, ptm_tag_export)
        if (ovr_active) base_tags <- apply_calib_override(base_tags, ovr, vtbl[i, ])
        paste(base_tags, collapse=", ")
      })
      vtbl$Final_Classification <- sapply(seq_len(nrow(vtbl)), function(i) {
        tags <- if (nchar(vtbl$Final_ACMG_Tags[i]) > 0)
                  trimws(strsplit(vtbl$Final_ACMG_Tags[i], ",")[[1]])
                else character(0)
        tryCatch(classify_acmg(tags)$classification, error = function(e) "")
      })
      vtbl$Final_Points <- sapply(seq_len(nrow(vtbl)), function(i) {
        tags <- if (nchar(vtbl$Final_ACMG_Tags[i]) > 0)
                  trimws(strsplit(vtbl$Final_ACMG_Tags[i], ",")[[1]])
                else character(0)
        tryCatch(classify_acmg(tags)$pts, error = function(e) NA_integer_)
      })

      # Established ClinVar classification (>= 2 stars) is the reported Pass-Full
      # call; the computed evidence call is kept in Computed_Classification.
      .est <- lapply(seq_len(nrow(vtbl)), function(i) clinvar_established(vtbl[i, , drop = FALSE]))
      .has <- !vapply(.est, is.null, logical(1))
      vtbl$Computed_Classification <- vtbl$Final_Classification
      vtbl$Final_Classification[.has] <- vapply(.est[.has], function(e) e$classification, character(1))
      vtbl$Final_Source <- ifelse(.has, vapply(.est, function(e) if (is.null(e)) "" else
                                    paste0("ClinVar ", e$stars, "-star established (", e$vcv, ")"), character(1)),
                                  "VarViz evidence")
      # Established call closes the exported comment (one line per row in the TSV,
      # so it follows as separate sentences rather than a new paragraph).
      if ("Comment" %in% names(vtbl)) vtbl$Comment <- vapply(seq_len(nrow(vtbl)), function(i) {
        .en <- established_note(vtbl[i, , drop = FALSE], vtbl$Computed_Classification[i], vtbl$Final_Points[i])
        trimws(paste(c(as.character(vtbl$Comment[i]), .en), collapse = " "))
      }, character(1))

      # Pass-Blind: the same call with ClinVar-derived criteria withheld. Exported
      # alongside the full call so a reader can see how much of the verdict rests
      # on a prior clinical assertion rather than on independent evidence.
      .blind <- lapply(seq_len(nrow(vtbl)), function(i) {
        tags <- if (nchar(vtbl$Final_ACMG_Tags[i]) > 0)
                  trimws(strsplit(vtbl$Final_ACMG_Tags[i], ",")[[1]])
                else character(0)
        pw <- if ("ACMG_PM1_Pathway" %in% names(vtbl)) as.character(vtbl$ACMG_PM1_Pathway[i]) else ""
        pc <- if ("ACMG_AM_PP3_Precap" %in% names(vtbl)) as.character(vtbl$ACMG_AM_PP3_Precap[i]) else ""
        rf <- if ("ACMG_AM_Raised_From" %in% names(vtbl) && nzchar(as.character(vtbl$ACMG_AM_Raised_From[i])))
                as.integer(vtbl$ACMG_AM_Raised_From[i]) else NA_integer_
        tryCatch(acmg_blind(tags, pw, pc, rf, if ("gene" %in% names(vtbl)) as.character(vtbl$gene[i]) else ""),
                 error = function(e) list(classification = NA_character_, pts = NA_integer_,
                                          tags = character(0), withheld = character(0)))
      })
      vtbl$Blind_ACMG_Tags     <- vapply(.blind, function(b) paste(b$tags, collapse = ", "), character(1))
      vtbl$Blind_Classification <- vapply(.blind, function(b) as.character(b$classification)[1], character(1))
      vtbl$Blind_Points        <- vapply(.blind, function(b) as.integer(b$pts)[1], integer(1))
      vtbl$ClinVar_Withheld    <- vapply(.blind, function(b) paste(b$withheld, collapse = ", "), character(1))
      # Established ClinVar call vs Pass-Blind (computed + clinical inputs, no ClinVar)
      vtbl$ClinVar_Concordance <- ifelse(.has, ifelse(tier3(vtbl$Final_Classification) == tier3(vtbl$Blind_Classification),
                                                      "agree", "differs"), "")

      # Export all columns except internal ones
      exclude_cols <- c("dbNSFP_JSON", "SIFT_V", "PP2_HDIV_V", "PP2_HVAR_V", "LRT_V",
                        "FATHMM_V", "PROVEAN_V", "MutTaster_V", "REVEL_V", "MetaSVM_V",
                        "MetaLR_V", "MetaRNN_V", "CADD_V", "DANN_V", "AM_V",
                        # unrounded copies of displayed scores; harness tables keep them
                        "Raw_REVEL", "Raw_CADD", "Raw_DANN", "Raw_AM",
                        "Raw_PhyloP_100V", "Raw_PhastCons", "Raw_GERP_RS")
      export_cols <- setdiff(colnames(vtbl), exclude_cols)

      # ── Run parameters as a commented header ──────────────────────────────
      # Read back from the table's own Analysis_* columns, not from input$*:
      # the sliders may have moved since the run, and the header must describe
      # the run that produced these rows. Consumers should skip lines starting
      # with "#".
      hdr_val <- function(col) {
        if (!col %in% colnames(vtbl) || nrow(vtbl) == 0) return("")
        v <- vtbl[[col]][1]
        if (is.null(v) || is.na(v)) "" else as.character(v)
      }
      rp <- prefetch_state$run_params
      gene_lbl <- if (!is.null(rp$gene) && nzchar(rp$gene)) rp$gene else
                  tryCatch(as.character(input$gene_name), error = function(e) "")
      meta <- c(
        "varviz_version"                                        = VARVIZ_VERSION,
        "run"                                                   = if (!is.null(rp$run_time)) rp$run_time else "",
        "exported"                                              = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
        "gene"                                                  = gene_lbl,
        # Which AlphaMissense source answered. The engine prefers the AlphaFold
        # per-gene CSV and falls back to MyVariant/dbNSFP when it cannot be
        # fetched; the two differ in precision and in whether a PP3 raise is
        # recorded, so a call can turn on which one was used. unique() because a
        # multi-variant session can legitimately mix sources, and reporting only
        # the first row would hide that.
        "am_source"                                             = {
          v <- if ("AM_Source" %in% colnames(vtbl)) as.character(vtbl$AM_Source) else character(0)
          paste(unique(v[nzchar(v) & !is.na(v)]), collapse = ", ")
        },
        # Which transcript dbNSFP's per-transcript arrays were indexed on. Every
        # other field here records something that moves the call; so does this,
        # because reading a predictor off the wrong isoform changes its score.
        # "unresolved" is written rather than dropped: it means gene_data carried
        # no MANE entry and the reads fell back to the first scored element, which
        # is a materially different provenance, not an absent field.
        "mane_transcript"                                       = {
          tx <- mane_tx_for_gene(gene_lbl)
          if (is.na(tx)) "unresolved" else tx
        },
        "variants_requested"                                    = if (!is.null(rp$variants)) rp$variants else "",
        "variants"                                              = as.character(nrow(vtbl)),
        "inheritance"                                           = hdr_val("Analysis_Inheritance"),
        "prevalence"                                            = hdr_val("Analysis_Prevalence"),
        "allelic_heterogeneity"                                 = hdr_val("Analysis_Allelic_Het"),
        "genetic_heterogeneity"                                 = hdr_val("Analysis_Genetic_Het"),
        "penetrance"                                            = hdr_val("Analysis_Penetrance"),
        "cutoff_method"                                         = hdr_val("Analysis_Cutoff_Method"),
        "af_cutoff"                                             = hdr_val("Analysis_AF_Cutoff"),
        "ac_cutoff"                                             = hdr_val("Analysis_AC_Cutoff"),
        "pm2_threshold"                                         = hdr_val("Analysis_PM2_Threshold"),
        "bs1_threshold"                                         = hdr_val("Analysis_BS1_Threshold"),
        "population_size"                                       = hdr_val("Analysis_Pop_Size"),
        "confidence_interval"                                   = hdr_val("Analysis_CI"),
        "clingen_disease"                                       = hdr_val("ClinGen_Disease"),
        "clingen_moi"                                           = hdr_val("ClinGen_MOI"),
        "clingen_classification"                                = hdr_val("ClinGen_Class"),
        "consurf_file"                                          = hdr_val("ConSurf_File")
      )
      # Drop the params that carry no value -- a bare "# clingen_disease" reads
      # as a truncated field rather than an absent one.
      meta <- meta[nzchar(meta)]
      # length(meta) == 0 is load-bearing: paste0() coerces a zero-length
      # vector to "" when another argument is length 1, so the unguarded form
      # emits a junk "# : " line instead of nothing.
      hdr <- c("# VarViz variant summary",
               if (length(meta)) paste0("# ", names(meta), ": ", unname(meta)))
      hdr <- c(hdr,
               "# these parameters set the maximum credible allele frequency and enter",
               "# the ClinVar hotspot null model, so PM1 strength depends on them",
               "#")

      con <- file(file, open = "wt")
      on.exit(close(con), add = TRUE)
      writeLines(hdr, con)
      write.table(vtbl[, export_cols, drop = FALSE], con, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
    }
  )

  # --- Gene Info: Summary card (left column) ---
  output$geneinfo_summary <- renderText({
    gi <- tryCatch(gene_info_uniprot(), error = function(e) NULL)
    if (is.null(gi)) return("")
    
    # Helper to escape HTML
    esc <- function(x) {
      x <- as.character(x)
      x <- gsub("&", "&amp;", x, fixed = TRUE)
      x <- gsub("<", "&lt;", x, fixed = TRUE)
      x <- gsub(">", "&gt;", x, fixed = TRUE)
      x <- gsub('"', "&quot;", x, fixed = TRUE)
      x
    }

    # ClinGen validity badge — uses richer all_assertions from upgraded fetch_clingen_validity()
    clingen_val <- tryCatch(clingen_validity_reactive(), error = function(e) NULL)
    clingen_cls <- if (!is.null(clingen_val) && !is.na(clingen_val$classification) &&
                       nchar(clingen_val$classification) > 0) clingen_val$classification else "Unknown"
    clingen_disease_txt <- if (!is.null(clingen_val) && !is.na(clingen_val$disease) &&
                                nchar(clingen_val$disease) > 0) clingen_val$disease else ""
    clingen_moi_txt     <- if (!is.null(clingen_val) && !is.na(clingen_val$moi) &&
                                nchar(clingen_val$moi) > 0) clingen_val$moi else ""
    clingen_source      <- if (!is.null(clingen_val$source)) clingen_val$source else "ClinGen"

    # Aggregate stats from all_assertions
    all_a <- clingen_val$all_assertions
    n_assertions  <- if (!is.null(all_a) && nrow(all_a) > 0) nrow(all_a) else 0
    n_submitters  <- if (!is.null(all_a) && nrow(all_a) > 0) length(unique(all_a$submitter)) else 0
    n_diseases    <- if (!is.null(all_a) && nrow(all_a) > 0) length(unique(all_a$disease[nchar(all_a$disease)>0])) else 0

    # Best-tier disease list (show up to 3 diseases at the top tier)
    top_diseases <- if (!is.null(all_a) && nrow(all_a) > 0) {
      tier_map <- c("Definitive"=6,"Strong"=5,"Moderate"=4,"Limited"=3,"Disputed"=2,"Refuted"=1)
      all_a$tn <- tier_map[all_a$classification]
      top_tier <- max(all_a$tn, na.rm = TRUE)
      top_dis  <- unique(all_a$disease[!is.na(all_a$tn) & all_a$tn == top_tier & nchar(all_a$disease)>0])
      if (length(top_dis) > 3) paste0(paste(head(top_dis,3), collapse=", "), " +", length(top_dis)-3, " more")
      else if (length(top_dis) > 0) paste(top_dis, collapse=", ")
      else clingen_disease_txt
    } else clingen_disease_txt

    # Badge color by tier
    clingen_badge_style <- switch(clingen_cls,
      "Definitive"  = "background:#d1fae5;color:#065f46;border:1.5px solid #6ee7b7;",
      "Strong"      = "background:#dbeafe;color:#1e40af;border:1.5px solid #93c5fd;",
      "Moderate"    = "background:#fef9c3;color:#713f12;border:1.5px solid #fde68a;",
      "Limited"     = "background:#fef3c7;color:#92400e;border:1.5px solid #fcd34d;",
      "Disputed"    = "background:#fee2e2;color:#991b1b;border:1.5px solid #fca5a5;",
      "Refuted"     = "background:#f3f4f6;color:#374151;border:1.5px solid #d1d5db;",
                      "background:#f1f5f9;color:#64748b;border:1.5px solid #cbd5e1;"
    )
    clingen_icon <- switch(clingen_cls,
      "Definitive" = "&#9989;", "Strong" = "&#128308;", "Moderate" = "&#128992;",
      "Limited" = "&#128993;", "Disputed" = "&#9888;", "Refuted" = "&#10060;", "&#9679;"
    )

    # Build compact multi-disease assertion table (for tooltip / hover detail)
    tooltip_parts <- c(paste0("ClinGen Gene-Disease Validity: ", clingen_cls))
    if (nchar(clingen_moi_txt) > 0) tooltip_parts <- c(tooltip_parts, paste0("MOI: ", clingen_moi_txt))
    if (n_submitters > 0) tooltip_parts <- c(tooltip_parts, paste0(n_assertions, " assertions from ", n_submitters, " submitter(s)"))
    clingen_tooltip <- paste(tooltip_parts, collapse = " | ")

    # Submitter/disease stats pills
    stat_pills <- if (n_assertions > 0) {
      paste0(
        '<span style="font-size:11px;color:#64748b;margin-left:8px;">',
        n_assertions, ' assertion', if(n_assertions!=1)"s" else "", ' &middot; ',
        n_diseases, ' disease', if(n_diseases!=1)"s" else "",
        ' &middot; <span style="font-size:10px;color:#94a3b8;">', esc(clingen_source), '</span>',
        '</span>'
      )
    } else ""

    # Disease name line
    disease_line <- if (nchar(top_diseases) > 0) {
      paste0('<div style="font-size:11px;color:#64748b;margin-top:2px;font-style:italic;">',
             esc(top_diseases),
             if (nchar(clingen_moi_txt) > 0) paste0(' &middot; ', esc(clingen_moi_txt)) else "",
             '</div>')
    } else ""

    # Link to the curation actually being shown when the source gives us its
    # URL (the validity table's ONLINE REPORT column), so the badge lands on the
    # assertion behind the tier rather than on the gene's whole record. Falls
    # back to the gene page for the legacy sources, which carry no report URL.
    top_report <- if (!is.null(all_a) && nrow(all_a) > 0 && "report" %in% colnames(all_a)) {
      r <- all_a$report[!is.na(all_a$tn) & all_a$tn == max(all_a$tn, na.rm = TRUE)]
      r <- r[!is.na(r) & nzchar(r)]
      if (length(r)) r[1] else NULL
    } else NULL

    # ClinGen search link — uses HGNC ID for direct gene page (e.g. HGNC:950 → BAP1)
    clingen_search_url <- if (!is.null(top_report)) top_report
    else if (!is.null(gi$hgnc_id) && nchar(gi$hgnc_id) > 0) {
      paste0("https://search.clinicalgenome.org/kb/genes/", URLencode(gi$hgnc_id, reserved = TRUE))
    } else if (!is.null(gi$gene_name) && nchar(gi$gene_name) > 0) {
      paste0("https://search.clinicalgenome.org/kb/genes?search=", URLencode(gi$gene_name, reserved = TRUE))
    } else NULL

    vcep_link <- if (!is.null(clingen_search_url) && n_assertions > 0) {
      paste0(' <a href="', clingen_search_url, '" target="_blank" ',
             'style="font-size:10px;color:#0369a1;text-decoration:none;white-space:nowrap;">',
             'ClinGen &#8599;</a>')
    } else ""

    clingen_badge_html <- paste0(
      '<div>',
      '<span title="', esc(clingen_tooltip), '" style="',
      clingen_badge_style,
      'display:inline-flex;align-items:center;gap:5px;',
      'padding:4px 12px;border-radius:20px;font-size:12px;font-weight:700;',
      'cursor:help;white-space:nowrap;">',
      clingen_icon, ' ClinGen: ', esc(clingen_cls),
      '</span>',
      stat_pills,
      vcep_link,
      disease_line,
      '</div>'
    )
    
    paste0(
      '<div style="background:#fff; border:1px solid #e5e7eb; border-radius:16px; padding:22px; margin-bottom:18px;">',
        '<div style="display:flex; align-items:center; margin-bottom:14px;">',
          '<div style="height:6px; width:72px; border-radius:6px; background:#ff6361; margin-right:14px;"></div>',
          '<h3 style="color:#003f5c; margin:0; font-size:22px;">Gene</h3>',
        '</div>',
        '<table style="font-size:15px; margin-bottom:4px; line-height:1.8;">',
          '<tr><td style="padding:4px 16px 4px 0; font-weight:700; color:#58508d; white-space:nowrap;">Gene:</td>',
          '<td class="txt-big" style="padding:4px 0; font-weight:700;">', esc(gi$gene_name), '</td></tr>',
          '<tr><td style="padding:4px 16px 4px 0; font-weight:700; color:#58508d; white-space:nowrap;">UniProt ID:</td>',
          '<td class="txt-small" style="padding:4px 0;"><a href="https://www.uniprot.org/uniprotkb/', esc(gi$uniprot_id), '/entry" target="_blank" style="color:#bc5090; font-weight:600;">', esc(gi$uniprot_id), '</a></td></tr>',
          '<tr><td style="padding:4px 16px 4px 0; font-weight:700; color:#58508d; white-space:nowrap;">Synonyms:</td>',
          '<td class="txt-small" style="padding:4px 0;">', esc(gi$synonyms), '</td></tr>',
          '<tr><td style="padding:4px 16px 4px 0; font-weight:700; color:#58508d; white-space:nowrap;">Protein:</td>',
          '<td class="txt-medium" style="padding:4px 0;">', esc(gi$protein_name), '</td></tr>',
          '<tr><td style="padding:4px 16px 4px 0; font-weight:700; color:#58508d; white-space:nowrap;">Length:</td>',
          '<td class="txt-small" style="padding:4px 0;">', esc(as.character(gi$length)), ' aa</td></tr>',
          if (clingen_cls != "Unknown") paste0(
          '<tr><td style="padding:4px 16px 4px 0; font-weight:700; color:#58508d; white-space:nowrap;">ClinGen:</td>',
          '<td style="padding:4px 0;">', clingen_badge_html, '</td></tr>'
          ) else "",
          {
            gr <- gene_data[gene_data$gene_name == gi$gene_name, , drop=FALSE]
            gv <- if (nrow(gr)>0 && !is.na(gr$GeVIR_pct[1])) gr$GeVIR_pct[1] else NA_real_
            if (!is.na(gv)) {
              gv_col  <- if (gv < 25) "#ef4444" else if (gv > 75) "#3b82f6" else "#64748b"
              gv_bg   <- if (gv < 25) "#fee2e2" else if (gv > 75) "#dbeafe" else "#f1f5f9"
              gv_lbl  <- if (gv < 25) paste0(round(gv,1), "th pct • missense intolerant")
                         else if (gv > 75) paste0(round(gv,1), "th pct • missense tolerant")
                         else paste0(round(gv,1), "th pct")
              gv_tip  <- paste0("GeVIR gene percentile for missense variation intolerance. ",
                                "Low = intolerant (supports PP2). High = tolerant (supports BP1). ",
                                "Source: gevirank.org")
              paste0(
                '<tr><td style="padding:4px 16px 4px 0; font-weight:700; color:#58508d; white-space:nowrap;">GeVIR:</td>',
                '<td style="padding:4px 0;">',
                '<span title="', gv_tip, '" style="background:', gv_bg, ';color:', gv_col, ';',
                'padding:3px 10px;border-radius:12px;font-size:12px;font-weight:700;cursor:help;">',
                gv_lbl, '</span>',
                ' <a href="https://www.gevirank.org/gevir/" target="_blank" ',
                'style="font-size:10px;color:#0369a1;text-decoration:none;">GeVIR &#8599;</a>',
                '</td></tr>'
              )
            } else ""
          },
        '</table>',
      '</div>'
    )
  })

  # --- Gene Info: Details cards (function, disease, links) ---
  output$geneinfo_details <- renderText({
    gi <- tryCatch(gene_info_uniprot(), error = function(e) NULL)
    if (is.null(gi)) return("")
    
    esc <- function(x) {
      x <- as.character(x)
      x <- gsub("&", "&amp;", x, fixed = TRUE)
      x <- gsub("<", "&lt;", x, fixed = TRUE)
      x <- gsub(">", "&gt;", x, fixed = TRUE)
      x <- gsub('"', "&quot;", x, fixed = TRUE)
      x
    }
    
    # --- Build External Links ---
    link_html <- paste(sapply(gi$links, function(lk) {
      paste0('<a href="', esc(lk$url), '" target="_blank" ',
             'style="display:inline-block; padding:6px 14px; margin:4px 6px 4px 0;',
             'background:linear-gradient(135deg,#003f5c,#58508d); color:#fff;',
             'border-radius:8px; font-size:13px; font-weight:600;',
             'text-decoration:none;">', esc(lk$name), ' &#8599;</a>')
    }), collapse = "\n")
    
    # --- Build Disease Table (UniProt source) ---
    if (!is.null(gi$diseases) && nrow(gi$diseases) > 0) {
      disease_rows_html <- paste(sapply(seq_len(nrow(gi$diseases)), function(i) {
        row <- gi$diseases[i, ]
        mim_cell <- if (!is.na(row$MIM) && row$MIM != "—" && row$MIM != "") {
          paste0('<a href="https://www.omim.org/entry/', esc(row$MIM), 
                 '" target="_blank" style="color:#bc5090; font-weight:600;">',
                 'MIM:', esc(row$MIM), ' &#8599;</a>')
        } else { "—" }
        
        paste0('<tr>',
               '<td style="padding:8px 10px; border-bottom:1px solid #e5e7eb; font-weight:600; min-width:140px;">', esc(row$Disease), '</td>',
               '<td style="padding:8px 10px; border-bottom:1px solid #e5e7eb; font-size:13px; max-width:280px;">', esc(row$Description), '</td>',
               '<td style="padding:8px 10px; border-bottom:1px solid #e5e7eb; white-space:nowrap;">', mim_cell, '</td>',
               '<td style="padding:8px 10px; border-bottom:1px solid #e5e7eb; font-size:13px; white-space:nowrap;">', esc(row$Prevalence), '</td>',
               '<td style="padding:8px 10px; border-bottom:1px solid #e5e7eb; font-size:12px; color:#64748b; max-width:300px;">', esc(row$Notes), '</td>',
               '</tr>')
      }), collapse = "\n")
      
      disease_html <- paste0(
        '<p style="font-size:11px;color:#94a3b8;margin:0 0 8px;">Source: UniProt</p>',
        '<div style="overflow-x:auto;">',
        '<table style="width:100%; border-collapse:collapse; font-size:14px;">',
        '<thead><tr style="background:#f1f5f9;">',
        '<th style="padding:10px; text-align:left; color:#003f5c; white-space:nowrap;">Disease (UniProt ID)</th>',
        '<th style="padding:10px; text-align:left; color:#003f5c;">Description</th>',
        '<th style="padding:10px; text-align:left; color:#003f5c; white-space:nowrap;">OMIM</th>',
        '<th style="padding:10px; text-align:left; color:#003f5c; white-space:nowrap;">Prevalence <span style="font-weight:400;font-size:11px;color:#94a3b8;">(Orphanet)</span></th>',
        '<th style="padding:10px; text-align:left; color:#003f5c;">Clinical Notes</th>',
        '</tr></thead><tbody>', disease_rows_html, '</tbody></table>',
        '</div>')
    } else {
      disease_html <- '<p style="color:#64748b; font-style:italic; font-size:13px;">No disease associations found in UniProt for this gene.</p>'
    }

    # --- ClinGen Gene-Disease Validity section (from all_assertions) ---
    clingen_val2 <- tryCatch(clingen_validity_reactive(), error = function(e) NULL)
    all_a2 <- if (!is.null(clingen_val2)) clingen_val2$all_assertions else NULL

    clingen_assertions_html <- if (!is.null(all_a2) && nrow(all_a2) > 0) {
      tier_order2 <- c("Definitive"=6,"Strong"=5,"Moderate"=4,"Limited"=3,"Disputed"=2,"Refuted"=1)
      all_a2$tn <- tier_order2[all_a2$classification]
      all_a2 <- all_a2[order(-all_a2$tn, all_a2$disease), ]

      badge_cls <- function(cls) {
        sty <- switch(cls,
          "Definitive" = "background:#d1fae5;color:#065f46;border:1px solid #6ee7b7;",
          "Strong"     = "background:#dbeafe;color:#1e40af;border:1px solid #93c5fd;",
          "Moderate"   = "background:#fef9c3;color:#713f12;border:1px solid #fde68a;",
          "Limited"    = "background:#fef3c7;color:#92400e;border:1px solid #fcd34d;",
          "Disputed"   = "background:#fee2e2;color:#991b1b;border:1px solid #fca5a5;",
          "Refuted"    = "background:#f3f4f6;color:#374151;border:1px solid #d1d5db;",
                         "background:#f1f5f9;color:#64748b;border:1px solid #cbd5e1;"
        )
        paste0('<span style="', sty, 'padding:2px 8px;border-radius:10px;font-size:11px;font-weight:700;white-space:nowrap;">', esc(cls), '</span>')
      }

      rows_html <- paste(sapply(seq_len(nrow(all_a2)), function(i) {
        row <- all_a2[i,]
        paste0('<tr>',
               '<td style="padding:7px 10px;border-bottom:1px solid #f1f5f9;font-size:13px;font-weight:600;">', esc(row$disease), '</td>',
               '<td style="padding:7px 10px;border-bottom:1px solid #f1f5f9;">', badge_cls(row$classification), '</td>',
               '<td style="padding:7px 10px;border-bottom:1px solid #f1f5f9;font-size:12px;color:#64748b;">', esc(row$moi), '</td>',
               '<td style="padding:7px 10px;border-bottom:1px solid #f1f5f9;font-size:12px;color:#94a3b8;">', esc(row$submitter), '</td>',
               '</tr>')
      }), collapse="\n")

      paste0(
        '<p style="font-size:11px;color:#94a3b8;margin:0 0 8px;">Source: ', esc(clingen_val2$source), ' · ',
        nrow(all_a2), ' assertions</p>',
        '<div style="overflow-x:auto;">',
        '<table style="width:100%;border-collapse:collapse;font-size:14px;">',
        '<thead><tr style="background:#f8fafc;">',
        '<th style="padding:8px 10px;text-align:left;color:#003f5c;">Disease</th>',
        '<th style="padding:8px 10px;text-align:left;color:#003f5c;">Validity</th>',
        '<th style="padding:8px 10px;text-align:left;color:#003f5c;">MOI</th>',
        '<th style="padding:8px 10px;text-align:left;color:#003f5c;">Submitter</th>',
        '</tr></thead><tbody>', rows_html, '</tbody></table>',
        '</div>'
      )
    } else {
      '<p style="color:#94a3b8;font-size:12px;font-style:italic;">ClinGen validity data unavailable — check ClinGen directly.</p>'
    }
    
    paste0(
      '<div style="background:#fff; border:1px solid #e5e7eb; border-radius:16px; padding:22px; margin-bottom:18px;">',
        '<div style="display:flex; align-items:center; margin-bottom:14px;">',
          '<div style="height:6px; width:72px; border-radius:6px; background:#ffa600; margin-right:14px;"></div>',
          '<h4 style="color:#003f5c; margin:0; font-size:18px;">Function</h4>',
        '</div>',
        '<p style="font-size:14px; line-height:1.7; color:#1e293b;">', esc(gi$function_text), '</p>',
        '<p style="font-size:12px; color:#94a3b8; margin-top:8px; margin-bottom:0;">Source: UniProt</p>',
      '</div>',
      
      '<div style="background:#fff; border:1px solid #e5e7eb; border-radius:16px; padding:22px; margin-bottom:18px;">',
        '<div style="display:flex; align-items:center; margin-bottom:14px;">',
          '<div style="height:6px; width:72px; border-radius:6px; background:#003f5c; margin-right:14px;"></div>',
          '<h4 style="color:#003f5c; margin:0; font-size:18px;">Involvement in Disease</h4>',
        '</div>',
        disease_html,
      '</div>',

      '<div style="background:#fff; border:1px solid #e5e7eb; border-radius:16px; padding:22px; margin-bottom:18px;">',
        '<div style="display:flex; align-items:center; justify-content:space-between; margin-bottom:14px;">',
          '<div style="display:flex; align-items:center;">',
            '<div style="height:6px; width:72px; border-radius:6px; background:#2563eb; margin-right:14px;"></div>',
            '<h4 style="color:#003f5c; margin:0; font-size:18px;">ClinGen Gene-Disease Validity</h4>',
          '</div>',
          '<a href="',
          if (!is.null(gi$hgnc_id) && nchar(gi$hgnc_id) > 0)
            paste0('https://search.clinicalgenome.org/kb/genes/', esc(gi$hgnc_id))
          else
            paste0('https://search.clinicalgenome.org/kb/genes?search=', esc(isolate(input$gene_name))),
          '" target="_blank" ',
             'style="font-size:12px;color:#0369a1;text-decoration:none;padding:3px 10px;',
             'border:1px solid #bfdbfe;border-radius:6px;white-space:nowrap;">',
             esc(isolate(input$gene_name)), ' on ClinGen &#8599;</a>',
        '</div>',
        clingen_assertions_html,
      '</div>'
    )
  })

  output$external_links_section <- renderUI({
    if (input$goButton == 0) return(NULL)
    gi <- tryCatch(gene_info_uniprot(), error = function(e) NULL)
    if (is.null(gi) || is.null(gi$links) || length(gi$links) == 0) return(NULL)
    esc <- function(x) {
      x <- as.character(x)
      x <- gsub("&", "&amp;", x, fixed = TRUE)
      x <- gsub("<", "&lt;", x, fixed = TRUE)
      x <- gsub(">", "&gt;", x, fixed = TRUE)
      x <- gsub('"', "&quot;", x, fixed = TRUE)
      x
    }
    link_html <- paste(sapply(gi$links, function(lk) {
      paste0('<a href="', esc(lk$url), '" target="_blank" ',
             'style="display:inline-block; padding:6px 14px; margin:4px 6px 4px 0;',
             'background:linear-gradient(135deg,#003f5c,#58508d); color:#fff;',
             'border-radius:8px; font-size:13px; font-weight:600;',
             'text-decoration:none;">', esc(lk$name), ' &#8599;</a>')
    }), collapse = "\n")
    HTML(paste0(
      '<div style="background:#fff; border:1px solid #e5e7eb; border-radius:16px; padding:22px; margin-bottom:18px;">',
        '<div style="display:flex; align-items:center; margin-bottom:14px;">',
          '<div style="height:6px; width:72px; border-radius:6px; background:#58508d; margin-right:14px;"></div>',
          '<h4 style="color:#003f5c; margin:0; font-size:18px;">External Links</h4>',
        '</div>',
        '<div style="display:flex; flex-wrap:wrap; gap:4px;">', link_html, '</div>',
      '</div>'
    ))
  })

  # --- NCBI gene summary for wordcloud ---
  get_ncbi_gene_summary <- function(gene_symbol) {
    cached <- cache_get("ncbi_summary", gene_symbol)
    if (!is.null(cached)) { message("[NCBI Summary] Cache hit for: ", gene_symbol); return(cached) }
    tryCatch({
      search_term <- URLencode(paste0(gene_symbol, "[Gene Name] AND human[Organism]"))
      search_url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gene&term=",
                           search_term, "&retmode=json")
      search_res <- jsonlite::fromJSON(httr::content(httr::GET(search_url), "text", encoding = "UTF-8"))
      gene_id <- search_res$esearchresult$idlist[1]
      if (is.null(gene_id)) return("")
      summary_url <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gene&id=",
                            gene_id, "&retmode=json")
      summary_res <- jsonlite::fromJSON(httr::content(httr::GET(summary_url), "text", encoding = "UTF-8"))
      result <- summary_res$result[[gene_id]]$summary
      cache_set("ncbi_summary", gene_symbol, result)
      return(result)
    }, error = function(e) return(""))
  }

  # Wordcloud plot
  output$wordcloud_plot <- renderPlot({
    gi <- tryCatch(gene_info_uniprot(), error = function(e) NULL)
    if (is.null(gi)) {
      plot.new(); text(0.5, 0.5, "Click Go to generate", col = "#94a3b8", cex = 1.4)
      return()
    }

    # Combine UniProt text + NCBI summary
    uniprot_text <- paste(gi$function_text, collapse = " ")
    if (!is.null(gi$diseases) && nrow(gi$diseases) > 0) {
      uniprot_text <- paste(uniprot_text,
                            paste(gi$diseases$Disease, gi$diseases$Description, collapse = " "))
    }
    ncbi_text <- get_ncbi_gene_summary(gi$gene_name)
    combined_text <- paste(uniprot_text, ncbi_text)

    # Clean
    clean_text <- gsub("\\(PubMed:[^)]+\\)", "", combined_text)
    clean_text <- gsub("\\[[^]]*\\]", "", clean_text)
    clean_text <- gsub("[^[:alpha:][:space:]]", " ", clean_text)

    if (nchar(trimws(clean_text)) < 10) {
      plot.new(); text(0.5, 0.5, "Not enough text for word cloud", col = "#94a3b8", cex = 1.4)
      return()
    }

    # Tokenise and drop stopwords with base R. clean_text is already
    # alphabetic-only (see the gsub above), so tm's removeNumbers and
    # removePunctuation steps were no-ops and the contraction stopwords
    # ("don't", "it's", ...) were unreachable. Same result, no tm.
    stop_en <- c("i", "me", "my", "myself", "we", "our", "ours", "ourselves", "you", "your",
                 "yours", "yourself", "yourselves", "he", "him", "his", "himself", "she", "her",
                 "hers", "herself", "it", "its", "itself", "they", "them", "their", "theirs",
                 "themselves", "what", "which", "who", "whom", "this", "that", "these", "those",
                 "am", "is", "are", "was", "were", "be", "been", "being", "have", "has", "had",
                 "having", "do", "does", "did", "doing", "would", "should", "could", "ought",
                 "cannot", "a", "an", "the", "and", "but", "if", "or", "because", "as", "until",
                 "while", "of", "at", "by", "for", "with", "about", "against", "between",
                 "into", "through", "during", "before", "after", "above", "below", "to", "from",
                 "up", "down", "in", "out", "on", "off", "over", "under", "again", "further",
                 "then", "once", "here", "there", "when", "where", "why", "how", "all", "any",
                 "both", "each", "few", "more", "most", "other", "some", "such", "no", "nor",
                 "not", "only", "own", "same", "so", "than", "too", "very")
    extra_stops <- c("gene", "protein", "encoded", "human", "results", "associated",
                     "refseq", "provided", "also", "may", "can", "two", "one",
                     "role", "involved", "required", "member", "family", "known")

    words <- strsplit(tolower(clean_text), "[[:space:]]+")[[1]]
    # nchar >= 3 matches TermDocumentMatrix's default wordLengths, which the
    # Corpus form of wordcloud() applied for us before.
    words <- words[nchar(words) >= 3 & !words %in% c(stop_en, extra_stops)]
    freq  <- sort(table(words), decreasing = TRUE)

    if (!length(freq)) {
      plot.new(); text(0.5, 0.5, "Not enough text for word cloud", col = "#94a3b8", cex = 1.4)
      return()
    }

    par(mar = c(0, 0, 0, 0))
    tryCatch({
      wordcloud::wordcloud(
        words = names(freq),
        freq  = as.numeric(freq),
        min.freq = 1,
        max.words = 80,
        random.order = FALSE,
        rot.per = 0.35,
        colors = c("#003f5c", "#58508d", "#bc5090", "#ff6361", "#ffa600"),
        scale = c(3, 0.4)
      )
    }, error = function(e) {
      plot.new(); text(0.5, 0.5, "Could not generate word cloud", col = "#94a3b8", cex = 1.4)
    })
  })

  final_plot <- reactive({
    
    if (input$goButton == 0)
      return()
    
    withProgress(message = "Loading gene data...", value = 0, {
    
    incProgress(0.05, detail = "Fetching ClinVar variants...")
    gene_clinvar_data = gene_clinvar_data()
    if (!is.null(gene_clinvar_data) && nrow(gene_clinvar_data) > 0 && "clinvar_goldstar" %in% colnames(gene_clinvar_data)) {
      if (input$clinvar_filter == "1 Star or more"){
        gene_clinvar_data_filtered = gene_clinvar_data[as.numeric(gene_clinvar_data$clinvar_goldstar) > 0, , drop = FALSE]
      } else if (input$clinvar_filter == "2 Stars or more") {
        gene_clinvar_data_filtered = gene_clinvar_data[as.numeric(gene_clinvar_data$clinvar_goldstar) > 1, , drop = FALSE]
      } else {
        gene_clinvar_data_filtered = gene_clinvar_data
      }
    } else {
      gene_clinvar_data_filtered = gene_clinvar_data
    }
    incProgress(0.15, detail = paste0("ClinVar: ", nrow(gene_clinvar_data), " variants"))
    
    incProgress(0.05, detail = "Fetching gnomAD variants...")
    gene_gnomad_data=gene_gnomad_data()
    incProgress(0.15, detail = paste0("gnomAD: ", nrow(gene_gnomad_data), " variants"))
    
    incProgress(0.05, detail = "Fetching UniProt domains & features...")
    pfam_data=pfam_data()
    
    # Derive PTM data from uniprot_data (single source of truth)
    ud <- uniprot_data()
    ptm_types <- c("mod_res", "lipid", "carbohyd", "crosslnk", "disulfid")
    if (!is.null(ud) && nrow(ud) > 0) {
      ptm_rows <- ud[ud$type %in% ptm_types, , drop = FALSE]
      if (nrow(ptm_rows) > 0) {
        gene_ptm_data <- data.frame(
          uniprot_id = ptm_rows$uniprot_id,
          location = ptm_rows$start,
          final_ptm_group = ifelse(!is.na(ptm_rows$mod_res_group), ptm_rows$mod_res_group,
                                   dplyr::case_when(
                                     ptm_rows$type == "disulfid" ~ "Disulfide bond",
                                     ptm_rows$type == "lipid"    ~ "Lipidation",
                                     ptm_rows$type == "carbohyd" ~ "Glycosylation",
                                     ptm_rows$type == "crosslnk" ~ "Cross-link",
                                     TRUE ~ "Other modification"
                                   )),
          stringsAsFactors = FALSE
        )
        # For disulfide bonds, also add the end position
        ds_rows <- ptm_rows[ptm_rows$type == "disulfid" & !is.na(ptm_rows$end) & ptm_rows$end != ptm_rows$start, ]
        if (nrow(ds_rows) > 0) {
          ds_end <- data.frame(
            uniprot_id = ds_rows$uniprot_id,
            location = ds_rows$end,
            final_ptm_group = "Disulfide bond",
            stringsAsFactors = FALSE
          )
          gene_ptm_data <- rbind(gene_ptm_data, ds_end)
        }
      } else {
        gene_ptm_data <- data.frame(uniprot_id = character(), location = numeric(), final_ptm_group = character(), stringsAsFactors = FALSE)
      }
    } else {
      gene_ptm_data <- data.frame(uniprot_id = character(), location = numeric(), final_ptm_group = character(), stringsAsFactors = FALSE)
    }
    incProgress(0.1, detail = paste0("UniProt features: ", nrow(ud), " | PTMs: ", nrow(gene_ptm_data)))
    
    # Generate all plots including AlphaFold
    incProgress(0.05, detail = "Fetching AlphaFold data...")
    # Build named REVEL score vector: position -> score (for lollipop height)
    revel_vec <- tryCatch({
      vtbl <- prefetch_state$variant_table
      if (is.data.frame(vtbl) && "Position" %in% colnames(vtbl) && "REVEL_Score" %in% colnames(vtbl)) {
        rv <- suppressWarnings(as.numeric(vtbl$REVEL_Score))
        names(rv) <- as.character(vtbl$Position)
        rv[!is.na(rv)]
      } else NULL
    }, error = function(e) NULL)

    p1 <- pfamplot(pfam_data(),uniprot_data(),gene_clinvar_data,highlight(),input$label,
                   for_plotly=TRUE,  revel_scores=revel_vec)
    p1_static <- pfamplot(pfam_data(),uniprot_data(),gene_clinvar_data,highlight(),input$label,
                          for_plotly=FALSE, revel_scores=revel_vec)
    p2 <- plot_afmps(mean_data(), highlight(), prot_length = pfam_data()$sequence$length) 
    p6 <- plot_pLDDT(af(), highlight(), prot_length = pfam_data()$sequence$length)
    incProgress(0.1, detail = "Building ClinVar/PTM/CCRS track...")
    # "Hot" track: permutation-significant ClinVar hotspot positions (gnomAD null).
    # Cache HIT from the variant-table build (same gene/cutoff/L). Guarded so a
    # miss/insufficient data simply yields an empty PS row.
    ps_positions <- tryCatch({
      L_ps <- suppressWarnings(as.integer(gene_data$mane_prot_len[gene_data$gene_name == input$gene_name][1]))
      if (is.na(L_ps) || L_ps < 1) L_ps <- pfam_data()$sequence$length
      cutoff_ps <- tryCatch(data()[[1]], error = function(e) 1e-4)
      prof_ps <- clinvar_hotspot_profile(input$gene_name, gene_clinvar_data, gene_gnomad_data, L_ps, cutoff_ps)
      if (!is.null(prof_ps)) which(prof_ps) else integer(0)
    }, error = function(e) integer(0))
    p7 <- clinvar_ccrsplot(pfam_data(),uniprot_data(),gene_clinvar_data,gene_ptm_data,gene_ccrs_data(),highlight=highlight(),ps_positions=ps_positions)
    message("[Plot] clinvar_ccrsplot generated with ", nrow(gene_ptm_data), " PTM sites")
    
    incProgress(0.1, detail = "Building gnomAD & density plots...")
    if( (nrow(gene_gnomad_data)>0) ) {
      message("[gnomAD freqplot] Using AF cutoff = ", signif(data()[[1]], 6), " | AC cutoff = ", data()[[2]])
      p5 <- gnomad_freqplot(input$gene_name, data()[[1]], highlight(), prot_length = pfam_data()$sequence$length)
    } else {
      p5 <- ggplot() + ggplot2::annotate(geom = "text", x = 0.5, y = 0.5, 
              label = "gnomAD data not available — API may be temporarily overloaded, try again", 
              size = 4.5, color = "#94a3b8", fontface = "italic") +
            labs(y = "gnomAD\nFreq") +
            theme_bw(base_size = vv_medium) + theme_vv() +
            theme(axis.title.x = element_blank(), axis.text = element_blank(), 
                  axis.ticks = element_blank(), panel.grid = element_blank())
    }
    
    if( (nrow(gene_gnomad_data)>0) ) {
      # Safely subset ClinVar to missense only
      cv_missense <- if (!is.null(gene_clinvar_data_filtered) && is.data.frame(gene_clinvar_data_filtered) && 
                         nrow(gene_clinvar_data_filtered) > 0 && "type" %in% colnames(gene_clinvar_data_filtered)) {
        gene_clinvar_data_filtered[gene_clinvar_data_filtered$type=="missense_variant", , drop = FALSE]
      } else {
        data.frame(prot_pos = numeric(), stringsAsFactors = FALSE)
      }
      p4 <- densityplot(gene_gnomad_data, cv_missense, pfam_data$sequence$length, data()[[2]], highlight(), gene_ptm_data, gene_ccrs_data(), user_path_variants())
    } else {
      p4 <- ggplot() + ggplot2::annotate(geom = "text", x = 0.5, y = 0.5, 
              label = "Mutation density data not available — requires gnomAD data", 
              size = 4.5, color = "#94a3b8", fontface = "italic") +
            labs(y = "Mutation\nDensity") +
            theme_bw(base_size = vv_medium) + theme_vv() +
            theme(axis.title.x = element_blank(), axis.text = element_blank(), 
                  axis.ticks = element_blank(), panel.grid = element_blank())
    }
    
    cs <- tryCatch(consurf_score(), error = function(e) data.frame())
    if (is.data.frame(cs) && nrow(cs) > 0) {
      p3 <- conservplot(cs, pfam_data$sequence$length, highlight())
    } else {
      cs_msg <- if (!is.null(input$consurf_file)) {
        "Could not parse uploaded ConSurf file.\nCheck format and try again."
      } else {
        uid <- tryCatch(as.character(gene_attrib()$uniprot_id[1]), error = function(e) "")
        paste0("No ConSurf-DB entry found for ", input$gene_name,
               if (nchar(uid) > 0) paste0(" (", uid, ")") else "",
               ".\nNo PDB structure available or gene not in ConSurf-DB.\n",
               "Upload a ConSurf grades file manually to view this track.")
      }
      p3 <- ggplot() +
            ggplot2::annotate(geom = "text", x = 0.5, y = 0.5,
              label = cs_msg, size = 3.8, color = "#ef4444",
              fontface = "italic", hjust = 0.5, vjust = 0.5) +
            labs(y = "Conservation") +
            theme_bw(base_size = vv_medium) + theme_vv() +
            theme(axis.title.x = element_blank(), axis.text = element_blank(),
                  axis.ticks = element_blank(), panel.grid = element_blank())
    }

    # Build p8: Multi-Conservation track (UCSC: PhyloP100V, PhyloP470M, PhastCons, GERP++)
    # Only built when checkbox is selected — avoids firing UCSC fetch otherwise
    # p8        = plotly widget  (for interactive HPlot via subplot)
    # p8_static = ggplot object  (for static SPlot via cowplot — htmlwidgets not allowed)
    p8 <- NULL
    p8_static <- NULL
    if ("multiconservation" %in% input$plotselection) {
      cons_data <- tryCatch(conservation_scores(), error = function(e) {
        message("[MultiCons] reactive error: ", e$message); NULL
      })
      prot_len_mc <- tryCatch(pfam_data()$sequence$length, error = function(e) 600)
      p8 <- plot_multiconservation(cons_data, prot_len_mc, highlight())

      # Static ggplot version for PDF/PNG download — plotly widgets cannot be
      # passed to cowplot::plot_grid(), so we build a matching ggplot version
      p8_static <- plot_multiconservation_static(cons_data, prot_len_mc, highlight())
    }

    # Build plot list - AlphaFold always at top, then selected plots
    plotlist <- list(p6)  # Start with AlphaFold pLDDT (always shown)
    
    # Add selected plots based on checkbox inputs
    if("freq" %in% input$plotselection) {
      plotlist <- c(plotlist, list(p5))  # gnomAD Frequency
    }
    
    if("density" %in% input$plotselection) {
      plotlist <- c(plotlist, list(p4))  # Mutation Density
    }
    
    if("clinvar" %in% input$plotselection) {
      plotlist <- c(plotlist, list(p2))  # AF Mean Pathogenicity
    }
    
    if("clinvar_ptm" %in% input$plotselection) {
      plotlist <- c(plotlist, list(p7))  # ClinVar / PTM / CCRS
    }
    
    if (is.data.frame(cs) && nrow(cs) > 0) {
      plotlist <- c(plotlist, list(p3))  # ConSurf (auto-shown when file uploaded)
    }

    # Multi-conservation track — inserted between CCRS and UniProt Domains
    if("multiconservation" %in% input$plotselection && !is.null(p8)) {
      plotlist <- c(plotlist, list(p8))  # PhyloP / PhastCons / GERP++ from UCSC
    }
    
    # Always include the Uniprot Domains plot at bottom
    plotlist <- c(plotlist, list(p1))
    
    # Remove any NULL plots
    plotlist <- plotlist[!sapply(plotlist, is.null)]
    
    # Create final plot — equal panel heights like original working version
    HPlot <- plotly::subplot(
      plotlist,
      nrows  = length(plotlist),
      shareX = TRUE,
      titleY = TRUE,
      margin = c(0.02, 0.02, 0.02, 0.02)
    )
    
    # Plotly variant labels via layout(annotations) — matches old working approach.
    # Stems/dots are drawn by ggplot (ggplotly converts them correctly).
    # Only labels need special treatment because ggplotly ignores angle=.
    if (input$label == "Yes" && nrow(highlight()) > 0) {
      local({
        h <- tryCatch(highlight(), error = function(e) data.frame())
        if (nrow(h) == 0) return(invisible(NULL))
        prot_len <- tryCatch(pfam_data()$sequence$length, error = function(e) 600L)
        h <- h[!is.na(h$prot_pos) & h$prot_pos >= 0 & h$prot_pos <= prot_len, , drop=FALSE]
        if (nrow(h) == 0) return(invisible(NULL))

        n_pan      <- length(plotlist)
        y_axis_ref <- if (n_pan == 1) "y" else paste0("y", n_pan)

        aa_col <- c(D="#e04040",E="#e04040",H="#4472c4",K="#4472c4",R="#4472c4",
                    S="#2ca02c",T="#2ca02c",N="#2ca02c",Q="#2ca02c",C="#2ca02c",
                    F="#e67e22",W="#e67e22",Y="#e67e22",
                    A="#8e44ad",V="#8e44ad",I="#8e44ad",L="#8e44ad",M="#8e44ad",G="#8e44ad",
                    P="#8B4513")
        bare       <- sub("^p\\.", "", h$Mutation)
        var_aa     <- toupper(substr(bare, nchar(bare), nchar(bare)))
        h$lbl_col  <- ifelse(var_aa %in% names(aa_col), aa_col[var_aa], "#555555")

        # Stagger label y-levels (same as old script)
        stagger_levels <- c(3.85, 4.05, 4.22, 4.36, 4.42, 4.46)
        min_gap <- prot_len * 0.05
        h <- h[order(h$prot_pos), , drop=FALSE]
        h$label_y    <- stagger_levels[1]
        h$stagger_idx <- 1L
        if (nrow(h) > 1) {
          for (j in 2:nrow(h)) {
            gap <- h$prot_pos[j] - h$prot_pos[j-1]
            if (gap < min_gap) {
              h$stagger_idx[j] <- (h$stagger_idx[j-1] %% length(stagger_levels)) + 1L
            } else {
              h$stagger_idx[j] <- 1L
            }
            h$label_y[j] <- stagger_levels[h$stagger_idx[j]]
          }
        }

        annotations <- lapply(seq_len(nrow(h)), function(i) {
          list(x=h$prot_pos[i], y=h$label_y[i],
               text=paste0("<b>", as.character(h$Mutation[i]), "</b>"),
               xref="x", yref=y_axis_ref,
               showarrow=FALSE, textangle=-65,
               font=list(size=8, family="Times New Roman", color=h$lbl_col[i]),
               xanchor="left", yanchor="bottom")
        })

        # Protein name (caption not rendered by ggplotly)
        HPlot <<- HPlot %>% plotly::layout(
          annotations = annotations
        )
      })
    }
    
    incProgress(0.15, detail = "Assembling final visualization...")
    
    # Also create static version for download (with ggplot labels instead of plotly annotations)
    # IMPORTANT: plotly htmlwidgets cannot go into cowplot::plot_grid().
    # Rebuild the static plotlist using only ggplot objects:
    #   - p8 (plotly) is replaced with p8_static (ggplot)
    #   - p1 (plotly domain bar) is replaced with p1_static (ggplot)
    static_plotlist <- list(p6)  # pLDDT (ggplot)
    if ("freq"       %in% input$plotselection) static_plotlist <- c(static_plotlist, list(p5))
    if ("density"    %in% input$plotselection) static_plotlist <- c(static_plotlist, list(p4))
    if ("clinvar"    %in% input$plotselection) static_plotlist <- c(static_plotlist, list(p2))
    if ("clinvar_ptm" %in% input$plotselection) static_plotlist <- c(static_plotlist, list(p7))
    if (is.data.frame(cs) && nrow(cs) > 0)
      static_plotlist <- c(static_plotlist, list(p3))
    if ("multiconservation" %in% input$plotselection && !is.null(p8_static))
      static_plotlist <- c(static_plotlist, list(p8_static))  # ggplot, not plotly
    static_plotlist <- c(static_plotlist, list(p1_static))   # domain bar static version
    static_plotlist <- static_plotlist[!sapply(static_plotlist, is.null)]
    aligned <- cowplot::align_plots(plotlist = static_plotlist, align = "v", axis = "lr")
    SPlot <- plot_grid(plotlist = aligned, ncol = 1)
    
    incProgress(0.05, detail = "Done!")
    
    list(HTMLversion = HPlot, GGversion = SPlot, n_panels = length(plotlist))
    
    })  # end withProgress
  })
  
  output$mplot  <- renderPlotly({
    fp <- final_plot()
    p  <- fp$HTMLversion
    p %>% plotly::config(
      displayModeBar = TRUE,
      modeBarButtonsToAdd = list("resetScale2d"),
      modeBarButtonsToRemove = list("lasso2d", "select2d"),
      displaylogo = FALSE
    )
  })

  # ── gnomAD raw data download ──────────────────────────────────────────────
  output$download_gnomad_raw <- downloadHandler(
    filename = function() {
      gene  <- tryCatch(input$gene_name, error = function(e) "gene")
      paste0("VarViz_", gene, "_gnomAD_raw_", format(Sys.Date(), "%Y%m%d"), ".tsv")
    },
    content = function(file) {
      gd <- tryCatch(gene_gnomad_data(), error = function(e) NULL)
      if (is.null(gd) || nrow(gd) == 0) {
        write.table(data.frame(message = "No gnomAD data available for this gene."),
                    file, sep = "\t", row.names = FALSE, quote = FALSE)
        return()
      }
      # Re-fetch raw API JSON to get variant_id and all fields
      gene_name  <- tryCatch(input$gene_name, error = function(e) "")
      json_raw   <- tryCatch(query_gnomad_api(gene_name), error = function(e) NULL)
      if (is.null(json_raw) || length(json_raw$data$gene$variants) == 0) {
        # Fall back to already-parsed gene_gnomad_data
        out <- gd
        out$Gene <- gene_name
        out$Source <- "VarViz_parsed"
        write.table(out, file, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
        return()
      }
      # Parse all fields from raw JSON including variant_id and both exome+genome
      variants <- json_raw$data$gene$variants
      pop_val <- function(pops, pop_id, field) {
        if (is.null(pops) || length(pops) == 0) return(NA_real_)
        for (p in pops) {
          if (identical(p$id, pop_id)) {
            v <- p[[field]]
            return(if (!is.null(v)) as.numeric(v) else NA_real_)
          }
        }
        NA_real_
      }
      rows <- lapply(variants, function(v) {
        ex <- v$exome; ge <- v$genome
        ex_pops <- if (!is.null(ex$populations)) ex$populations else list()
        ge_pops <- if (!is.null(ge$populations)) ge$populations else list()
        data.frame(
          Gene            = gene_name,
          Variant_ID      = if (!is.null(v$variant_id)) v$variant_id else NA_character_,
          HGVSp           = if (!is.null(v$hgvsp))     v$hgvsp      else NA_character_,
          Exome_AC        = if (!is.null(ex$ac))  as.integer(ex$ac)  else NA_integer_,
          Exome_AN        = if (!is.null(ex$an))  as.integer(ex$an)  else NA_integer_,
          Exome_AF        = if (!is.null(ex$af))  as.numeric(ex$af)  else NA_real_,
          Exome_Nhomalt   = if (!is.null(ex$ac_hom)) as.integer(ex$ac_hom) else NA_integer_,
          Genome_AC       = if (!is.null(ge$ac))  as.integer(ge$ac)  else NA_integer_,
          Genome_AN       = if (!is.null(ge$an))  as.integer(ge$an)  else NA_integer_,
          Genome_AF       = if (!is.null(ge$af))  as.numeric(ge$af)  else NA_real_,
          Genome_Nhomalt  = if (!is.null(ge$ac_hom)) as.integer(ge$ac_hom) else NA_integer_,
          Exome_AF_AFR    = pop_val(ex_pops, "afr", "af"),
          Exome_AF_NFE    = pop_val(ex_pops, "nfe", "af"),
          Exome_AF_EAS    = pop_val(ex_pops, "eas", "af"),
          Exome_AF_SAS    = pop_val(ex_pops, "sas", "af"),
          Exome_AF_AMR    = pop_val(ex_pops, "amr", "af"),
          Exome_AF_FIN    = pop_val(ex_pops, "fin", "af"),
          Genome_AF_AFR   = pop_val(ge_pops, "afr", "af"),
          Genome_AF_NFE   = pop_val(ge_pops, "nfe", "af"),
          Genome_AF_EAS   = pop_val(ge_pops, "eas", "af"),
          Genome_AF_SAS   = pop_val(ge_pops, "sas", "af"),
          Genome_AF_AMR   = pop_val(ge_pops, "amr", "af"),
          Genome_AF_FIN   = pop_val(ge_pops, "fin", "af"),
          stringsAsFactors = FALSE
        )
      })
      out <- do.call(rbind, rows)
      write.table(out, file, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
      message("[gnomAD download] Wrote ", nrow(out), " variants for ", gene_name)
    }
  )

  # downloadHandler 
  output$down <- downloadHandler(
    filename =  function() {
      paste("VarViz",input$gene_name, input$format, sep=".")
    },
    content = function(file) {
      # Count number of subplot panels for height scaling
      n_panels <- final_plot()$n_panels
      plot_height <- max(8, 2.5 * n_panels)
      plot_width  <- 12
      
      if(input$format == "png")
        png(file, width = plot_width, height = plot_height, units = "in", res = 300) else if(input$format == "jpeg")
        jpeg(file, width = plot_width, height = plot_height, units = "in", res = 300, quality = 95) else
        pdf(file, width = plot_width, height = plot_height)
      
      # Use cowplot::ggdraw to wrap the composite plot and add a border
      bordered <- cowplot::ggdraw() +
        cowplot::draw_plot(final_plot()$GGversion, x = 0.01, y = 0.01, width = 0.98, height = 0.98) +
        ggplot2::theme(
          plot.background = ggplot2::element_rect(color = "#333333", linewidth = 1.2, fill = NA),
          plot.margin = ggplot2::margin(4, 4, 4, 4, "mm")
        )
      
      print(bordered)
      dev.off()
    } 
  )
  
})
