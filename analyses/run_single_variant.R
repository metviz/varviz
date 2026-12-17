#!/usr/bin/env Rscript
# run_single_variant.R — classify variants headlessly, exactly as the app does.
#
# Drives build_variant_table(), the same function server.R calls, so the output
# is what the UI would render. Useful for checking a fix without clicking
# through the browser, and for diffing a variant across releases.
#
# Usage:
#   Rscript analyses/run_single_variant.R SLC6A1 p.Ala305Thr,p.Ala305Val
#   Rscript analyses/run_single_variant.R CASR p.Arg185Gln --inh=biallelic --prev=100000
#   Rscript analyses/run_single_variant.R POLR3A p.Gly854Arg --out=/tmp/polr3a.tsv
#   Rscript analyses/run_single_variant.R SLC6A1 p.Ala305Thr --plot=/tmp/slc6a1.png
#   Rscript analyses/run_single_variant.R BMPR2 p.Glu376Lys --denovo=denovo_confirmed
#   Rscript analyses/run_single_variant.R --self-test      # arg parsing only, no network
#
# Options
#   --inh=       monoallelic | biallelic          (default monoallelic)
#   --prev=      prevalence, 1 in N               (2000)
#   --hetA=      allelic heterogeneity            (0.2)
#   --hetG=      genetic heterogeneity            (1)
#   --pen=       penetrance                       (0.5)
#   --pop=       population size                  (251496)
#   --ci=        confidence interval              (0.95)
#   --af_cutoff= max credible allele frequency    (1e-04)
#   --ac_cutoff= max credible allele count        (34)
#   --denovo=    not_denovo | denovo_assumed |    (not_denovo)
#                denovo_confirmed                 -> PM6 / PS2
#   --seg=       none | pp1 | pp1_moderate |      (none)
#                pp1_strong                       -> PP1 tiers
#   --out=       write the variant table as TSV, with the same commented
#                run-parameter header the app export writes
#   --plot=      write the track stack as .png or .pdf (pLDDT, AF pathogenicity,
#                gnomAD frequency, mutation density, ClinVar/PTM/CCRS/Hot,
#                domain bar) -- the same panels and builders the app uses
#   --width=     plot width in inches             (11)
#   --height=    plot height in inches            (14)
#   --dpi=       raster resolution                (150)
#   --label=     variant label style passed to pfamplot()
#
# Defaults match the app's own: monoallelic, prevalence 1 in 2000, hetA 0.2,
# hetG 1, penetrance 0.5, pop 251496, CI 0.95, af_cutoff 1e-4, ac_cutoff 34.
#
# --denovo and --seg carry the evidence a clinician supplies per card in the UI.
# They were previously unreachable here: denovo_status was pinned to the literal
# "not_denovo" at the call site and segregation was never passed, so PS2, PM6 and
# the PP1 tiers could not fire headlessly whatever the caller intended.
# Run from the project root — server.R sources by relative path.

DEFAULTS <- list(inh = "monoallelic", prev = 2000, hetA = 0.2, hetG = 1,
                 pen = 0.5, pop = 251496, ci = 0.95,
                 af_cutoff = 1e-04, ac_cutoff = 34,
                 denovo = "not_denovo", seg = "none",
                 out = "", plot = "", width = 11, height = 14, dpi = 150,
                 label = "")

# The engine reads these through switch()/== comparisons, so an unrecognised
# value is not an error there — it simply scores nothing, which reads back as
# "the evidence did not help" rather than "you mistyped the flag". Validate here.
DENOVO_VALUES <- c("not_denovo", "denovo_assumed", "denovo_confirmed")
SEG_VALUES <- c("none", "pp1", "pp1_moderate", "pp1_strong")

# Flags are --key=value; the two positionals are gene and a comma-separated
# variant list. Numeric defaults decide which values get coerced, so a typo in a
# flag name is an error rather than a silently ignored argument.
parse_args <- function(argv) {
  p <- DEFAULTS
  flags <- grepl("^--", argv)
  for (a in argv[flags]) {
    kv <- sub("^--", "", a)
    if (!grepl("=", kv)) next
    k <- sub("=.*$", "", kv); v <- sub("^[^=]*=", "", kv)
    if (!k %in% names(p)) stop("unknown flag --", k, " (known: ",
                               paste(names(p), collapse = ", "), ")")
    p[[k]] <- if (is.numeric(DEFAULTS[[k]])) as.numeric(v) else v
  }
  if (!p$denovo %in% DENOVO_VALUES)
    stop("unknown --denovo value '", p$denovo, "' (known: ",
         paste(DENOVO_VALUES, collapse = ", "), ")")
  if (!p$seg %in% SEG_VALUES)
    stop("unknown --seg value '", p$seg, "' (known: ",
         paste(SEG_VALUES, collapse = ", "), ")")
  pos <- argv[!flags]
  if (length(pos) < 2) stop("need a gene and at least one variant")
  p$gene <- pos[1]
  p$variants <- trimws(strsplit(paste(pos[-1], collapse = ","), ",")[[1]])
  p$variants <- p$variants[nzchar(p$variants)]
  p
}

argv <- commandArgs(trailingOnly = TRUE)

if ("--self-test" %in% argv) {
  a <- parse_args(c("SLC6A1", "p.Ala305Thr,p.Ala305Val"))
  stopifnot(a$gene == "SLC6A1", length(a$variants) == 2, a$inh == "monoallelic", a$prev == 2000)
  b <- parse_args(c("CASR", "p.Arg185Gln", "--inh=biallelic", "--prev=1e5"))
  stopifnot(b$inh == "biallelic", b$prev == 1e5, is.numeric(b$prev))
  c3 <- parse_args(c("X", "p.A1B", "p.C2D"))          # variants as separate words
  stopifnot(length(c3$variants) == 2)
  stopifnot(inherits(try(parse_args(c("X", "p.A1B", "--nope=1")), silent = TRUE), "try-error"))
  d <- parse_args(c("X", "p.A1B", "--plot=/tmp/x.png", "--dpi=300"))
  stopifnot(d$plot == "/tmp/x.png", d$dpi == 300, is.numeric(d$dpi))
  e <- parse_args(c("X", "p.A1B", "--denovo=denovo_confirmed", "--seg=pp1_strong"))
  stopifnot(e$denovo == "denovo_confirmed", e$seg == "pp1_strong")
  stopifnot(parse_args(c("X", "p.A1B"))$denovo == "not_denovo",
            parse_args(c("X", "p.A1B"))$seg == "none")
  stopifnot(inherits(try(parse_args(c("X", "p.A1B", "--denovo=de_novo")), silent = TRUE), "try-error"),
            inherits(try(parse_args(c("X", "p.A1B", "--seg=PP1")), silent = TRUE), "try-error"))
  cat("self-test OK\n"); quit(status = 0)
}

p <- parse_args(argv)

# AlphaFold EBI answers 403 to download.file()'s default libcurl user-agent and
# 200 once one is set. Without this the per-gene AlphaMissense substitutions CSV
# never arrives, the engine falls back to MyVariant/dbNSFP, and the two sources
# disagree by enough to move a call. Set before server.R is sourced, because the
# fetch happens during the pipeline below.
# Set unconditionally. R ships a non-empty default ("R (4.6.1 ...)"), so a
# `if unset` guard never fires, yet download.file() does not put that default on
# the wire -- libcurl sends its own, which is what EBI rejects. Assigning the
# option is what makes download.file send a user-agent at all.
options(HTTPUserAgent = sprintf("VarViz/%s R/%s",
                                tryCatch(readLines("VERSION", warn = FALSE)[1],
                                         error = function(e) "dev"),
                                getRversion()))

suppressMessages(source("server.R"))
`%||%` <- function(a, b) if (is.null(a)) b else a

uid <- as.character(gene_data$uniprot_id[gene_data$gene_name == p$gene][1])
if (is.na(uid) || !nzchar(uid)) stop("no UniProt accession for gene ", p$gene)

# The transcript dbNSFP's per-transcript arrays were indexed on. Reads are already
# MANE-aware; naming it here is what lets an export say which isoform produced its
# predictor scores. NA when gene_data carries no MANE entry, which is reported
# rather than silently dropped, because the scores then came from the first
# element rather than from a chosen transcript.
mane_tx <- mane_tx_for_gene(p$gene)
cat(sprintf("VarViz %s | %s (%s) | MANE %s | %d variant(s) | %s, 1 in %s, penetrance %s\n",
            VARVIZ_VERSION, p$gene, uid, if (is.na(mane_tx)) "unresolved" else mane_tx,
            length(p$variants), p$inh, format(p$prev, big.mark = ","), p$pen))
cat(sprintf("de novo: %s | cosegregation: %s\n\n", p$denovo, p$seg))

pfam_d    <- extract_pfam(uid)
if (is.null(pfam_d)) stop("UniProt fetch failed for ", uid, " — cannot score without prot_len")

# Same gate the app applies: a variant whose stated reference residue is not
# what the canonical sequence carries is scored at the wrong position.
mm <- check_reference_residues(p$variants, pfam_d$sequence$value, p$gene)
if (!is.null(mm)) {
  for (i in seq_len(nrow(mm)))
    cat(sprintf("SKIPPED %s — position %d carries %s, not %s\n",
                mm$variant[i], mm$pos[i], mm$found[i], mm$stated[i]))
  p$variants <- setdiff(p$variants, mm$variant)
  if (!length(p$variants)) stop("no variants left after the reference check")
  cat("\n")
}

nm <- non_missense_class(p$variants)
syn <- !is.na(nm)
if (any(syn)) {
  cat(sprintf("SKIPPED %s — %s, not scored\n", p$variants[syn], nm[syn]), sep = "")
  p$variants <- p$variants[!syn]
  if (!length(p$variants)) stop("no variants left: all input was synonymous or nonsense")
  cat("\n")
}

hl <- data.frame(Mutation = p$variants,
                 prot_pos = sapply(p$variants, extract_protein_position),
                 gene = p$gene, stringsAsFactors = FALSE)
afs_p <- am_csv_path(uid)
cg    <- fetch_clingen_validity(p$gene)

af_d      <- extract_alphafold_plddt(uid)
mean_d    <- get_mean_pathogenicity(uid)
afs_d     <- if (file.exists(afs_p)) data.table::fread(afs_p) else NULL
gnomad_d  <- extract_gnomad(p$gene)
clinvar_d <- extract_clinvar(p$gene)
uniprot_d <- extract_uniprot_feature_data(uid)
ccrs_d    <- extract_ccrs(p$gene, pfam_d$primaryAccession)

vtbl <- build_variant_table(
  hl, af_d, mean_d, afs_d, gnomad_d, clinvar_d,
  pfam_d, uniprot_d, ccrs_d,
  af_cutoff = p$af_cutoff, ac_cutoff = p$ac_cutoff,
  clinvar_missense = NULL, consurf_data = NULL,
  denovo_status = p$denovo, segregation = p$seg,
  inh_param = p$inh, cutoff_method = "calc_af",
  prevalence_1_in_n = p$prev, allelic_het = p$hetA, genetic_het = p$hetG,
  penetrance = p$pen, pop_size = p$pop, conf_interval = p$ci,
  clingen_disease_param = cg$disease %||% "", clingen_moi_param = cg$moi %||% "",
  consurf_file_name = "")

# Which AlphaMissense source actually answered. The engine prefers the AlphaFold
# per-gene CSV and falls back to MyVariant/dbNSFP when it is unavailable; the two
# differ in precision and in whether a PP3 raise is recorded, so a run that does
# not name its source cannot be compared with an app export.
.am_src <- if ("AM_Source" %in% names(vtbl)) unique(as.character(vtbl$AM_Source)) else character(0)
.am_src <- .am_src[nzchar(.am_src) & !is.na(.am_src)]
if (length(.am_src) && !all(.am_src == "AlphaFold"))
  cat(sprintf("\n[WARN] AM source fallback: %s, not AlphaFold. The AlphaMissense\n",
              paste(.am_src, collapse = ", ")),
      "       substitutions CSV did not load, so scores and any PP3 raise may\n",
      "       differ from the application for the same variant.\n", sep = "")

SHOW <- c("AM_Source", "ClinVar", "ClinVar_Stars", "ClinVar_Name", "ClinVar_Trait", "ClinVar_Match",
          "gnomAD_AF", "gnomAD_AC", "CCRS", "Domain", "MDS_Score",
          "ACMG_Tags", "ACMG_PM1_Pathway", "PM1_Derivation",
          "ClinGen_Disease", "ClinGen_MOI", "ClinGen_Class",
          "Final_ACMG_Tags", "Final_Classification", "Final_Points")
cat("\n")
for (i in seq_len(nrow(vtbl))) {
  cat("=== ", as.character(vtbl$Variant[i]), " ===\n", sep = "")
  # Gene-level, so it is printed rather than joined onto the table: a new column
  # would break the "diff a headless run against an app export" promise the TSV
  # writer below makes. It goes in the run-parameter header instead.
  cat(sprintf("  %-20s %s\n", "MANE_Transcript",
              if (is.na(mane_tx)) "unresolved" else mane_tx))
  for (f in intersect(SHOW, colnames(vtbl))) {
    v <- as.character(vtbl[[f]][i])
    if (length(v) && !is.na(v) && nzchar(v)) cat(sprintf("  %-20s %s\n", f, v))
  }
}

# ── TSV, with the app's own run-parameter header ────────────────────────────
# Same shape the download button writes, so a headless run and an app export can
# be diffed directly. Empty parameters are dropped, as they are in the app.
if (nzchar(p$out)) {
  hdr_val <- function(col) {
    if (!col %in% colnames(vtbl) || nrow(vtbl) == 0) return("")
    v <- vtbl[[col]][1]
    if (is.null(v) || is.na(v)) "" else as.character(v)
  }
  meta <- c(
    "varviz_version"        = VARVIZ_VERSION,
    "run"                   = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
    "source"                = "analyses/run_single_variant.R",
    "gene"                  = p$gene,
    "variants_requested"    = paste(p$variants, collapse = ", "),
    "variants"              = as.character(nrow(vtbl)),
    "mane_transcript"       = if (is.na(mane_tx)) "unresolved" else mane_tx,
    "am_source"             = paste(unique(.am_src), collapse = ", "),
    "denovo_status"         = p$denovo,
    "segregation"           = p$seg,
    "inheritance"           = hdr_val("Analysis_Inheritance"),
    "prevalence"            = hdr_val("Analysis_Prevalence"),
    "allelic_heterogeneity" = hdr_val("Analysis_Allelic_Het"),
    "genetic_heterogeneity" = hdr_val("Analysis_Genetic_Het"),
    "penetrance"            = hdr_val("Analysis_Penetrance"),
    "af_cutoff"             = hdr_val("Analysis_AF_Cutoff"),
    "ac_cutoff"             = hdr_val("Analysis_AC_Cutoff"),
    "clingen_disease"       = hdr_val("ClinGen_Disease"),
    "clingen_moi"           = hdr_val("ClinGen_MOI"),
    "clingen_classification"= hdr_val("ClinGen_Class"))
  meta <- meta[nzchar(meta)]
  # Classification columns, matching what the application's TSV download writes.
  # The runner previously emitted the evidence table without a verdict, so a
  # headless export could not be compared with an app export column for column.
  .tags <- lapply(seq_len(nrow(vtbl)), function(i) {
    t <- trimws(strsplit(as.character(vtbl$ACMG_Tags[i]), ",")[[1]]); t[nzchar(t)]
  })
  .pw <- if ("ACMG_PM1_Pathway" %in% names(vtbl)) as.character(vtbl$ACMG_PM1_Pathway) else rep("", nrow(vtbl))
  # acmg_blind() needs all four arguments. The AlphaMissense Pathogenic cap is
  # outcome-aware, so a PP3 tier reverted because the FULL pass would have
  # reached Pathogenic must not be inherited by a blind pass that cannot. Given
  # only (tags, pathway) the function silently keeps the capped tier and reports
  # a lower blind score than the app and the published harness do -- CASR
  # p.Gly509Arg read VUS-High 4 here against Likely Pathogenic 6 live.
  .pre <- if ("ACMG_AM_PP3_Precap" %in% names(vtbl)) as.character(vtbl$ACMG_AM_PP3_Precap) else rep("", nrow(vtbl))
  .rf  <- if ("ACMG_AM_Raised_From" %in% names(vtbl)) as.character(vtbl$ACMG_AM_Raised_From) else rep("", nrow(vtbl))
  # Bound outside Map(): its lambda has its own `p` (the pre-cap tag). The gene
  # is what lets acmg_blind() apply the VCEP maximum-strength cap to this pass.
  .gene_for_blind <- p$gene
  .full  <- lapply(.tags, function(t) tryCatch(classify_acmg(t), error = function(e) NULL))
  .blind <- Map(function(t, w, p, r) tryCatch(
                  acmg_blind(t, w, p, if (nzchar(r)) as.integer(r) else NA_integer_, .gene_for_blind),
                  error = function(e) NULL), .tags, .pw, .pre, .rf)
  pick <- function(l, f, default) vapply(l, function(x) if (is.null(x)) default else f(x), default)
  vtbl$Final_ACMG_Tags      <- vapply(.tags, paste, character(1), collapse = ", ")
  vtbl$Final_Classification <- pick(.full,  function(x) as.character(x$classification)[1], NA_character_)
  vtbl$Final_Points         <- pick(.full,  function(x) as.integer(x$pts)[1], NA_integer_)
  vtbl$Blind_ACMG_Tags      <- pick(.blind, function(x) paste(x$tags, collapse = ", "), NA_character_)
  vtbl$Blind_Classification <- pick(.blind, function(x) as.character(x$classification)[1], NA_character_)
  vtbl$Blind_Points         <- pick(.blind, function(x) as.integer(x$pts)[1], NA_integer_)
  vtbl$ClinVar_Withheld     <- pick(.blind, function(x) paste(x$withheld, collapse = ", "), NA_character_)

  con <- file(p$out, open = "wt"); on.exit(close(con), add = TRUE)
  writeLines(c("# VarViz variant summary",
               if (length(meta)) paste0("# ", names(meta), ": ", unname(meta)), "#"), con)
  write.table(vtbl, con, sep = "\t", row.names = FALSE, quote = FALSE, na = "")
  cat("\nwrote ", p$out, " (", nrow(vtbl), " rows x ", ncol(vtbl), " cols)\n", sep = "")
}

# ── Plots, using the app's own builders ─────────────────────────────────────
if (nzchar(p$plot)) {
  L <- pfam_data_len <- pfam_d$sequence$length
  ud <- uniprot_d
  ptm_types <- c("mod_res", "lipid", "carbohyd", "crosslnk", "disulfid")
  gene_ptm_data <- if (!is.null(ud) && nrow(ud) > 0) {
    pr <- ud[ud$type %in% ptm_types, , drop = FALSE]
    if (nrow(pr) > 0)
      data.frame(uniprot_id = pr$uniprot_id, location = pr$start,
                 final_ptm_group = ifelse(!is.na(pr$mod_res_group), pr$mod_res_group, pr$type),
                 stringsAsFactors = FALSE)
    else data.frame(uniprot_id = character(), location = numeric(),
                    final_ptm_group = character(), stringsAsFactors = FALSE)
  } else data.frame(uniprot_id = character(), location = numeric(),
                    final_ptm_group = character(), stringsAsFactors = FALSE)

  # Same "Hot" row the app draws: permutation-significant ClinVar hotspots.
  ps_positions <- tryCatch({
    L_ps <- suppressWarnings(as.integer(gene_data$mane_prot_len[gene_data$gene_name == p$gene][1]))
    if (is.na(L_ps) || L_ps < 1) L_ps <- L
    prof <- clinvar_hotspot_profile(p$gene, clinvar_d, gnomad_d, L_ps, p$af_cutoff)
    if (!is.null(prof)) which(prof) else integer(0)
  }, error = function(e) integer(0))

  panels <- list(
    tryCatch(plot_pLDDT(af_d, hl, prot_length = L), error = function(e) NULL),
    tryCatch(plot_afmps(mean_d, hl, prot_length = L), error = function(e) NULL),
    if (!is.null(gnomad_d) && nrow(gnomad_d) > 0)
      tryCatch(gnomad_freqplot(p$gene, p$af_cutoff, hl, prot_length = L), error = function(e) NULL),
    tryCatch(densityplot(gnomad_d, clinvar_d, L, p$ac_cutoff, hl, gene_ptm_data, ccrs_d, NULL),
             error = function(e) NULL),
    tryCatch(clinvar_ccrsplot(pfam_d, uniprot_d, clinvar_d, gene_ptm_data, ccrs_d,
                              highlight = hl, ps_positions = ps_positions),
             error = function(e) NULL),
    tryCatch(pfamplot(pfam_d, uniprot_d, clinvar_d, hl, p$label, for_plotly = FALSE),
             error = function(e) NULL))
  panels <- panels[!sapply(panels, is.null)]
  if (!length(panels)) stop("every panel failed to build")

  aligned <- cowplot::align_plots(plotlist = panels, align = "v", axis = "lr")
  gg <- cowplot::plot_grid(plotlist = aligned, ncol = 1)
  # bg = "white": densityplot() and clinvar_ccrsplot() add only theme() overrides
  # with no base theme, so their panel background is transparent. The app renders
  # them through plotly, which paints its own white ground, but a PNG device
  # writes RGB without alpha and flattens transparent to BLACK -- which is why
  # headless renders came out half black. Paint the ground explicitly.
  ggplot2::ggsave(p$plot, gg, width = p$width, height = p$height, dpi = p$dpi,
                  limitsize = FALSE, bg = "white")
  cat("wrote ", p$plot, " (", length(panels), " panels, ", p$width, "x", p$height,
      " in @ ", p$dpi, " dpi)\n", sep = "")
}
