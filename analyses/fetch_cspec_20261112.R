#!/usr/bin/env Rscript
# Snapshot every ClinGen CSpec (VCEP) specification and derive, per gene and
# criterion, the strongest evidence strength the VCEP marks Applicable.
#
# usage: Rscript analyses/fetch_cspec_20261112.R <out_dir>
#   <out_dir> must be outside the repo (data tree). Writes:
#     specs/GNxxx.json   raw detail JSON per specification
#     svis_list.json     raw registry listing
#     gene_index.tsv     gene, spec_id, version, status, vcep, url
#     max_strength.tsv   spec_id, version, status, gene, criterion, max_strength, applicable
#     manifest.tsv       fetch date, API base, counts
# Re-running into the same dir refreshes it; snapshot dirs are dated by the caller.
suppressPackageStartupMessages(library(jsonlite))

args <- commandArgs(TRUE)
if (length(args) != 1) stop("usage: fetch_cspec_20261112.R <out_dir>")
out <- normalizePath(args[1], mustWork = FALSE)
repo <- normalizePath(".", mustWork = TRUE)
if (startsWith(out, paste0(repo, "/")) || identical(out, repo))
  stop("out_dir is inside the repo (", repo, "); snapshots belong in the data tree")
dir.create(file.path(out, "specs"), recursive = TRUE, showWarnings = FALSE)

API <- "https://cspec.genome.network/cspec/api"
STRENGTHS <- c("Stand Alone", "Very Strong", "Strong", "Moderate", "Supporting")

get_json <- function(url, dest, tries = 3) {
  for (k in seq_len(tries)) {
    ok <- tryCatch({ download.file(url, dest, quiet = TRUE, mode = "wb"); TRUE },
                   error = function(e) { message("  retry ", k, ": ", conditionMessage(e)); FALSE })
    if (ok) return(fromJSON(dest, simplifyVector = FALSE))
    Sys.sleep(2 * k)
  }
  stop("failed to fetch ", url)
}
unwrap <- function(x) if (!is.null(x$data)) x$data else x
id_of  <- function(x) sub(".*/", "", x[["@id"]])

lst <- unwrap(get_json(paste0(API, "/svis?detail=high"), file.path(out, "svis_list.json")))
message("[cspec] ", length(lst), " specifications listed")

idx <- list(); mx <- list()
for (s in lst) {
  sid <- id_of(s)
  d <- unwrap(get_json(paste0(API, "/SequenceVariantInterpretation/id/", sid, "?detail=high"),
                       file.path(out, "specs", paste0(sid, ".json"))))
  ver <- as.character(d$version %||% s$version %||% "")
  st  <- as.character(d$status %||% s$status %||% "")
  vcep <- as.character(d$affiliation$label %||% "")
  for (rs in d$ruleSets) {
    genes <- vapply(rs$genes, function(g) as.character(g$label %||% ""), character(1))
    if (!length(genes)) next   # some draft rule sets list no genes yet
    idx[[length(idx) + 1]] <- data.frame(gene = genes, spec_id = sid, version = ver, status = st,
                                         vcep = vcep, url = as.character(s$url %||% ""))
    for (cc in rs$criteriaCodes) {
      app <- Filter(function(e) grepl("^applicable", tolower(e$applicability %||% "")), cc$evidenceStrengths)
      ok  <- intersect(STRENGTHS, vapply(app, function(e) as.character(e$label), character(1)))
      mx[[length(mx) + 1]] <- data.frame(spec_id = sid, version = ver, status = st, gene = genes,
                                         criterion = as.character(cc$label),
                                         max_strength = if (length(ok)) ok[1] else "Not applicable",
                                         applicable = paste(ok, collapse = ";"))
    }
  }
  Sys.sleep(0.2)
}
idx <- unique(do.call(rbind, idx)); mx <- unique(do.call(rbind, mx))
write.table(idx, file.path(out, "gene_index.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(mx,  file.path(out, "max_strength.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(fetched = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"), api = API,
                       specs = length(lst), genes = length(unique(idx$gene)),
                       released_specs = length(unique(idx$spec_id[idx$status == "Released"]))),
            file.path(out, "manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("[cspec] wrote ", nrow(idx), " gene-spec rows, ", nrow(mx), " criterion rows -> ", out)
