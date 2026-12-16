# A failed gnomAD lookup must be recorded and flagged, never returned as an empty gene.
# Run: Rscript analyses/tests/test_gnomad_failure.R
ex <- parse("server.R")
env <- new.env()
for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) &&
                  as.character(e[[2]])[1] %in% c("query_gnomad_api", "extract_gnomad")) eval(e, env)
env$cache_get <- function(...) NULL; env$cache_set <- function(...) NULL
env$gnomad_cache_read <- function(...) NULL; env$gnomad_cache_write <- function(...) NULL
env$Sys.sleep <- function(...) NULL
env$content_type_json <- function() NULL; env$timeout <- function(...) NULL
options(varviz.gnomad_failed = NULL, varviz.gnomad_refresh = FALSE)

# 1. transport failure on every attempt
env$POST <- function(...) stop("connection refused")
r <- suppressMessages(env$extract_gnomad("GENEX"))
stopifnot(nrow(r) == 0, isTRUE(attr(r, "fetch_failed")), "GENEX" %in% getOption("varviz.gnomad_failed"))

# 2. gnomAD answers "no such gene": an answer, not a failure
env$POST <- function(...) structure(list(content = charToRaw("{}"), status_code = 200L,
                                        headers = structure(list(`content-type` = "application/json"),
                                                            class = c("insensitive", "list"))), class = "response")
env$status_code <- function(x) 200
env$fromJSON <- function(...) list(data = list(gene = NULL))
env$parse_gnomad_variants <- function(...) NULL
r2 <- suppressMessages(tryCatch(env$extract_gnomad("GENEY"), error = function(e) e))
stopifnot(is.data.frame(r2), !isTRUE(attr(r2, "fetch_failed")), !"GENEY" %in% getOption("varviz.gnomad_failed"))
cat("test_gnomad_failure: 2/2 passed\n")
