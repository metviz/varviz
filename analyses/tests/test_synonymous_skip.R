# Synonymous and nonsense input is skipped, not scored. Run: Rscript analyses/tests/test_synonymous_skip.R [server file]
f <- commandArgs(TRUE); f <- if (length(f)) f[1] else "server.R"
src <- parse(f)
want <- c("AA3_TO_1", "parse_protein_sub", "non_missense_class")
for (e in src) if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]])[1] %in% want) eval(e)
got <- non_missense_class(c("p.A39A", "p.Pro72Pro", "p.P72=", "A39A", "p.A39C", "p.Asn5Asp",
                            "p.A39*", "p.A39X", "p.Ala39Ter", "p.Ala39*", "p.Arg175His"))
S <- "synonymous"; N <- "nonsense"
stopifnot(identical(got, c(S, S, S, S, NA, NA, N, N, N, N, NA)))
body_txt <- paste(deparse(body(eval(src[[which(vapply(src, function(e) is.call(e) && identical(e[[1]], as.name("<-")) &&
  identical(as.character(e[[2]])[1], "build_variant_table"), logical(1)))]][[3]]))), collapse = "\n")
stopifnot(grepl("non_missense_class(highlight_df$Mutation)", body_txt, fixed = TRUE))
cat("test_synonymous_skip: all passed\n")
