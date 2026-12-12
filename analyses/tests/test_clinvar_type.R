# ClinVar records count as missense only with a protein substitution in the title.
# Run: Rscript analyses/tests/test_clinvar_type.R [server file]
f <- commandArgs(TRUE); f <- if (length(f)) f[1] else "server.R"
for (e in parse(f)) if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(as.character(e[[2]])[1], "clinvar_fix_type")) eval(e)
d <- data.frame(name = c("NM_000238.4(KCNH2):c.1471G>A (p.Val491Ile)", "NM_000238.4(KCNH2):c.2398+7G>C",
                         "NM_000238.4(KCNH2):c.87C>A (p.Cys29Ter)", "NM_000238.4(KCNH2):c.90C>T (p.Ala30Ala)",
                         "NM_000238.4(KCNH2):c.1G>A (p.Met1Ile)", "NM_000238.4(KCNH2):c.100del (p.Ala34fs)"),
                type = c(rep("missense_variant", 5), "lof_variant"), stringsAsFactors = FALSE)
got <- clinvar_fix_type(d)$type
stopifnot(identical(got, c("missense_variant", "lof_variant", "lof_variant", "lof_variant", "missense_variant", "lof_variant")))
stopifnot(identical(clinvar_fix_type(d[0, ]), d[0, ]), is.null(clinvar_fix_type(NULL)))
cat("test_clinvar_type: all passed\n")
