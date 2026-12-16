# Per-panel PM5 reference rule. Run: Rscript analyses/tests/test_pm5_panel_rule.R [server file]
a <- commandArgs(TRUE); ex <- parse(if (length(a)) a[1] else "server.R"); env <- new.env()
for (e in ex) if (is.call(e) && identical(e[[1]], as.name("<-")) && as.character(e[[2]])[1] == "pm5_tag") eval(e, env)
t <- env$pm5_tag; R <- function(lp, mis = "yes") list(lp_reference = lp, pm5_missense = mis)
P <- "Pathogenic"; LP <- "Likely pathogenic"; PLP <- "Pathogenic/Likely pathogenic"
stopifnot(
  is.na(t(LP, "2", R("none"))),                       # pathogenic-only panel: LP reference gives nothing
  identical(t(c(LP, P), c("2", "1"), R("none")), "PM5_supporting"),   # only the 1-star Pathogenic counts
  identical(t(P, "2", R("none")), "PM5"),
  identical(t(PLP, "2", R("none")), "PM5"),
  identical(t(LP, "3", R("supporting")), "PM5_supporting"),           # LP capped at Supporting
  identical(t(c(LP, P), c("3", "2"), R("supporting")), "PM5"),
  identical(t(LP, "2", R("moderate")), "PM5"),                        # PTEN, KRAS: unchanged
  identical(t(LP, "1", R("moderate")), "PM5_supporting"),
  is.na(t(P, "3", R("moderate", "no"))),                              # PM5 not defined for missense
  is.na(t("Conflicting classifications of pathogenicity", "2", R("moderate"))),
  is.na(t("Uncertain significance", "2", R("supporting"))))
cat("test_pm5_panel_rule: 11/11 passed\n")
