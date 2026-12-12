# Engine 1.2.18.
# 1. Pass-Blind must not depend on the variant's ClinVar record. In TP53 the
#    gene-specific PM1 is left out of the full pass when PS1 fires; the blind pass,
#    which withholds PS1, has to carry that PM1.
# 2. options(varviz.mds_pm1 = FALSE) removes MDS as a PM1 source only: a ClinVar
#    hotspot at a residue with no Pfam column is still Supporting.
# Needs the local caches. Run from project root: Rscript analyses/tests/test_blind_independence.R
run <- function(opts, gene, vars) {
  prof <- tempfile(fileext = ".R"); out <- tempfile(fileext = ".tsv")
  writeLines(sprintf("options(%s)", opts), prof)
  system2("Rscript", c("analyses/run_single_variant.R", gene, vars, paste0("--out=", out)),
          env = paste0("R_PROFILE_USER=", prof), stdout = FALSE, stderr = FALSE)
  L <- readLines(out); h <- grep("\tACMG_Tags", L)[1]
  read.delim(text = L[h:length(L)], quote = "", stringsAsFactors = FALSE)
}
ok <- TRUE
chk <- function(label, pass, got) { ok <<- ok && isTRUE(pass)
  cat(sprintf("%s  %s (got %s)\n", if (isTRUE(pass)) "PASS" else "FAIL", label, got)) }
on  <- run("varviz.ps1_own_record = TRUE, varviz.vcep_scope = TRUE",  "TP53", "p.R175H")
off <- run("varviz.ps1_own_record = FALSE, varviz.vcep_scope = TRUE", "TP53", "p.R175H")
chk("own record on: PS1 in full pass", grepl("PS1", on$ACMG_Tags), on$ACMG_Tags)
chk("own record on: blind pass keeps PM1", grepl("\\bPM1\\b", on$Blind_ACMG_Tags), on$Blind_ACMG_Tags)
chk("blind points equal with own record on and off", identical(on$Blind_Points, off$Blind_Points),
    paste(on$Blind_Points, off$Blind_Points))
m <- run("varviz.ps1_own_record = FALSE, varviz.mds_pm1 = FALSE", "KCNH2", "p.K759A")
chk("MDS off: hotspot without Pfam column -> PM1_supporting", grepl("PM1_supporting", m$ACMG_Tags), m$ACMG_Tags)
if (!ok) quit(status = 1)
cat("all passed\n")
