# ClinVar-hotspot PM1 originated alone (engine 1.2.17): Supporting where the residue
# has no Pfam column for MDS to score, Moderate where MDS scored it as tolerated;
# a PM1 from another pathway is untouched. options(varviz.pm1_hotspot_alone = "count")
# restores Moderate everywhere.
# Runs the headless runner on three KCNH2 variants, so it needs the local caches.
# Run from project root: Rscript analyses/tests/test_pm1_hotspot_alone.R
run <- function(mode) {
  prof <- tempfile(fileext = ".R"); out <- tempfile(fileext = ".tsv")
  writeLines(sprintf('options(varviz.ps1_own_record = FALSE%s)',
                     if (nzchar(mode)) sprintf(', varviz.pm1_hotspot_alone = "%s"', mode) else ""), prof)
  system2("Rscript", c("analyses/run_single_variant.R", "KCNH2", "p.K759A,p.A121V,p.A561V", paste0("--out=", out)),
          env = paste0("R_PROFILE_USER=", prof), stdout = FALSE, stderr = FALSE)
  L <- readLines(out); h <- grep("\tACMG_Tags", L)[1]
  d <- read.delim(text = L[h:length(L)], quote = "", stringsAsFactors = FALSE)
  setNames(sub(",.*", "", d$ACMG_Tags), d$Variant)   # PM1-family tag is listed first
}
ok <- TRUE
chk <- function(label, got, want) { pass <- identical(unname(got), want); ok <<- ok && pass
  cat(sprintf("%s  %s (got %s)\n", if (pass) "PASS" else "FAIL", label, got)) }
d <- run("")
chk("default: no Pfam score -> PM1_supporting", d["p.K759A"], "PM1_supporting")
chk("default: MDS scored, tolerated -> PM1", d["p.A121V"], "PM1")
chk("default: CCRS pathway untouched", d["p.A561V"], "PM1_strong")
chk('"count": no Pfam score -> PM1', run("count")["p.K759A"], "PM1")
if (!ok) quit(status = 1)
cat("all passed\n")
