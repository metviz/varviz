# TP53 VCEP PM5 Grantham gate (vcep_scope). Run from the repo root:
#   Rscript analyses/tests/test_vcep_scope_grantham.R
# A PM5 reference counts only when the variant evaluated is at least as chemically
# different from wild type as the reference: Grantham(variant) >= Grantham(reference).
src <- readLines("server.R")
grab <- function(pat) {
  i <- grep(pat, src)[1]; stopifnot(!is.na(i))
  j <- i; depth <- 0; seen <- FALSE
  repeat {
    depth <- depth + lengths(regmatches(src[j], gregexpr("\\{", src[j]))) -
                     lengths(regmatches(src[j], gregexpr("\\}", src[j])))
    if (grepl("\\{", src[j])) seen <- TRUE
    if (seen && depth == 0) break
    j <- j + 1
  }
  eval(parse(text = src[i:j]), envir = globalenv())
}
.scope_env <- new.env()
for (p in c("^\\.scope_hotspots <- function", "^\\.scope_grantham <- function",
            "^vcep_scope <- function", "^\\.p_to_1 <- function",
            "^pm5_grantham_keep <- function", "^pm5_max_star <- function")) grab(p)

cv <- function(changes) data.frame(
  name = sprintf("NM_000546.6(TP53):c.1A>T (p.%s)", changes),
  clinvar_goldstar = "3", ClinicalSignificance = "Pathogenic", stringsAsFactors = FALSE)
pm5 <- function(mut, pos, refs) {
  x <- cv(refs)
  t <- vcep_scope(c("PM2", "PM5"), "TP53", pos, x, seq_len(nrow(x)), mut = mut)$tags
  paste(sort(t[grepl("^PM5", t)]), collapse = ",")
}
ok <- TRUE
chk <- function(label, got, want) {
  pass <- identical(got, want); ok <<- ok && pass
  cat(sprintf("%s  %s  got '%s' want '%s'\n", if (pass) "PASS" else "FAIL", label, got, want))
}
# Leu>Val (32) is milder than Gln (113), Arg (102), Pro (98): no PM5.
chk("L111V vs Q/R/P", pm5("p.L111V", 111L, c("Leu111Gln", "Leu111Arg", "Leu111Pro")), "")
# Ile>Val (29) is milder than Thr (89), Asn (149): no PM5.
chk("I254V vs T/N", pm5("p.I254V", 254L, c("Ile254Thr", "Ile254Asn")), "")
# Arg>Cys (180) is harsher than Arg>Pro (103): PM5 holds.
chk("R283C vs P", pm5("p.R283C", 283L, "Arg283Pro"), "PM5")
# Ile>Asn (149) vs Thr (89) and Val (29): two references -> PM5_strong.
chk("I254N vs T/V", pm5("p.I254N", 254L, c("Ile254Thr", "Ile254Val")), "PM5_strong")
# Equal distance counts: Ile>Thr against Ile>Thr-equivalent reference (89 >= 89).
chk("I254T vs T (other codon change)", pm5("p.Ile254Thr", 254L, "Ile254Thr"), "PM5")
# Mixed: Ile>Thr (89) keeps Val (29), drops Asn (149) -> one reference -> PM5.
chk("I254T vs V/N", pm5("p.I254T", 254L, c("Ile254Val", "Ile254Asn")), "PM5")
# ── GCK (GN086 v3.1): harsher reference downgrades instead of removing ──
gck <- function(mut, pos, refs, sig = "Pathogenic", tags = c("PM2", "PM5")) {
  x <- data.frame(name = sprintf("NM_000162.5(GCK):c.1A>T (p.%s)", refs),
                  clinvar_goldstar = rep_len("3", length(refs)),
                  ClinicalSignificance = rep_len(sig, length(refs)), stringsAsFactors = FALSE)
  t <- vcep_scope(tags, "GCK", pos, x, seq_len(nrow(x)), mut = mut)$tags
  paste(sort(t[grepl("^PM[15]", t)]), collapse = ",")
}
# The ClinGen record for p.Cys371Arg: reference Cys371Phe (205) is harsher than Arg (180).
chk("GCK C371R vs F -> supporting", gck("p.C371R", 371L, "Cys371Phe"), "PM5_supporting")
# Cys>Phe (205) against Cys>Arg (180): equal or harsher -> Moderate.
chk("GCK C371F vs R -> moderate", gck("p.C371F", 371L, "Cys371Arg"), "PM5")
chk("GCK two pathogenic -> strong", gck("p.C371S", 371L, c("Cys371Phe", "Cys371Arg")), "PM5_strong")
chk("GCK LP reference -> supporting", gck("p.C371F", 371L, "Cys371Arg", "Likely pathogenic"), "PM5_supporting")
# GCK PM1 is left to the general engine: the panel's binding-residue list is not applied.
chk("GCK PM1 untouched outside binding sites",
    gck("p.C371F", 371L, character(0), tags = c("PM1", "PM2")), "PM1")
# 2-star reference is below the expert-panel floor.
x2 <- data.frame(name = "NM_000162.5(GCK):c.1A>T (p.Cys371Arg)", clinvar_goldstar = "2",
                 ClinicalSignificance = "Pathogenic", stringsAsFactors = FALSE)
chk("GCK 2-star reference ignored",
    paste(vcep_scope(c("PM5"), "GCK", 371L, x2, 1L, mut = "p.C371F")$tags, collapse = ","), "")
# A gene with no scope rows is untouched.
chk("PTEN untouched", paste(vcep_scope(c("PM1", "PM5"), "PTEN", 10L, x2, 1L, mut = "p.A10V")$tags, collapse = ","), "PM1,PM5")
# ── General gate (all genes) ──
nm <- function(x) sprintf("NM_1.1(GENE):c.1A>T (p.%s)", x)
chk("gate: R>C (180) keeps Pro, His, Trp",
    paste(pm5_grantham_keep("p.R10C", nm(c("Arg10Pro", "Arg10His", "Arg10Trp"))), collapse = ","), "TRUE,TRUE,TRUE")
chk("gate: L>V (32) drops Gln, Pro; keeps Ile (5)",
    paste(pm5_grantham_keep("L10V", nm(c("Leu10Gln", "Leu10Pro", "Leu10Ile"))), collapse = ","), "FALSE,FALSE,TRUE")
chk("gate: unparsable or nonsense reference dropped",
    paste(pm5_grantham_keep("p.L10V", c("NM_1.1(GENE):c.1A>T", nm("Leu10Ter"))), collapse = ","), "FALSE,FALSE")
chk("gate: empty", length(pm5_grantham_keep("p.L10V", character(0))), 0L)
# ── PM5 strength: highest star among P/LP references ──
chk("star: mixed 2 and 1 -> 2", pm5_max_star(c("Pathogenic", "Likely pathogenic"), c("2", "1")), 2L)
chk("star: benign 3-star ignored", pm5_max_star(c("Benign", "Pathogenic"), c("3", "1")), 1L)
chk("star: conflicting ignored", pm5_max_star("Conflicting classifications of pathogenicity", "2"), NA_integer_)
chk("star: none", pm5_max_star(character(0), character(0)), NA_integer_)
if (!ok) quit(status = 1)
cat("all passed\n")
