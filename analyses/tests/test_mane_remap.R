# The MANE -> canonical remap moves a position only for a mapped gene whose
# wild-type residue matches the MANE protein; everything else is left as given.
# Run from project root: Rscript analyses/tests/test_mane_remap.R
Sys.unsetenv("VARVIZ_MANE_MAP_TSV")   # the default map, as the app loads it
suppressMessages(source("server.R"))
stopifnot(
  canonical_pos("RUNX1", 201L, "p.R201Q") == 174L,       # 27-residue N-terminal offset
  canonical_pos("RUNX1", 201L, "p.Arg201Gln") == 174L,   # three-letter form
  canonical_pos("RUNX1", 201L, "p.A201Q") == 201L,       # wild type is not the MANE residue
  canonical_pos("BRCA1", 100L, "p.A100T") == 100L,       # gene not in the map
  is.na(canonical_pos("RUNX1", NA_integer_, "p.R201Q")))
m <- MANE_MAP[["RUNX1"]]; gap <- setdiff(seq_len(480), m$mane_pos)[1]
stopifnot(canonical_pos("RUNX1", gap, "p.A1T") == -1L)   # MANE-only residue matches nothing
# an empty variable switches the map off
Sys.setenv(VARVIZ_MANE_MAP_TSV = ""); suppressMessages(source("server.R"))
stopifnot(is.null(MANE_MAP), canonical_pos("RUNX1", 201L, "p.R201Q") == 201L)
cat("test_mane_remap: ok\n")
