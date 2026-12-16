# Self-check for ClinVar star-weighted PS1/PM5. Run: Rscript test_clinvar_star_weighting.R
# ponytail: extracts the real classify_acmg + strength helpers out of server.R rather
# than mirroring them, so this fails if the points map or suffix handling drifts.
# The eval() below parses fixed line ranges of our own in-repo server.R — a trusted
# build artifact, never user input — which is what makes testing the real code safe.
src <- readLines("server.R", warn = FALSE)
eval(parse(text = src[grep("^(PP1_PP4|PM1_PP3)_CAP <- ", src)]))
pb <- grep("^ACMG_TAG_PTS <- c\\($", src); pe <- pb - 1 + which(src[pb:length(src)] == ")")[1]
eval(parse(text = paste(src[pb:pe], collapse = "\n")))                # points table classify_acmg reads
beg <- grep("^classify_acmg <- function", src)
end <- beg - 1 + which(src[beg:length(src)] == "}")[1]
eval(parse(text = paste(src[beg:end], collapse = "\n")))

# ── Star-weighted tiers score at their declared strengths ─────────────────
stopifnot(
  classify_acmg("PS1")$pts            == 4,   # >=2 stars: Strong
  classify_acmg("PS1_moderate")$pts   == 2,   # 1 star
  classify_acmg("PS1_supporting")$pts == 1,   # 0 stars / unparseable
  classify_acmg("PM5")$pts            == 2,   # >=2 stars: Moderate
  classify_acmg("PM5_supporting")$pts == 1,   # below 2 stars: Supporting
  # A weak-review PM5 must be worth strictly less than a well-reviewed one,
  # which is the whole point of star-weighting it.
  classify_acmg("PM5_supporting")$pts < classify_acmg("PM5")$pts
)

# ── The emission logic is actually star-gated, not flat ───────────────────
stopifnot(
  # Since 1.2.20 the tag comes from pm5_tag(), which reads the stars of the
  # references that count under the panel rule (test_pm5_panel_rule.R covers the
  # rules). Here: it is the only emission site and a bare "PM5" is never appended.
  length(grep("^pm5_tag <- function", src)) == 1,
  length(grep("\\.p5t <- pm5_tag\\(", src)) == 1,
  length(grep('acmg_tags, "PM5"', src)) == 0
)
local({
  b <- grep("^pm5_tag <- function", src); e <- b - 1 + which(src[b:length(src)] == "}")[1]
  eval(parse(text = paste(src[b:e], collapse = "\n")))
  R <- list(lp_reference = "supporting", pm5_missense = "yes")
  stopifnot(identical(pm5_tag("Pathogenic", "2", R), "PM5"),
            identical(pm5_tag("Pathogenic", "1", R), "PM5_supporting"),
            identical(pm5_tag("Pathogenic", NA,  R), "PM5_supporting"))
})

# ── Strength suffixes resolve for display, tier and tooltip ───────────────
# Regression guard: tag_display previously stripped only _strong/_moderate, so
# _supporting tags rendered as raw names and missed the tooltip switch.
sl  <- grep("strength_label <- function", src)
tdl <- grep("tag_display <- function", src)
sl_end <- sl - 1 + which(trimws(src[sl:length(src)]) == "}")[1]
eval(parse(text = paste(src[sl:sl_end], collapse = "\n")))
eval(parse(text = src[tdl]))
for (base in c("PS1", "PS3", "PM5")) {
  stopifnot(tag_display(paste0(base, "_supporting")) == base)
}
stopifnot(
  tag_display("PP3_strong")   == "PP3",
  tag_display("PP1_moderate") == "PP1",
  tag_display("PM2")          == "PM2",          # untouched when unsuffixed
  strength_label("PM5_supporting") == "Supporting",
  strength_label("PS1_supporting") == "Supporting",
  strength_label("PS3_supporting") == "Supporting",
  strength_label("PM5")            == "Moderate",
  strength_label("PS1")            == "Strong"
)
cat("clinvar star weighting: all checks pass\n")
