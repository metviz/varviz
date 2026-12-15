#!/usr/bin/env Rscript
# Genome-wide ClinVar robustness: MDS LR+ tiers on 2-star missense P/LP vs B/LB.
#
# Defaults reproduce the manuscript table from the frozen 2-star set. For the
# exploratory power / validation analysis:
#   --in=analyses/tmp/clinvar/clinvar_missense_1star.tsv   (from 25 --stars=1)
#   --review=single   keep only "criteria provided, single submitter" rows,
#                     i.e. the 1-star-ONLY variants, disjoint from the 2-star
#                     calibration set -> out-of-sample check of the tiers
#   --review=all      pooled >=1-star (default)
#   --out=<rds>       where to save the per-variant MDS table
#   --map=<tsv>       MANE -> canonical residue map (29_mane_canonical_map.py). Positions of
#                     mapped genes are moved to the canonical residue before the Pfam lookup,
#                     by the rule the engine applies (canonical_pos in server.R)
suppressMessages({library(data.table)})
.args <- commandArgs(trailingOnly = TRUE)
.opt  <- function(k, default) { v <- sub(paste0("^--", k, "="), "", grep(paste0("^--", k, "="), .args, value = TRUE)); if (length(v)) v[1] else default }
IN      <- .opt("in",     "analyses/tmp/clinvar/clinvar_missense_2star.tsv")
OUT_RDS <- .opt("out",    "analyses/tmp/clinvar/clinvar_mds.rds")
REVIEW  <- .opt("review", "all")
MAP     <- .opt("map",    "")
if (!REVIEW %in% c("all", "single")) stop("--review must be all or single")
source("analyses/lib/pssm_lookup.R")
tbl <- pssm_table_load("data/pfam_pssm_human.rds")
deq <- function(q) (as.numeric(q)+127)/254*(attr(tbl,"Q_MAX") %||% 0) # placeholder
`%||%` <- function(a,b) if(is.null(a)) b else a
# Dequantisation bounds are read from the table, as the app does (.pssm_dequant).
# They were hard-coded here as -13.2103 / 3.5686, the bounds of an earlier build;
# the current table is clamped to [-12, 6], so the old constants scaled every
# delta by 0.932 and the thresholds reported were not the ones the app applies.
Q_MIN <- tbl$quant[["min"]]; Q_MAX <- tbl$quant[["max"]]
deq <- function(q) (as.numeric(q)+127)/254*(Q_MAX-Q_MIN)+Q_MIN

ae  <- fread("analyses/tmp/mane/uniprot_acc_entry.tsv")
entry_of <- setNames(ae$entry, ae$accession)
gm  <- fread("analyses/derived/gene_mane.tsv")
acc_of <- setNames(gm$uniprot_id, gm$gene_name)
cv <- fread(IN)
if (REVIEW == "single") cv <- cv[review == "criteria provided, single submitter"]
cat(sprintf("input %s  review=%s  rows=%d\n", IN, REVIEW, nrow(cv)))
cv[, entry := entry_of[acc_of[gene]]]
if (nzchar(MAP)) {
  # Same three cases as canonical_pos(): aligned residue with the stated wild type -> canonical
  # position; residue present only in the MANE protein -> no canonical-layer evidence (dropped
  # here, since only scored variants enter the ratio); wild type differs -> position left as given.
  mm <- fread(MAP); stopifnot(all(c("gene", "mane_pos", "canon_pos", "aa") %in% names(mm)), !anyDuplicated(mm[, .(gene, mane_pos)]))
  hit <- mm[cv[, .(gene, mane_pos = pos)], on = .(gene, mane_pos)]
  stopifnot(nrow(hit) == nrow(cv))
  in_map <- cv$gene %in% mm$gene
  mane_only <- in_map & is.na(hit$canon_pos)
  moved <- in_map & !is.na(hit$canon_pos) & hit$aa == cv$wt
  cat(sprintf("map %s: %d rows in %d mapped genes; %d moved to the canonical position (%d to a different number), %d MANE-only dropped, %d left as given (wild type differs)\n",
              MAP, sum(in_map), uniqueN(cv$gene[in_map]), sum(moved), sum(moved & hit$canon_pos != cv$pos), sum(mane_only), sum(in_map & !mane_only & !moved)))
  cv[, pos_mane := pos]
  cv[moved, pos := as.integer(hit$canon_pos[moved])]
  cv <- cv[!mane_only]
}
n_cv0 <- nrow(cv)
cv <- cv[!is.na(entry) & nzchar(entry)]
cat(sprintf("ClinVar rows: %d; %d dropped with no gene->UniProt entry (%.1f%%)\n",
            n_cv0, n_cv0 - nrow(cv), 100*(n_cv0 - nrow(cv))/n_cv0))
stopifnot(nrow(cv) > 0)
cv[, vid := .I]

mp <- as.data.table(tbl$map); setkeyv(mp, c("id","residue"))
hits <- mp[cv, on=.(id=entry, residue=pos), nomatch=0L, allow.cartesian=TRUE]
n_h0 <- nrow(hits)
hits <- hits[!is.na(family) & nzchar(as.character(family))]   # family is a factor in the int8 table
cat(sprintf("PSSM hits: %d; %d dropped with no Pfam family (%.1f%%)\n",
            n_h0, n_h0 - nrow(hits), if (n_h0) 100*(n_h0 - nrow(hits))/n_h0 else 0))
hits[, delta := {
  fam <- as.character(.BY$family)
  M <- if (fam %in% names(tbl$pssm)) tbl$pssm[[fam]] else NULL
  if (is.null(M)) rep(NA_real_, .N) else {
    mc <- match(mut, colnames(M)); wc <- match(wt, colnames(M))
    ok <- column <= nrow(M) & !is.na(mc) & !is.na(wc); d <- rep(NA_real_, .N)
    d[ok] <- deq(M[cbind(column[ok], mc[ok])]) - deq(M[cbind(column[ok], wc[ok])]); d
  }
}, by=family]
per <- hits[!is.na(delta), .(mds=min(delta)), by=.(vid,cls)]
cat(sprintf("MDS scored: %d (P=%d B=%d)\n", nrow(per), sum(per$cls==1), sum(per$cls==0)))
P <- per[cls==1]$mds; B <- per[cls==0]$mds
# Both arms must be populated: LR+ = sens/fpr divides by length(B), and the
# manuscript quotes n=18,570 P / 14,646 B. An empty arm here means an upstream
# key drift, not a result.
stopifnot(length(P) > 0, length(B) > 0)
wil <- function(k,n){p=k/n;z=1.96;d=1+z^2/n;c=(p+z^2/2/n)/d;h=z*sqrt(p*(1-p)/n+z^2/4/n^2)/d;c(c-h,c+h)}
band <- function(lr) if(!is.finite(lr)) "Strong+" else if(lr<4.3)"Supporting" else if(lr<18.7)"Moderate" else "Strong"
cat(sprintf("%-9s %6s %6s %8s %-13s %s\n","thresh","sens","spec","LR+","LR+ 95%CI","band"))
for(t in c(-4,-6,-8,-10,-12)){
  tp=sum(P<=t);fp=sum(B<=t);sens=tp/length(P);fpr=fp/length(B)
  lr=if(fpr>0)sens/fpr else Inf
  sci=wil(tp,length(P));fci=wil(fp,length(B))
  lo=if(fci[2]>0)sci[1]/fci[2] else NA; hi=if(fci[1]>0)sci[2]/fci[1] else Inf
  cat(sprintf("MDS<=%-4d %6.3f %6.3f %8.1f %5.1f-%-6.1f %s\n",t,sens,1-fpr,lr,lo,hi,band(lr)))
}
# gene and substitution kept with the score, for the stratified and gene-clustered analyses (27)
per <- merge(per, cv[, .(vid, gene, wt, pos, mut)], by = "vid")
saveRDS(per, OUT_RDS)
cat("done\n")
