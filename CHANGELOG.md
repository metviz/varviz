# Changelog

Releases increment the PATCH number, one step at a time. The version is a
release counter, not a compatibility signal.

Because this tool assigns ACMG classifications, each entry states explicitly
whether it can move a variant's call. That statement, not the version number,
is what tells a reader whether a release changes their results.

**Renumbering note (2026-09-08).** Releases after 1.1.2 were briefly numbered
2.0.0 through 3.0.1 under an earlier semantic-versioning policy that raised the
MAJOR number whenever a change altered classifications. They were renumbered to
the patch sequence 1.1.4 through 1.1.13 before any of them was published; 1.1.2
and earlier are unaffected. Session exports and figures produced during that
window carry the old string in their `varviz_version` header, and map as
2.0.0 -> 1.1.4, 2.0.1 -> 1.1.5, 2.1.0 -> 1.1.6, 2.1.1 -> 1.1.7, 2.2.0 -> 1.1.8,
2.2.1 -> 1.1.9, 2.3.0 -> 1.1.10, 2.3.1 -> 1.1.11, 3.0.0 -> 1.1.12,
3.0.1 -> 1.1.13.

## [1.2.25] - 2026-12-16

**This release does not move a call.**

### Changed

- The dbSNP id in the variant card header now opens a LitVar2 search for that id.
  The RSID cell of the variant table still opens the dbSNP record.

## [1.2.24] - 2026-12-16

**This release does not move a call.** It lets the application score variants that
1.2.23 refused.

### Fixed

- **MANE-numbered variants were refused in mapped genes.** The reference-residue
  check compared the stated wild-type residue with the UniProt canonical sequence at
  the stated position and did not consult the residue map. In a gene whose two
  proteins number residues differently, a variant named on the MANE Select protein
  was reported as a mismatch and not scored (for example PITX2 p.Ala145Pro, which is
  canonical residue 138). The check now admits a variant when the map carries the
  stated residue at that MANE position. A residue that neither protein carries is
  still refused. The browser and `analyses/run_single_variant.R` are affected; the
  batch harness never used this check, so its results are unchanged.

### Changed

- The mismatch dialog no longer says that variants are numbered on the canonical
  sequence.
- For a mapped gene, the numbering banner now says that variants are entered on the
  MANE Select protein and moved to the canonical residue. Genes flagged but not
  mapped keep the earlier caution.

## [1.2.23] - 2026-12-15

**This release can move a call**, in genes whose MANE Select protein and UniProt
canonical isoform number residues differently.

### Changed — can move calls

- **Position-indexed evidence is read at the canonical residue.** Variants are
  named on the MANE Select protein. AlphaFold pLDDT, AlphaMissense per-residue
  scores, UniProt domains and sites, PTM sites, CCRS, repeats and the Pfam
  alignment behind MDS are indexed on the UniProt canonical isoform. Where the
  two proteins differ, the engine now maps the MANE position to the canonical
  position through a residue map (`data/mane_canonical_map.tsv`, built by
  `analyses/29_mane_canonical_map.py`: global alignment, BLOSUM62, gap open -10,
  extend -0.5, identical aligned residues only). A residue present only in the
  MANE protein receives no canonical-layer evidence. A variant whose wild-type
  residue does not match the MANE protein at that position is left as given.
  Frequency, ClinVar and transcript-based predictors are unchanged. Genes absent
  from the map are unchanged.
- An empty `VARVIZ_MANE_MAP_TSV` switches the map off and reproduces 1.2.22.
- The map covers 1,590 genes: every gene whose MANE Select protein and UniProt
  canonical isoform differ in length, and DUOX2. INTS6L, RAB12 and RNASEK are not
  mapped; see `data/MANE_CANONICAL_MAP.md`, which also gives the source terms
  (UniProt CC BY 4.0, Ensembl).
- The deploy bundle gains `data/mane_canonical_map.tsv` (31 files).

Text corrected after release, **no call moves**: the comments, the help page and the
PM1 derivation string of the optional Strong tier (off by default) quoted the MDS
calibration from before positions were read at the canonical residue. They now give
33,190 two-star ClinVar missense variants and LR+ 17.0 (95% CI 10.8 to 26.7) at
MDS <= -12, which is below the Strong cut-point. `analyses/REPRODUCIBILITY.md` carries
the recomputed two-star, one-star-only and pooled ratios.

## [1.2.22] - 2026-12-12

**This release cannot move a call.** It adds columns to the per-variant table
that the scoring code builds; no rule, threshold or reference table changed.

### Added — cannot move calls

- **The variant table records the exact inputs of the PP3/BP4 rules.** Nine new
  columns: `ACMG_Cons_Used_PM1` (conservation was already counted toward PM1, so
  it is withheld from PP3), `UniProt_Mutagenesis` (the published mutagenesis
  text that blocks the PS3 proxy), and the scores before display rounding
  (`Raw_REVEL`, `Raw_CADD`, `Raw_DANN`, `Raw_AM`, `Raw_PhyloP_100V`,
  `Raw_PhastCons`, `Raw_GERP_RS`). A displayed score rounded to three places can
  sit on a threshold that the unrounded score does not reach, so the displayed
  columns alone could not reproduce every call. The app does not display the new
  columns. Its TSV export carries the two flags but not the seven unrounded
  scores, which repeat displayed scores; the harness tables and the headless
  runner output carry all nine. `analyses/rescore_arm.R` reads them to
  re-score a stored run under another PP3 or PM2 setting.

## [1.2.21] - 2026-12-11

**This release can move calls, in both passes.** PP2 is now decided on the gnomAD
missense Z score for every gene. Before, the Z table held 180 genes and every
other gene fell back to GeVIR. No scoring code changed; the reference table did.

### Changed — can move calls

- **The gnomAD missense constraint table covers every gene.**
  `data/vcep/gnomad_v4_misz.tsv` now has 19,436 genes from the gnomAD v4.1.2
  constraint release (MANE Select transcript, otherwise the canonical one). It
  held 180. The 180 existing values are unchanged: the release file and the
  gnomAD browser API, which the earlier table came from, give the same numbers.
- **Effect on the PP2 constraint gate.** A gene outside the old table was judged
  on GeVIR percentile < 10. It is now judged on Z > 3.09, and GeVIR is used only
  where gnomAD reports no Z. Of 19,048 genes the app knows, 18,551 now have a Z;
  1,177 gain the gate and 594 lose it. A gene that gains the gate gets PP2 only
  if it also meets the mechanism test, so fewer calls move than genes.
- **Measured.** On the 49,088-variant benchmark two variants change, both in
  DDR2 (VUS-Low to VUS-Mid). On the 65-variant external cohort Likely Pathogenic
  calls go from 20 to 25 with the variant's own ClinVar record withheld, and
  from 1 to 14 in Pass-Blind; most of the gain is glycine substitutions in
  COL1A1 and COL1A2, which are strongly constrained (Z 6.46 and 3.84) but had
  GeVIR percentiles above 10. One call drops: PITX2 passed on GeVIR and has
  Z 2.49.

### Changed — cannot move calls

- `analyses/fetch_third_party_tables.py` reads the constraint release file as a
  stream instead of making one API request per gene. `data/vcep/misz_genes.txt`
  is no longer read.

## [1.2.20] - 2026-12-10

**This release can move calls, in Pass-Full.** PM5 now follows each expert
panel's rule for the reference variant, the ClinVar hotspot window counts
missense records only, and synonymous and nonsense input is no longer scored.
A failed gnomAD lookup stops being read as "absent from gnomAD".

### Changed — can move calls

- **PM5 follows the panel's reference rule.** `data/vcep/pm5_rules_20261210.tsv`
  holds one row for each of 127 genes whose ClinGen panel specification says how
  PM5 treats the reference variant: only a Pathogenic reference counts (36
  genes), a Likely Pathogenic reference gives Supporting at most (69), or Likely
  Pathogenic counts as Pathogenic does (22). Five panels do not define PM5 for
  missense variants, and PM5 is withheld there. `VARVIZ_PM5_RULES_TSV` points to
  another table; an empty value switches the table off.
- **PM5 default for genes without a panel row.** A Likely Pathogenic reference
  now gives `PM5_supporting` at most. Moderate needs a Pathogenic reference.
  Before, a Likely Pathogenic reference could give Moderate.
- **The hotspot window counts missense records only.** The PM1 ClinVar hotspot
  window and its profile counted every P/LP record, including truncating ones.
  They now count missense P/LP records. `options(varviz.pm1_nbhd_missense =
  FALSE)` restores the earlier count.
- **Synonymous and nonsense input is skipped.** Input such as `p.Pro72Pro`,
  `p.P72=`, `p.Arg5Ter` or `p.R5*` was scored with missense criteria (PM1, PM5,
  PP2) that do not apply to it. These variants are now left out and named in a
  notice. Synonymous variants need splicing evidence and nonsense variants need
  PVS1; the tool models neither.
- **A BA1 exception also blocks BS1.** A variant on the BA1 exception list is too
  common for BA1 yet not benign, and it exceeds BS1 by the same margin.
  `data/vcep/frequency_exceptions_merged.tsv` goes from 28 to 38 variants.

### Fixed — can move calls

- **A failed gnomAD lookup read as an empty gene.** When the gnomAD request got
  no usable reply, every variant in the gene looked absent from gnomAD and PM2
  fired on all of them. The lookup now stops with an error after three attempts.
  If the table still cannot be had, PM2 is not assessed and the frequency basis
  says "gnomAD unavailable". An unknown gene symbol is still an answer, not a
  failure.
- **Records with no protein change were typed as missense.** ClinVar typing
  defaulted to missense, so intronic records such as `c.2398+7G>C` were counted
  in the hotspot window and its benign-ratio check. A record is now missense
  only when its title carries a substitution to a different residue.

### Changed — cannot move calls

- `options(varviz.pm1_nbhd_window)` sets the half-width of the hotspot window
  for a sensitivity run. It is 15 residues when unset, as before.
- UniProt requests go through one helper built on `httr`, with the same timeout
  and retry behaviour as before.

### Measured

Against the 1.2.19 reference run, with the variant's own ClinVar record
withheld:

- 14-gene benchmark: 3,359 of 52,447 rows are no longer scored (2,109 nonsense,
  1,250 synonymous), which leaves 49,088. Of those, 1,310 change points and 745
  change Pass-Full tier; none changes Pass-Blind tier. Pass-Full P/LP calls go
  from 5,500 to 5,330. Pass-Blind P/LP stays at 1,553. Most changes are in
  KCNH2 (754) and PTEN (335).
- ClinGen expert-panel set (6,147 variants): 1,213 change points, 709 change
  Pass-Full tier and 14 change Pass-Blind tier. Pass-Full P/LP calls go from
  1,110 to 910.

### Tests

- `analyses/tests/test_pm5_panel_rule.R`, `test_synonymous_skip.R`,
  `test_clinvar_type.R`, `test_gnomad_failure.R`.

## [1.2.19] - 2026-12-10

**This release can move calls, in both passes.** Expert-panel frequency rules
now cover 128 genes; they covered 6.

### Changed — can move calls

- **Panel frequency rules for 128 genes.** `data/vcep/freq_rules_20261210.tsv`
  holds the PM2, BS1, BS1_supporting and BA1 thresholds that ClinGen expert
  panels publish for their genes: 355 rules in 128 genes. The earlier table held
  22 rules in 6 genes. A gene in the table is judged on its panel's thresholds
  in place of the defaults.
- **A panel rule replaces only the criterion it defines.** Before, a gene with
  any panel rule took every frequency criterion from the panel, including a
  criterion the panel gave no number for. Such a criterion now stays on the
  default threshold. The frequency basis names the criteria left on the default.

### Measured

Against the 1.2.18 reference run, with the variant's own ClinVar record
withheld:

- 14-gene benchmark (52,447 rows): 820 change points, 742 change Pass-Full tier
  and 739 change Pass-Blind tier. Pass-Full P/LP calls go from 5,541 to 5,500.
  Pass-Blind P/LP stays at 1,553. The changes are in BRCA1 (434), PTEN (141),
  KRAS (139), GCK (75), KCNQ1 (30) and LDLR (1).
- ClinGen expert-panel set (6,147 variants): 1,170 change points, 991 change
  Pass-Full tier and 1,067 change Pass-Blind tier. Pass-Full P/LP calls go from
  1,152 to 1,110.

## [1.2.18] - 2026-12-09

**This release cannot move a Pass-Full call.** It corrects Pass-Blind for TP53
under the optional expert-panel scope, and it makes the switch that turns the
Missense Disfavor Score off do only that. With default settings no result
changes.

### Fixed — can move Pass-Blind calls (TP53, `varviz.vcep_scope = TRUE` only)

- **Pass-Blind kept a ClinVar dependency through PS1.** Under the TP53
  expert-panel scope, PM1 is left out when PS1 fires. Pass-Blind then withheld
  PS1 but did not get PM1 back, so a variant lost the two PM1 points only
  because ClinVar held a record for it. The engine now records the withheld
  PM1 strength and restores it in Pass-Blind. Pass-Blind is the same whether
  or not the variant's own ClinVar record is used. Pass-Full is unchanged.
- Effect on the 14-gene benchmark, own ClinVar record used: 204 TP53 rows gain
  two Pass-Blind points and 193 change Pass-Blind tier; no Pass-Full row
  changes (52,447 rows). With the own record not used, no row changes in
  either pass. ClinGen expert-panel set (6,147 rows): 40 TP53 rows change in
  Pass-Blind with the own record used, none otherwise.

### Fixed — affects `options(varviz.mds_pm1 = FALSE)` only

- **Turning the Missense Disfavor Score off also changed the hotspot rule.**
  The 1.2.17 rule needs to know whether a residue has a Pfam alignment column.
  That was recorded only while the score pathway was on, so with the pathway
  off every hotspot-alone PM1 went back to Moderate. Alignment status is now
  recorded in both settings, and the switch removes the score-based PM1 and
  nothing else.

### Tests

- `analyses/tests/test_blind_independence.R`: TP53 p.R175H gives the same
  Pass-Blind points with the own record on and off, and KCNH2 p.A1017V keeps
  `PM1_supporting` with the score pathway off.

## [1.2.17] - 2026-12-09

**This release can move calls, downward only.** A PM1 that rests on the ClinVar
neighbourhood alone now counts one point instead of two where the residue has
no protein-family alignment. No call can rise.

### Changed — can move calls

- **ClinVar-hotspot PM1 is Supporting outside scored domains.** When PM1 is
  earned only by the ClinVar neighbourhood (three or more pathogenic or likely
  pathogenic records within 15 residues, no other PM1 pathway), its strength
  now depends on whether the Missense Disfavor Score could assess the
  substitution. Where the residue has no Pfam alignment column, the tag is
  `PM1_supporting` (1 point). Where the residue is aligned and the score found
  the change tolerated, it stays `PM1` (2 points). A PM1 from CCRS, a UniProt
  site or domain, the Missense Disfavor Score or an expert panel rule is
  unchanged, and so is the hotspot upgrade of an existing PM1 to Strong.
  `options(varviz.pm1_hotspot_alone = "count")` restores Moderate everywhere;
  `"ps"` instead requires the permutation-significant hotspot profile.
- Why: variants holding a hotspot-only PM1 outside aligned domains were less
  constrained in gnomAD than variants with no PM1 at all, and that point put
  the VUS-Mid and VUS-High tiers in the wrong order against constraint.
  Removing it restored the order and raised agreement with functional assays.

### Benchmark effect (Pass-Full, own ClinVar record not used, missense only)

| Measure | 1.2.16 | 1.2.17 |
|---|---|---|
| Clinical set: pathogenic called P/LP (of 608) | 364 | 315 |
| Clinical set: benign called P/LP (of 136) | 1 | 1 |
| Functional assays: pooled AUROC (32,939 variants) | 0.649 | 0.675 |
| Functional assays: P/LP on wild-type-like variants | 869 | 829 |
| Constraint: Spearman, tier rank vs CAPS (4,318 variants) | 0.928 | 0.986 |
| Constraint: CAPS of VUS-High minus VUS-Mid (95% interval) | -0.058 (-0.148 to 0.032) | 0.157 (0.074 to 0.236) |
| ClinGen expert panels: expert P/LP called P/LP (of 2,556) | 1,060 | 944 |
| ClinGen expert panels: expert VUS called P/LP | 244 | 208 |
| ClinGen expert panels: expert B/LB called P/LP | 0 | 0 |

AUROC against deep mutational scanning data, per scoreset:

| Gene | MaveDB scoreset | Variants | 1.2.16 | 1.2.17 | Change |
|---|---|---|---|---|---|
| BRCA1 | 00000003-a-2 | 1,856 | 0.591 | 0.591 | 0 |
| BRCA1 | 00000081-a-2 | 1,376 | 0.546 | 0.546 | 0 |
| BRCA1 | 00000093-a-1 | 330 | 0.607 | 0.607 | 0 |
| GCK | 00000096-a-1 | 4,286 | 0.715 | 0.731 | +0.016 |
| GCK | 00000096-b-1 | 4,198 | 0.644 | 0.652 | +0.008 |
| KCNH2 | 00001216-a-1 | 10,337 | 0.748 | 0.787 | +0.038 |
| KCNQ1 | 00000094-a-14 | 32 | 0.672 | 0.602 | -0.070 |
| KCNQ1 | 00000094-a-15 | 32 | 0.641 | 0.570 | -0.070 |
| NUDT15 | 00000055-0-1 | 1,422 | 0.811 | 0.811 | 0 |
| NUDT15 | 00000055-a-1 | 1,462 | 0.745 | 0.745 | 0 |
| NUDT15 | 00000055-b-1 | 1,468 | 0.791 | 0.791 | 0 |
| PTEN | 00000101-a-1 | 2,114 | 0.607 | 0.618 | +0.011 |
| PTEN | 00000102-0-1 | 2,542 | 0.669 | 0.690 | +0.021 |
| TP53 | 00000059-a-1 | 1,484 | 0.697 | 0.697 | 0 |
| Pooled | all | 32,939 | 0.649 | 0.675 | +0.026 |

The gain is carried by KCNH2, PTEN and GCK. KCNH2 holds most of the variants
that changed. The two KCNQ1 scoresets fall, on 32 variants each. The cost is
clinical sensitivity: 49 fewer pathogenic variants reach P/LP in the clinical
set and 116 fewer in the expert panel set, against 36 fewer expert VUS called
P/LP. Both of those label sets are tied to ClinVar, which the hotspot rule
reads. Pass-Blind is unchanged.

Two stricter rules were tested and not adopted. Requiring the
permutation-significant profile for every hotspot-only PM1 gave the same
constraint and assay results but removed 220 correct expert panel calls.
Requiring a 3-star reference for a Moderate PM5 removed 174 correct expert
panel calls for 40 incorrect ones, left precision at 81.3% and did not change
the tier order.

### Benchmark scripts

- **Functional-assay and constraint panels now score missense variants only.**
  The benchmark universe also holds 2,727 nonsense and 1,412 synonymous rows
  from the assay scoresets. The engine has no rule for either and scored them
  as if missense. `analyses/07_panel_b_dms.R` and `analyses/08_panel_c_caps.R`
  drop them before binning. `PANEL_ALL_CONSEQUENCES=1` keeps every row.
- **The 1.2.15 benchmark table below included those rows.** Restated on
  missense only (32,939 variants): pooled AUROC 0.660 in 1.2.14 and 0.649 in
  1.2.15, TP53 0.831 and 0.697, P/LP calls on wild-type-like variants 1,096
  and 869. The direction of every 1.2.15 statement holds.
- **Constraint panel reports a per-gene baseline.** Expected singleton
  fraction is taken from each variant's own gene, beside the pooled baseline.
  Singleton rates differ by gene, so a tier dominated by one gene inherited
  that gene's rate under the pooled baseline.

### Data — cannot move calls when the tables are present

- **Three third-party tables are fetched, not bundled:** gnomAD missense
  constraint (`data/vcep/gnomad_v4_misz.tsv`), Grantham distances
  (`data/vcep/grantham_1974.tsv`) and cancerhotspots.org TP53 counts
  (`data/cancerhotspots_20261128/tp53_hotspot_counts.tsv`).
  `python3 analyses/fetch_third_party_tables.py` writes them from their
  sources. The gnomAD and cancerhotspots.org sources are live, so a table
  fetched later can differ from the one these benchmarks used.
- **The application stops at start-up when one is missing**, naming the file
  and the fetch command. Before, a missing constraint table was read as "no
  constraint value" and PP2 fell back to GeVIR without notice.

### Added — cannot move calls

- `options(varviz.pm5_min_star)`: review stars the best reference needs for a
  Moderate PM5. 2 when unset, which is the 1.2.15 rule.
- **PM1 derivation and comment name the ClinVar hotspot.** The derivation
  column was empty for a hotspot-only PM1; it now reads "ClinVar pathogenic
  hotspot" with its points. The comment sentence for a hotspot-only PM1 used
  to describe a functional domain whenever the residue also sat in an
  annotated domain, and a hotspot-only `PM1_supporting` would have been
  attributed to an expert panel specification. Both now describe the cluster
  of pathogenic ClinVar variants.

## [1.2.16] - 2026-12-08

**This release cannot move calls.** It corrects one sentence of the clinical
comment. Tags, points and classifications are unchanged.

### Fixed — cannot move calls

- **PM5 sentence cited the variant's own ClinVar record.** When the variant
  evaluated was itself in ClinVar, the PM5 sentence named the variant's own
  amino-acid change and accession as the "different missense change at the
  same codon". PM5 was scored correctly, from other changes at the codon; only
  the text was wrong. The sentence now names the references that set the PM5
  strength: the pathogenic or likely pathogenic changes at the codon with the
  highest review-star level. Lower-star references at the same codon are no
  longer listed.
- A comment regenerated from the results table (after editing tags in the
  app) has no access to the reference records. For a variant with its own
  ClinVar record, that regenerated PM5 sentence now carries no named change
  and no accession, in place of the wrong one.

## [1.2.15] - 2026-12-07

**This release can move calls, in both directions.** In TP53 the PM1 and PM5 criteria follow the
ClinGen expert panel specification, which removes PM1 from most TP53 variants
and can raise PM5 to Strong. In GCK, PM5 follows the expert panel
specification; GCK PM1 is unchanged.

### Changed — can move calls

- **PM5 Grantham check, only where the expert panel specifies it.** In TP53
  and GCK a ClinVar reference at the same codon counts toward PM5 only when
  the variant evaluated is at least as different from the wild-type residue as
  the reference is: Grantham distance of the variant >= Grantham distance of
  the reference. Other genes are unchanged. Applying the check to every gene
  was tested and left off: against ClinGen expert panel classifications
  (6,147 variants, 130 genes) it removed 515 correct P/LP calls and 150
  incorrect ones. `options(varviz.pm5_grantham = TRUE)` applies it to every
  gene. Distances are from Grantham 1974 (`data/vcep/grantham_1974.tsv`,
  AAindex GRAR740104).
- **PM5 strength uses the highest-star P/LP reference.** PM5 is Moderate when
  any pathogenic or likely pathogenic reference at the codon has 2 or more
  ClinVar stars, else Supporting. Before, mixed star levels at a codon (for
  example a 2-star and a 1-star reference) fell to Supporting.
- **TP53 PM1 and PM5 follow the ClinGen TP53 specification (v2.4), on by
  default.** `varviz.vcep_scope`, opt-in since 1.2.8, is now on when unset.
  PM1 applies only at codons 175, 245, 248, 249, 273 and 282, or from
  cancerhotspots.org counts for the same amino acid change (10 or more
  Moderate, 2 to 9 Supporting). PM5 counts only expert panel (3-star)
  Pathogenic references that pass the Grantham check: one gives PM5, two or
  more give PM5_Strong. The general engine had been assigning PM1 to nearly
  every TP53 missense variant. `options(varviz.vcep_scope = FALSE)` restores
  the previous behaviour.
- **GCK PM5 follows the ClinGen GCK specification (v3.1).** References are
  expert panel (3-star) records. Two Pathogenic changes at the residue give
  PM5_Strong. One gives PM5 when the variant has an equal or greater Grantham
  distance, PM5_Supporting when the reference is harsher. A Likely Pathogenic
  reference alone gives PM5_Supporting.
- **GCK PM1 is not scoped.** The GCK specification limits PM1 to 43
  glucose-binding and ATP-binding residues. That rule was tested and left out:
  it removed PM1 from about 89% of GCK missense variants and flattened the
  constraint gradient between the VUS tiers, with no consistent gain against
  functional data. GCK PM1 stays with the general engine.

### Benchmark effect — agreement with functional assays (Pass-Full)

AUROC of the point score against deep mutational scanning data, lowest
quartile of each scoreset as loss of function and highest as wild-type-like.
Same 90,701-row benchmark universe, own ClinVar record not used.

| Gene | MaveDB scoreset | Variants | 1.2.14 | 1.2.15 | Change |
|---|---|---|---|---|---|
| BRCA1 | 00000003-a-2 | 1,930 | 0.576 | 0.576 | 0 |
| BRCA1 | 00000081-a-2 | 1,410 | 0.543 | 0.543 | 0 |
| BRCA1 | 00000093-a-1 | 330 | 0.607 | 0.607 | 0 |
| GCK | 00000096-a-1 | 4,502 | 0.717 | 0.680 | -0.036 |
| GCK | 00000096-b-1 | 4,412 | 0.615 | 0.595 | -0.019 |
| KCNH2 | 00001216-a-1 | 11,404 | 0.733 | 0.733 | 0 |
| KCNQ1 | 00000094-a-14 | 32 | 0.670 | 0.672 | +0.002 |
| KCNQ1 | 00000094-a-15 | 32 | 0.645 | 0.641 | -0.004 |
| NUDT15 | 00000055-0-1 | 1,422 | 0.811 | 0.811 | 0 |
| NUDT15 | 00000055-a-1 | 1,462 | 0.745 | 0.745 | 0 |
| NUDT15 | 00000055-b-1 | 1,468 | 0.790 | 0.790 | 0 |
| PTEN | 00000101-a-1 | 2,258 | 0.601 | 0.608 | +0.007 |
| PTEN | 00000102-0-1 | 2,740 | 0.669 | 0.673 | +0.004 |
| TP53 | 00000059-a-1 | 1,580 | 0.770 | 0.632 | -0.138 |
| Pooled | all | 34,982 | 0.650 | 0.638 | -0.012 |

Agreement with the assays is lower in TP53 and GCK, the two genes that now
follow their expert panel specification, and unchanged or slightly higher
elsewhere. Pathogenic and likely pathogenic calls on wild-type-like variants
fell from 1,146 to 919 over the same data. Re-scoring both versions with the
PM1 and PM5 tags removed gives the same pooled AUROC, 0.578, so the whole
difference sits in those two criteria. With PM5 alone removed the pooled
AUROC is 0.611 in both versions: PM5 added 0.039 in 1.2.14 and adds 0.027
now. PM5 is drawn from ClinVar records at the same codon, so the agreement
given up is the part that depended on ClinVar. In TP53 under 1.2.14, PM1
added nothing to the ranking (0.770 with or without it) and PM5 carried all
of it (0.564 without). `analyses/ablate_pm1_pm5.R` reproduces the re-scoring.

### Fixed — does not move calls

- **ACMG comment now explains PM5_Supporting, PM5_Strong and PM1_Supporting.**
  These tags were scored but had no sentence in the comment.

## [1.2.14] - 2026-12-05

**This release can move calls, upward only.** A variant carrying PP2, any PM1
strength and PP3 strong enough for the PM1 + PP3 cap to absorb PM1 gains the
one PP2 point it was losing. No other tag combination changes.

### Fixed — can move calls

- **PM1/PP2 rule no longer scores a variant below its no-PM1 score.** Since
  1.2.8, PP2 is not scored when PM1 fires. With PP3 at Strong, the PM1 + PP3
  cap (4 points) already removes everything PM1 adds, so dropping PP2 as well
  left the variant one point lower than the same evidence without PM1. In the
  dual-pass output this showed as Pass-Blind scoring above Pass-Full when the
  withheld criterion was a ClinVar-hotspot PM1. PP2 is now dropped only when
  the resulting score is at least the score obtained without PM1.
- On the 52,447-variant benchmark universe (own-record rules off), 1,131
  Pass-Full and 723 Pass-Blind calls move from VUS-High (5) to Likely
  Pathogenic (6): KCNH2 and one CASR variant, all with `PM1, PM2, PP2,
  PP3_strong`. Pass-Blind is above Pass-Full for 0 variants (was 657).

### Added

- `analyses/tests/test_pm1_pp2_monotonic.R`: the failing tag set, the cases
  where PP2 must still be dropped, an exhaustive PM1 x PP3 monotonicity sweep,
  and an optional re-score of every saved tag set of a benchmark run.

## [1.2.13] - 2026-12-05

**This release does not move any call.** Comment text only.

### Added

- **Established-call closing text.** When a variant has an established ClinVar
  call (own record, >= 2 stars), the comment ends with it ("Established
  classification: ClinVar reports this variant as <class> with an N-star review
  status (VCV...)") followed by a separate sentence saying whether the reported
  call is upgraded or downgraded from the computed one, or matches it. On the
  card it is its own paragraph; in the TSV export it follows as sentences in
  the Comment column.

## [1.2.12] - 2026-12-05

**This release does not move any call.** Comment text only.

### Fixed

- **PS1 comment sentence.** It was written only for full-strength PS1, so a
  PS1_moderate or PS1_supporting call was scored but never explained. It now
  covers all three strengths and names the tag. An own-ClinVar-record PS1 reads
  "reported in ClinVar as <class> (VCV..., N-star review status)"; a nucleotide
  PS1 reads "A different nucleotide change resulting in the same amino acid
  change" (the old "Same nucleotide change" wording was wrong for PS1).
- **Live card comment gene name.** The comment regenerated after case evidence
  is entered was passed the variant name as the gene.

### Added

- **Amino-acid change sentence** opening every missense comment, e.g. "This
  sequence change replaces alanine, which is neutral and non-polar, with
  threonine, which is neutral and polar, at codon 83 of the ADA protein
  (p.Ala83Thr)."

## [1.2.11] - 2026-12-04

**This release can move Pass-Full calls; Pass-Blind is unchanged** (neighbourhood
PM1 is ClinVar-derived and already withheld there).

### Fixed — can move Pass-Full calls

- **PM1 neighbourhood benign count.** The ±15 aa window's pathogenic-ratio test
  (P/LP share >= 75%) read its B/LB count from the P/LP-only ClinVar table, so the
  count was always 0 and the test never applied. B/LB records now come from the
  benign arm, missense only (the benign arm is mostly synonymous records), with
  the variant's own record left out. `options(varviz.pm1_nbhd_benign = FALSE)`
  restores the old count. Benchmark (Pass-Full): eRepo-14 3-tier 76.0 -> 76.0,
  P/LP sensitivity 89.5 -> 88.8, B/LB sensitivity 21.9 -> 23.1.

### Added — opt-in, default off

- **`options(varviz.pm1_nbhd_missense = TRUE)`** counts only missense P/LP
  records in the window and the hotspot profile (the P/LP arm also holds
  truncating and other non-missense records). Off by default: on eRepo-14 it
  drops P/LP sensitivity to 85.2 (11 expert P/LP lose LP).

## [1.2.10] - 2026-12-02

**This release moves Pass-Full calls; Pass-Blind is unchanged.** Pass-Full becomes
the ClinVar-informed clinical call and uses the variant's own ClinVar record;
Pass-Blind stays the independent call (computed evidence plus the clinical
inputs entered on the card, no ClinVar).

### Changed — can move Pass-Full calls

- **Own-record PS1.** A variant's own ClinVar record with >= 1 star, no conflict,
  Pathogenic adds PS1 (+4) and Likely Pathogenic adds PS1_moderate (+2) to
  Pass-Full. Suppressed by BA1/BS1; withheld in Pass-Blind.
  `options(varviz.ps1_own_record = FALSE)` turns it off.
- **Established classification.** An own record with >= 2 stars, no conflict, and
  P, LP, B or LB is reported as the Pass-Full call ("ClinVar ★★ established").
  B/LB own records add no points (BP6 is retired). The threshold is
  `options(varviz.clinvar_established_min_stars)` (default 2);
  `options(varviz.clinvar_established = FALSE)` turns it off.
- Benign/LB own records are now found: the per-variant ClinVar table holds the
  P/LP arm only, so the own record is also looked up in the benign arm
  (reporting only; scores unchanged).

### Changed — display and export

- The card's Pass-Full row shows the established call, its stars and VCV, the
  Pass-Full points, and whether Pass-Blind agrees. On disagreement it suggests
  adding case evidence (segregation, de novo, in trans, phenotype), which feeds
  Pass-Blind and can resolve it.
- New export columns: `Computed_Classification`, `Final_Source`,
  `ClinVar_Concordance` (established vs Pass-Blind), `ClinVar_Own_Class`,
  `ClinVar_Own_Stars`, `ClinVar_Own_VCV`. `Final_Classification` is the reported call.

### Benchmark note

Pass-Full now reads ClinVar's verdict on the variant itself, so Pass-Full scores
on ClinVar-derived benchmarks are circular and are not performance. With the
rule on (harness only, for measurement): ClinGen eRepo-14 P/LP sensitivity 22.0 → 89.5 %. Benchmarks score
the computed call with both rules off (the harness default). Pass-Blind unchanged.

## [1.2.9] - 2026-12-02

**This release moves calls.** It closes the last route by which a variant's own
ClinVar record could earn it pathogenic points.

### Changed — can move calls

- **PM1 ClinVar neighbourhood, leave-one-out.** The variant's own exact-match
  ClinVar record is no longer counted in the ±15 aa P/LP window, the
  pathogenic-ratio test, or the hotspot significance profile behind the
  PM1 → PM1_strong upgrade. `options(varviz.pm1_nbhd_self = TRUE)` restores the
  previous count. Pass-Blind is unaffected (it already withholds
  neighbourhood-derived PM1).
- Benchmark effect: ClinGen eRepo
  14 genes, 1 of 716 calls moves (F8 p.W2248C, expert Pathogenic, LP →
  VUS-High: its PM1_strong upgrade had rested partly on its own record).

## [1.2.8] - 2026-12-02

**This release moves calls.** It ports the engine changes validated in the
2026-11 benchmark series (ClinGen eRepo expert-panel
missense, 14 and 130 genes) into the app. Most changes make calls more
conservative: fewer criteria fire from ClinVar, and more common variants receive
benign frequency evidence.

### Changed — can move calls

- **PS1/PM5 self-match fixed.** A variant's own ClinVar record no longer scores
  PS1 or PM5. PS1 from an exact amino-acid match is no longer awarded (with
  protein-only input it cannot be told apart from the variant itself); PM5 comes
  only from a *different* missense at the same codon. Previously a variant's own
  ClinVar assertion was re-scored as Strong/Moderate evidence, which inflated
  agreement with any ClinVar-derived benchmark.
- **PP2 constraint gate.** PP2 now also requires gnomAD missense Z > 3.09 (GeVIR
  < 10th percentile when Z is unavailable), and the stand-alone GeVIR < 25
  trigger is removed. PP2 is dropped when PM1 fires.
- **Caps.** PM1 + PP3 together are capped at Strong (4 points); an AlphaMissense
  raise of PP3 is withheld if it alone would carry the call to Pathogenic; PM1,
  PP2 and PP3 are capped at each gene's ClinGen VCEP maximum strength.
- **Frequency criteria (on by default).** PM2 uses the pooled gnomAD exome +
  genome allele frequency (the single dataset when only one reports the
  variant). BA1/BS1 use the highest ancestry-group filtering allele frequency
  (FAF95; African, Latino/admixed American, East Asian, European non-Finnish,
  South Asian; groups with >= 2,000 alleles and >= 2 observations). Recessive
  genes take PM2 below the gene's maximum credible allele frequency instead of a
  fixed 1 %; recessive BS1 stays at 5 %. PM2 no longer fires together with BA1
  or BS1. TP53, SCN1A, IDUA, USH2A, MECP2 and RPE65 use their expert-panel
  PM2/BS1/BA1 rules. `options(varviz.freq_fix = FALSE)` restores the previous
  behaviour.
- **ClinGen frequency exceptions (on by default).** Variants on the ClinGen SVI
  BA1 exception list and VCEP frequency exceptions (`data/vcep/frequency_exceptions_merged.tsv`)
  have the listed criteria (BA1, BS1, BS2) suppressed. `options(varviz.freq_exceptions = FALSE)`
  turns this off.
- **New criterion strengths:** BS1_supporting (−1, USH2A expert-panel rule) and
  PM5_strong (4, TP53 scope option only). PM5_strong is withheld in Pass-Blind.

### Added — off by default, do not move calls unless enabled

- `options(varviz.ps1_nucleotide = TRUE)`: true PS1 from a different c. change
  giving the same amino acid.
- `options(varviz.pp3_revel_only = TRUE)`: PP3/BP4 from REVEL alone at the
  Pejaver 2022 calibrated thresholds.
- `options(varviz.curated_vcep = TRUE)`: per-gene expert-panel PM1 residue lists
  and REVEL PP3/BP4 cutoffs (`data/vcep/curated_rules_20261117.tsv`).
- `options(varviz.vcep_scope = TRUE)`: TP53 expert-panel PM1 (codons and
  cancerhotspots.org somatic counts) and PM5 (3-star Pathogenic references).
- `options(varviz.cadd_pejaver = TRUE)`, `options(varviz.freq_bs1_cutoff = TRUE)`,
  `options(varviz.pp5_self = TRUE)` (PP5 is retired by ClinGen; for tool
  comparison only).

### Changed — display only

- The variant card shows the frequency and thresholds the engine actually
  applied: pooled AF, the criterion that fired (BA1, BS1, BS1_supporting, PM2),
  the engine's PM2/BS1 thresholds, and the expert-panel rule or ClinGen
  exception when one applies. New export columns: `Freq_Basis`, `Freq_AF`,
  `Freq_GrpmaxFAF`.
- Reference population size defaults to 1,614,320 alleles (gnomAD v4 exomes +
  genomes; was 251,496, gnomAD v2 exomes). With the frequency fix on, the allele
  count compared with the AC cutoff is the pooled exome + genome count. Affects
  the gnomAD density plot, the common/rare label and the card's gnomAD AC only.

### Data

- New bundled tables in `data/vcep/` (ClinGen CSpec max strengths and
  expert-panel rule extracts, frequency exceptions, gnomAD missense Z for 180
  genes) and `data/cancerhotspots_20261128/` (TP53 hotspot counts). Each
  `VARVIZ_*_TSV` environment variable overrides its default path. Since
  1.2.17 the gnomAD, Grantham and cancerhotspots.org tables are fetched, not
  bundled.

### Benchmark effect of the frequency changes (vs the same engine without them: gates, caps and self-match fix only)

- ClinGen eRepo, 130 genes (6,147 missense): three-tier 52.4 → 54.7 %; B/LB
  sensitivity 10.7 → 23.8 % at PPV 95.8 %; P/LP sensitivity 34.7 % unchanged;
  expert B/LB ↔ VarViz P/LP crossings 11 → 6.

## [1.2.7] - 2026-10-23

**This release does not move calls.** It corrects wording in the PM1 tooltip and
the PM1_Derivation export column.

### Changed

- When conservation corroborated PM1, the tooltip said the criterion's "PP3 tier
  is withheld". That read as if PP3 could not fire, beside a PP3_strong pill. It
  now says conservation is not counted again as a PP3 upgrade, and that PP3
  itself can still come from REVEL, AlphaMissense and the other predictors. The
  text is also written to `PM1_Derivation` in exports.
- The tooltip no longer prints a doubled full stop before "Applied at ... evidence
  strength".

## [1.2.6] - 2026-10-23

**This release does not move calls.** It changes only what the Pass-Blind row
says about the criteria it withheld.

### Changed

- The withheld-criteria note moved from the right-hand footnote to the
  Pass-Blind row, beside that row's score, where it explains the number it sits
  next to.
- A PM1_strong that blinding demotes to PM1 is shown as `PM1_strong→PM1`, with
  the MDS delta when MDS carried the surviving PM1. Previously the list named
  PM1_strong as withheld and gave no sign that a Moderate PM1 remained.

## [1.2.5] - 2026-10-14

**This release does not move calls.** It changes only how the variant card
presents a classification that was already computed the same way.

### Changed

- The variant card header leads with the gene name alongside the protein
  change, so a card read on its own, or pasted into a report, says which gene
  it belongs to.
- Both calls are shown as labelled rows, Pass-Full above Pass-Blind, in one
  style. The blinded call was previously a footnote on the right; it is the
  engine's own differentiator and now sits beside the full call.
- The dbSNP identifier and the literature link moved into a third column
  alongside the calls. Stacking them underneath made the header four lines
  tall and pushed the evidence table down the page.
- The literature link is labelled "Search supporting literature in PubMed".
  Its query is unchanged.
- The score is larger and gold, and the points breakdown now sits on the score
  line rather than its own, so the right-hand column is two lines and matches
  the left.
- Summary and info cell type sizes were raised (labels 8 to 10px, values 11 to
  14px, notes 9 to 11px) with column widths widened to match.
- The right-hand footnote names the withheld ClinVar-derived criteria instead
  of only restating the blinded point total.

## [1.2.4] - 2026-10-11

**This release does not move calls.** It makes an export say more about how its
call was reached, and removes one way the engine could quietly change evidence
source without saying so.

### Added

- The session export header now carries `am_source`, naming which AlphaMissense
  source answered. The engine prefers the AlphaFold per-gene substitutions CSV
  and falls back to MyVariant/dbNSFP when it cannot be fetched, and the two are
  not interchangeable: for *CASR* p.Gly509Arg they give 0.996 against 0.9962,
  and only the AlphaFold value records a PP3 raise. That raise sets the pre-cap
  tier the blind pass restores, so the fallback moved Pass-Blind from Likely
  Pathogenic to VUS-High. The substitution was previously invisible in the
  output.

- A `HTTPUserAgent` is now set before any download. AlphaFold EBI answers 403 to
  `download.file()`'s default libcurl user-agent and 200 once one is sent, so
  the fallback above was one rejected request away at any time. The option is
  set unconditionally because R ships a non-empty default that `download.file()`
  never puts on the wire, which makes an `if unset` guard useless.

- The session export header now carries `mane_transcript`, the MANE Select
  transcript that dbNSFP's per-transcript arrays were indexed on. Every other
  field in that header records something that moves the call; so does this one,
  because reading a predictor off the wrong isoform changes its score, and MANE
  is first for only 7 of the 14 benchmark genes. An export could previously state
  its allele-frequency cutoff and its penetrance but not which isoform produced
  its predictor values.

  Where `gene_data` carries no MANE entry the field reads `unresolved` rather
  than being dropped. That is not an absent field: the reads fell back to the
  first scored element, which is a materially different provenance and worth
  saying out loud.

- `analyses/run_single_variant.R` gains `--denovo` and `--seg`, so PS2, PM6 and
  the PP1 cosegregation tiers can be supplied headlessly. They were reachable
  only through the per-variant card dropdowns before, because the runner pinned
  `denovo_status` to a literal and never passed `segregation` at all. The runner
  also now reports the MANE transcript in its banner, its per-variant block and
  its TSV header. No engine behaviour changed; evidence that could not be
  expressed can now be expressed.

## [1.2.3] - 2026-09-27

**This release moves calls.** AlphaMissense no longer supplies supporting PP3 at
its developer threshold, so a variant whose only computational evidence came from
a score between 0.564 and 0.792 now receives none.

### Changed

- The AlphaMissense supporting rung moves from the developer threshold of 0.564
  to the Bergquist 2025 ClinGen SVI calibrated threshold of 0.792, as the new
  module constant `AM_PP3_SUPPORTING`. The calibration places 0.564 inside the
  indeterminate interval and begins supporting evidence at 0.792, so the engine
  had been awarding a point at a score its own cited calibration treats as
  uninformative. "No reliable evidence" is an acceptable result for a variant,
  and it is the honest one here.

  Reach is wide. 60,067 of the 90,701 records in the 14-gene benchmark universe
  (66.2%) carry PP3 at supporting strength only, so any of those whose PP3 came
  from AlphaMissense below 0.792 loses it.

  Set `options(varviz.am_pp3_supporting = 0.564)` to reproduce runs made before
  this moved.

- The raise rungs are untouched. AlphaMissense may still raise a PP3 level that
  another tool assigned, at 0.906 and above, and the Pathogenic-boundary cap
  from 1.2.2 still governs those raises.

### Note for anyone tempted to reach the same threshold by configuration

Setting `varviz.am_calibrated = TRUE` with `varviz.am_hybrid = FALSE` also puts
the supporting rung at 0.792, but it is not equivalent and should not be used as
a substitute. That route additionally lets AlphaMissense award PP3_strong at
0.990 to a variant with no other computational evidence, where the hybrid ladder
caps such a variant at supporting, and it leaves the Pathogenic-boundary cap
inert, because `.am_raised_from` is recorded only in the hybrid branch and
`cap_am_pathogenic()` returns its input unchanged when that marker is absent.
The calibrated branch is therefore more permissive at the top of the scale and
unguarded at the Pathogenic boundary.

## [1.2.2] - 2026-09-15

**This release moves calls.** AlphaMissense corroboration may no longer carry a
variant across the Pathogenic threshold on its own.

### Changed

- `varviz.am_cap_pathogenic` defaults to TRUE. AlphaMissense may still raise a
  PP3 level another tool assigned, as in 1.2.1, but where that raise is the
  evidence taking the variant from Likely Pathogenic to Pathogenic, the level
  reverts to what the other tool assigned. A raise that leaves the variant in
  the same bin, or moves it between lower bins, is unaffected.

  The reason is population-genetic rather than curatorial. Under 1.2.1 the
  variants the raise promoted into Pathogenic under Pass-Blind are depleted of
  gnomAD singletons rather than enriched, with CAPS -0.135 against +0.269 for
  variants Pathogenic under both releases, and the bin ordering that held under
  1.2.0 broke: Spearman rho between bin rank and CAPS fell from 0.955 to 0.847,
  with the Pathogenic bin scoring below Likely Pathogenic. Sensitivity against
  curated ClinVar labels rose over the same change, so the raise is kept where
  it helps and withheld at the boundary where an independent axis disputes it.

  Only 59 of the promoted variants appear in gnomAD at all, so this rests on a
  minority of them; the remainder are absent from gnomAD, which CAPS cannot
  evaluate.

  Set `options(varviz.am_cap_pathogenic = FALSE)` to restore 1.2.1 behaviour.

## [1.2.1] - 2026-09-13

**This release moves calls.** AlphaMissense may now raise a PP3 level that
another tool has already set, which changes 1.15% of Pass-Full and 2.16% of
Pass-Blind classifications over the 54,454-variant benchmark. No variant loses
actionable status; 135 gain it under Pass-Full.

### Changed

- `varviz.am_hybrid` now defaults to TRUE. AlphaMissense keeps its developer
  threshold (0.564) at the supporting rung and stays last-resort there, but its
  Bergquist 2025 calibrated rungs at moderate (0.906), 3-point (0.972) and
  strong (0.990) may now raise a level another tool already assigned.

  The evidence for the change is a Pass-Blind comparison against ClinVar
  labels, which that pass withholds and so can serve as independent truth.
  Against 1,258 pathogenic and 183 benign 1-star labels, sensitivity rises from
  0.840 to 0.884 and MCC from 0.564 to 0.632, with the false positive count
  unchanged at 19; none of the 183 ClinVar-benign variants changes bin.

  Adopting the full Bergquist ladder instead was measured and rejected. It
  moves 20.26% of Pass-Full calls for 57 true positives rather than 55, and its
  effect lands where it cannot be checked: +0.1 points of actionable share among
  the 4,404 variants ClinVar has reviewed, against +10.6 among the 49,567 it has
  never seen. Requiring corroboration inverts that to +4.0 and +0.8.

  Set `options(varviz.am_hybrid = FALSE)` to restore the previous behaviour.

## [1.2.0] - 2026-09-12

### Added

- **Every call is now reported twice: with and without ClinVar-derived evidence.**
  The dual-pass construction existed only in the benchmark harness. Inside the
  application `strip_clinvar_tags()` appeared four times, all of them in comments
  describing what the harness does with `pm1_pathway_val`; it was never called,
  and `analyses/lib/clinvar_blind.R` was not sourced. The application reported a
  single classification.

  `acmg_blind()` now scores the same tag vector a second time with PS1, PM5, and
  PM1-from-the-ClinVar-hotspot withheld. The TSV export gains
  `Blind_ACMG_Tags`, `Blind_Classification`, `Blind_Points` and
  `ClinVar_Withheld`; the variant card prints *without ClinVar: N pts* beneath
  the score, suppressed when nothing was withheld or the call is unchanged, with
  the withheld criteria on hover. `analyses/run_single_variant.R` writes the same
  columns, so a headless export can now be compared with an app export column for
  column — it previously emitted no verdict at all.

  **No call changes.** The full-evidence classification is computed exactly as
  before; the second pass is additional output. On the *CASR* case cohort:
  p.Thr676Arg drops Likely Pathogenic (6 pts) to VUS-High (4 pts) when its
  hotspot-derived PM1 is withheld, p.Ser296Asn loses one point with PM5_supporting
  withheld but keeps its class, and p.Thr111Ile is identical under both passes
  because it has no ClinVar record.

  Documented in the help page, and covered by
  `analyses/tests/test_acmg_blind.R`.

## [1.1.14] - 2026-09-08

### Changed

- **"Missense Disfavour Score" renamed to "Missense Disfavor Score."** The
  metric is our own coinage, and the manuscript is written in American English
  for a US journal, so the British spelling in the application text and help
  page was the odd one out. The `MDS` acronym, the `MDS_Score` export column,
  the `varviz.mds_pm1` and `varviz.mds_tiered` options, and every threshold are
  unchanged.

  **No call changes.** The rename touches display strings and documentation
  only. Archived run snapshots under `analyses/raw_archive/`,
  `analyses/ps_final/_bogus/` and `analyses/tmp/` keep the old spelling: they
  are frozen records of past runs, and editing them would falsify the record.

## [1.1.13] - 2026-09-08

### Changed

- **PP5 and BP6 are no longer emitted as tags.** Both criteria were retired by
  the ClinGen SVI in 2018 and have scored zero points since 1.1.4, but the tags
  were still rendered in the variant card, the tag string and the TSV export,
  where they sat beside scored criteria and invited a reader to count them. The
  conditions are still evaluated as flags: a ClinVar pathogenic assertion at the
  exact substitution still suppresses BP1, which previously tested for the PP5
  tag. Both flags are initialised beside the other per-variant flags rather than
  only where they are computed, because `&&` short-circuits the BP1 test and an
  undefined value would surface only for the genes where BP1 applies.

  **No call changes.** Neither criterion contributed points, and the CASR case
  cohort reclassifies identically. The ClinVar assertion driving them remains
  visible in the ClinVar column, its review-star count, and the variant card.

- **Help page corrected to match the engine.** The PP5 and BP6 entries are
  replaced by an explanation of why the criteria were retired, what carries
  ClinVar evidence in their place (PS1, PM5, PM1 via hotspot), and the one place
  a ClinVar pathogenic assertion still has an effect. Three further passages
  were stale rather than merely incomplete: the FAQ still described a hybrid
  engine in which "Richards 2015 rule-based classification fires first", the PM1
  section still documented the `PM1_moderate_plus` tier deleted in 1.1.6 and the
  MDS strong tier as enabled, and PM2 was still shown as Moderate at +2 points.
  All three now describe the shipped behaviour, and the PM1 section states that
  the four pathways do not stack.

## [1.1.12] - 2026-09-07

### Fixed

- **Protein length is now taken from UniProt, not from the variant set.** The
  three classification harnesses resolved a gene's protein length as "the
  highest position in the AlphaMissense CSV, otherwise the highest variant
  position in the universe". `fetch_conservation_scores()` builds its
  PhyloP/PhastCons arrays to exactly that length, so the second branch
  truncated every position-indexed annotation past the last curated variant.
  On the 226-variant ClinGen RASopathy expert-panel cohort, where 15 of 16
  genes had no AlphaMissense file, all 15 were truncated: SOS1 to 1237 aa
  instead of 1333, MRAS to 71 instead of 208, RRAS2 to 72 instead of 204.
  UniProt's sequence length, already fetched as `pfam_d$length`, now leads;
  AlphaMissense is the fallback; the universe maximum is the last resort and
  now prints a warning naming what it truncates.

  **This moves calls.** Re-running the RASopathy cohort changed 18 of 226
  Pass-Full classifications, all upward, all in SOS1, and all driven by ClinVar
  evidence (PM1 hotspot, PS1, PM5) that the truncated conservation array had
  suppressed. Pass-Full sensitivity against expert-panel truth went from 94.2%
  to 100.0% (121/121); benign-called-pathogenic went from 7/61 to 8/61 (13.1%).
  Pass-Blind is unchanged at 77.7% and 11.5%, as expected for a change whose
  effect runs entirely through ClinVar-derived evidence.

  The 14-gene benchmark is unaffected: every one of its genes has an
  AlphaMissense file, so the length was already correct. DDR2, SLC13A5 and
  BAP1 re-run under the fixed harness reproduce their existing checkpoints
  byte for byte.

- **Checkpoint concatenation is idempotent again.** A concat pass re-reads each
  cached gene's TSV and writes them back as `summary.tsv`. `read_tsv()`'s
  default `na = "NA"` turned the empty `pm1_pathway` of a no-PM1 variant into a
  real NA, which `write_tsv()` then wrote as the literal string `"NA"` --
  defeating the `nchar(x) > 0` filter every PM1-pathway tally uses. Passing
  `na = character()` is not sufficient on its own: a column blank for every row
  of a gene is type-guessed as logical and serialised as `"NA"` again, so
  logical columns are now coerced back to the empty strings on disk.

  **No call changed.** Only the `pm1_pathway` column was affected:
  `ps_pm2moderate_v221` carried 5,620 corrupted cells and `ps_pp3proxy_v221`
  5,722, both built through a shard-and-concatenate path; `ps_final_v221`
  carried 8. All four summaries have been rebuilt and carry none. The published
  PM1-pathway distribution is unchanged -- the eight affected cells in the main
  run were all BRCA1 and had been counted in a spurious `NA` bucket.

### Added

- **AlphaMissense coverage for 16 previously missing proteins.** TSHR (P16473)
  and the 15 RASopathy accessions had no per-protein CSV, so AlphaMissense --
  the only path by which it reaches the engine, since the local dbNSFP build
  carries no AlphaMissense column -- was silently absent from every PP3/BP4
  tally in those genes. Extracted from the AlphaMissense bulk release into
  `analyses/raw/alphamissense/`, which is gitignored: the data is CC BY-NC-SA
  4.0 and is not redistributed here.

  TSHR's four variants are unchanged by this. AlphaMissense scores them all
  benign, consistent with their VariBench Benign labels, but PP3 takes
  precedence over BP4 whenever both would fire, and PP3 was already firing for
  p.D36H from other predictors.

- `analyses/tests/test_checkpoint_roundtrip.R` and
  `analyses/tests/test_prot_length.R` cover both defects, including the
  all-blank-column shape and the curated-cohort truncation.

## [1.1.11] - 2026-09-07

### Added

- **PP3 proxy toggle for sensitivity analysis.** `options(varviz.pp3_ps3_proxy = TRUE)`,
  or `VARVIZ_PP3_PROXY=TRUE` for `ps_final_harness.R`, restores the
  AlphaMissense >= 0.90 plus REVEL >= 0.773 upgrade of PP3 to Strong that 1.1.4
  retired. Default FALSE, so no shipped call changes. Added so the effect of
  retiring it can be measured against the current engine rather than inferred
  from a comparison with pre-1.1.8 runs, whose predictor evidence was drawn
  from the wrong dbNSFP rows.

## [1.1.10] - 2026-09-07

### Added

- **PM2 weight sensitivity knob.** `options(varviz.pm2_points = 2)`, or
  `VARVIZ_PM2_POINTS=2` for `ps_final_harness.R`, restores the Richards 2015
  Moderate weight; the default stays 1 (ClinGen SVI Supporting, 2020-09-04).
  Added to measure the effect of the SVI change with every other criterion held
  constant. In the v1.1.9 regeneration, 15,523 of the 21,420 variants that moved
  from Likely Pathogenic to VUS-High did so on this single point, with a
  byte-identical tag set and no PP5 or BP6 involvement. The ClinGen RASopathy
  VCEP adopted the same change and reported no major classification shifts
  across 147 curated variants (Wilcox et al., Genet Med Open 2025;3:103430),
  so the effect appears to depend on how much other evidence a variant carries.

## [1.1.9] - 2026-09-06

### Fixed

- **`PM1_Derivation` was scoped inside the BS1 branch.** `pm1_deriv_val` was
  initialised inside `if (!bs1_fires)`, but the export reads it for every
  variant. When BS1 fires the PM1 ladder is skipped, so the variable is either
  undefined (`object 'pm1_deriv_val' not found`, aborting the gene when the
  first variant of that gene is common) or, worse, still holds the PREVIOUS
  variant's derivation string and reports it as this variant's provenance. Now
  initialised per variant alongside `pm1_pathway_val`. Found when CASR
  p.Ala986Ser (gnomAD AF 0.134) aborted a full-universe run; the same latent
  fault predates 1.1.8.

## [1.1.8] - 2026-09-06

Predictor-lookup correctness and run-integrity guards. **Changes
classifications** wherever the dbNSFP protein-key collision below applied: every
`ps_*` run and every case-study export produced before this release must be
regenerated.

### Fixed

- **dbNSFP protein lookup returned a different substitution.**
  `load_dbnsfp_for_region()` indexed rows by `(aapos, aaalt)` only. A dbNSFP row
  carries a `;`-separated multi-transcript `aapos` list, so one row is indexed at
  several positions and first-write-wins across substitutions that collide.
  SNCA's canonical `G51D` and an alternate-transcript `N51D` both key to `51_D`;
  a `G51D` query was served the `N51D` row (REVEL absent, MetaSVM and MetaLR
  tolerated) instead of its own (REVEL 0.72, both damaging). PP3 stayed
  Supporting instead of reaching Moderate, costing a point and moving the call
  from Pathogenic to Likely Pathogenic. The index now also carries an
  `(aapos, aaref, aaalt)` key; `lookup_dbnsfp_by_aa()` gains `aa_ref` and, when
  given one, requires an exact match, returning `NULL` on mismatch so the caller
  falls back rather than scoring another variant's predictors. All three
  harnesses now pass the reference residue.

### Added

- **Degraded predictor caches are reported and refused.** REVEL, AlphaMissense
  and UCSC conservation load independently of dbNSFP, and a missing one lowers
  PP3 strength without changing the row count. `record_cache_degradation()`
  records any gene missing a cache or below 95% UCSC coverage; the run lists
  them and exits non-zero unless `--allow-degraded` is passed.
- `analyses/tests/test_dbnsfp_aa_lookup.R`, built on the real G51D/N51D
  collision.

### Changed

- **Analysis parameters match the manuscript.** The harnesses hardcoded allelic
  heterogeneity 0.5, penetrance 1.0, 125,748 alleles and `ac_cutoff` 13, giving a
  maximum credible allele frequency of 1.25e-4. Supplementary S1 states 1.0e-4,
  which comes from the app defaults (0.2 / 0.5 / 251,496 / 34). All three
  harnesses now use those, and read per-gene overrides from the universe so SNCA
  runs at its own prevalence 1 in 10,000, allelic heterogeneity 0.5 and
  penetrance 0.6 (max AF 4.17e-5, max AC 16).
- Headless plots save on white. `densityplot()` and `clinvar_ccrsplot()` add only
  `theme()` overrides, so their background is transparent; the app paints white
  through plotly but a PNG device writes RGB without alpha and flattened it to
  black, making half of every headless figure black.
- The CCRS panel's y-axis title read `ClinVar/PTMs/CCRs/PS`. The row label was
  renamed to Hot in 1.1.0 but the axis title was missed.

## [1.1.7] - 2026-09-06

User-facing text only. **No classification changes** — no engine code was
touched, only the strings the app displays.

### Changed

- Landing page, feature list and Variant Summary legend described the engine as
  "hybrid Richards 2015 rule-based + Tavtigian Bayesian scoring". Classification
  has been points-only since 1.1.4, so they now read: Richards et al. (2015)
  criteria, scored on the Tavtigian et al. (2020) point scale with Pejaver et al.
  (2022) PP3/BP4 calibration and ClinGen SVI strength recommendations.
- PP5 and BP6 tooltips say the criterion is shown for context and not scored
  (retired by ClinGen SVI).
- PS3 tooltip says the published mutagenesis is for *this* substitution, and the
  site branch no longer implies a PTM annotation alone establishes function.

## [1.1.6] - 2026-09-06

MDS strength tiers reduced to two. **No change to the default configuration**
(`varviz.mds_tiered = FALSE`, MDS at Moderate); the opt-in tiered configuration
now yields Strong instead of Moderate-plus for MDS ≤ −8 to −12.

### Changed

- **`PM1_moderate_plus` (+3) retired.** The Tavtigian point scale has no
  half-step between Moderate (2) and Strong (4), and the LR+ at MDS ≤ −8 lands
  between the two strength cut-points on every benign arm measured (11.2
  genome-wide 2-star, 14.5 on 1-star-only, 12.1–17.4 against the Kwon et al.
  2026 control sets), so that range is reported as a confident Moderate rather
  than a separate tier. With the exploratory tier enabled, PM1 from MDS is
  Moderate (+2) at ≤ −4 and Strong (+4) at ≤ −12; nothing in between.
- The retired tag is still recognised by `lib/clinvar_blind.R` and
  `repro/07_regenerate.R` so summaries written by earlier versions still
  demote and tabulate correctly.

## [1.1.5] - 2026-09-06

Analysis scripts only. **No classification changes.**

### Fixed

- `24_clinvar_mds_lr.R` had been unrunnable since 13 Aug: the rebuilt
  `data/pfam_pssm_human.rds` stores `family` as a factor and `nzchar(factor)`
  errors. Now `as.character()`. The manuscript LR table reproduces exactly.

### Added

- `25_clinvar_extract.R --stars=1` writes a separate ≥1-star ClinVar missense
  set; `24_clinvar_mds_lr.R --in= --review=single|all --out=` scores it. Used
  for an exploratory out-of-sample check of the MDS tiers (REPRODUCIBILITY.md
  "Exploratory"): Strong replicates on 1-star-only variants (LR+ 32.1,
  95% CI 20.6–50.2 at MDS ≤ −12). Not a manuscript number; defaults unchanged.

## [1.1.4] - 2026-09-06

Evidence-engine revision. **Changes classifications.** Every
`ps_*` run, the manuscript numbers, Figure panels and Supplementary Table S2
must be regenerated against this engine before being quoted.

### Changed

- **Classification is points-only.** `classify_acmg()` sums Tavtigian 2020
  points over one module-level table, `ACMG_TAG_PTS`, and bands them
  (P >= 10, LP 6-9, VUS 0-5 with High/Mid/Low sub-tiers, LB -1..-6, B <= -7),
  with BA1 stand-alone. The Richards 2015 rule ladder that ran first is gone:
  it counted tags by prefix (`PS1_supporting + PM2` reached Likely Pathogenic
  at 3 points; `PS1_moderate + PS2` reached Pathogenic at 6) and matched
  pathogenic combinations before looking at benign evidence (`PS1 + PS2 + BA1`
  returned Pathogenic at 0 points). Reduced-strength tags now score the
  strength they were assigned, and conflicting evidence cancels. The `rule`
  field reads `"score N pts"` or `"BA1 (stand-alone)"`.
- **PM2 is Supporting (+1)**, per the ClinGen SVI recommendation of 4 Sep 2020.
  PVS1 + PM2 = 9 still reaches Likely Pathogenic, as that recommendation
  specifies.
- **PP5 and BP6 no longer score** (retired by ClinGen SVI, 2018). They are still
  emitted and displayed at 0 points.
- **No PP3 upgrade from predictor agreement.** AlphaMissense >= 0.90 with
  REVEL >= 0.773 used to promote PP3 to Strong as a "PS3 proxy". Two in-silico
  predictors are one evidence line; PP3 strength now comes only from the
  Pejaver 2022 calibrated thresholds. The convergence is still noted in the
  narrative.
- **PTM location is not experimental evidence.** A phospho / ubiquitin /
  acetyl / disulfide annotation at the residue used to emit `PS3_supporting`;
  it now carries the non-scoring `PP_PTM` marker and stays visible in
  `PTM_Info` / `PTM_Strength`.
- **Mutagenesis PS3 requires the tested substitution to match.** The UniProt
  parser keeps `alternativeSequence` (new `alt_aa` column); `PS3_supporting`
  fires only when the queried alt residue was the one assayed. S50A "Loss of
  activity" no longer scores for S50F. Unmatched or unknown: note shown,
  nothing scored.
- **MDS corroborates, it does not stack.** Where a pathway PM1 and MDS both
  fire, the stronger of the two is taken (`max`), never the sum; Moderate PM1 +
  Moderate MDS stays Moderate. The "release conservation to PP3" step that
  depended on the sum is removed; `varviz.mds_frees_cons` is accepted as a
  no-op.
- **MDS LR tiers are off by default** (`varviz.mds_tiered = FALSE`). The
  submission configuration is Moderate-only MDS; the +3 / +4 tiers remain
  available as an exploratory option (`ps_tiered_harness.R`, or
  `VARVIZ_MDS_TIERED=TRUE` for `ps_final_harness.R`, whose env flags are now
  validated instead of treating any non-"FALSE" string as TRUE).

### Added

- `analyses/tests/test_acmg_points_only.R`: strength-suffix and conflicting-
  evidence cases, SVI PM2 rule, retired criteria, band edges, PP1/PP4 cap.
  `test_uniprot_sites.R` gains the alt-residue gating cases.

## [1.1.3] - 2026-09-06

Pipeline audit fixes (analysis scripts and harnesses only). **No classification
changes** — `classify_acmg()` and `build_variant_table()` are untouched; every
call the app or a harness produces is identical. What changes is whether a
failed run can masquerade as a finished one.

### Fixed

- **Harnesses no longer checkpoint a gene whose data sources failed.** New
  `analyses/lib/harness_guard.R`: `harness_fetch()` wraps the eight gene-level
  fetches (Pfam, UniProt, gnomAD, ClinVar, CCRS, AlphaFold, mean pathogenicity,
  gene info) plus the Ensembl exon and dbNSFP pre-loads, records each failure in
  `options(varviz.harness_fetch_failed)`, and `run_one()` refuses the checkpoint
  when anything new failed. Applied to the shared `05_classify_harness.R` (all
  six `ps_*` wrappers), `ps_final_harness.R` (which previously watched only
  three sentinel families) and `repro/08_casestudy_harness.R`. A run with any
  aborted gene now exits 1 instead of writing a partial `summary.tsv`.
- **`summary.tsv` is never overwritten silently.** The shared harness needs
  `--force`, `ps_final_harness.R` needs `VARVIZ_FORCE=1`. The manuscript numbers
  were read from those files.
- **`repro/run_all.sh` propagates a claims mismatch.** `02_reconcile.R`'s exit
  status was swallowed by `|| true`, so the driver always exited 0.
- **DOLPHIN failures are no longer cached as answers.** `lib/dolphin.R` stops
  caching NA (a timeout / 429 / 500 lived for the rest of the session);
  `lib/dolphin_bulk.R` writes `pm1 = NA` on a failed fetch and retries NA rows
  on the next run instead of recording `FALSE`. Re-probing the existing
  per-gene caches showed GCK, KRAS, NUDT15 and PTEN held thousands of HTTP-500s
  recorded as "no PM1"; those rows are being refetched.
- **Frozen inputs need `--force` to regenerate.** `01_pull_varibench.R`,
  `02_pull_mavedb.R`, `25_clinvar_extract.R` refuse to overwrite
  `varibench_canonical.tsv`, `mavedb_canonical.tsv`,
  `clinvar_missense_2star.tsv` when they exist, and stop on zero rows.
- **Empty joins fail loud.** `22_mds_benchmark.R` stops if the VariBench join
  is empty, under half-matched, or single-class; `24_clinvar_mds_lr.R` prints
  the rows dropped at each join and stops if either P or B arm is empty.
- **`17_merge_mane_into_rdata.R` checks that its backup of `VarViz.RData`
  succeeded** before overwriting the file.
- **AUROC bootstrap CI is reproducible.** `compute_metric_suite()` gains
  `seed = 1L` (scoped; caller's RNG restored). `seed = NULL` keeps the old
  behaviour.

### Added

- Plain-R offline tests: `test_harness_guard.R`, `test_dolphin_bulk_failure.R`,
  `test_dolphin_failure_cache.R`, `test_metric_suite_seed.R`.

## [1.1.2] - 2026-08-30

Dead code and dependency removal. **No classification changes** — nothing in this
release touches the evidence engine, the point ladder, or any export column.

### Removed

- **Five `output$` blocks that no UI ever rendered.** `multicons_status` (57
  lines), `consurf_status` (88), `mplot_container` (9), `debug_cols` (4) and
  `highlight` (2) had no `uiOutput`/`plotOutput` counterpart anywhere in `ui.R`
  or in any `renderUI`, so none of them was reachable. The dynamic-height
  `mplot_container` in particular was superseded by the fixed-height
  `plotlyOutput("mplot")` that `ui.R` actually renders. The `highlight_data`
  reactive fed only the dead `output$highlight` table and went with it.
- **Three package dependencies.** `DT` (its only call site was the dead
  `output$highlight`), `markdown` (loaded in `ui.R`, never called), and
  `shinycssloaders` from `server.R` (its only `withSpinner` was in the dead
  `mplot_container`; `ui.R` still loads it for the one live spinner).
- **`tm`.** The word-cloud text pipeline ran `tolower` → `removeNumbers` →
  stopwords → `removePunctuation` → `stripWhitespace` on text that the
  preceding `gsub("[^[:alpha:][:space:]]", " ", ...)` had already reduced to
  letters and spaces, so two of those steps were no-ops and the contraction
  stopwords (`don't`, `it's`, …) were unreachable. Replaced with base-R
  tokenisation plus the reachable stopwords, keeping `TermDocumentMatrix`'s
  three-character minimum. `analyses/tests/test_wordcloud_tokens.R` asserts the
  new tokeniser reproduces the `tm` term frequencies exactly, and skips when
  `tm` is not installed.

Together this drops four packages from the deployed bundle, which matters
against the shinyapps.io free-tier memory ceiling.

## [1.1.1] - 2026-08-30

Display and export text only. **No classification changes.**

### Fixed

- **A transcript accession was shown as the ClinVar condition.** When ClinVar
  returns no `trait_set`, the fallback took the title text before the gene
  symbol; on `NM_003042.4(SLC6A1):c.914C>T (p.Ala305Val)` its pattern matched
  only the `4(`, so the capture kept `NM_003042.` and that reached the variant
  card and the `ClinVar_Trait` column as a condition name. The fallback now
  rejects accession-shaped results and trims a trailing accession stem, so
  `Noonan syndrome, NM_002834.5(PTPN11):...` yields `Noonan syndrome`.
- **`clean_trait()` was applied to the narrative comment only**, so the raw
  value still reached the card, the evidence card and the export. It now runs
  on the column, and was hoisted to the top level -- it had been local to
  `generate_acmg_comment()`, where the column could not have called it.
- **A same-codon ClinVar match displayed the other variant's call as this
  variant's.** `p.Ala305Thr` showed a red "Pathogenic" from the `p.Ala305Val`
  record while being absent from ClinVar itself; only a small "(same codon)"
  marked the difference. The row now names the source and drops the red:
  `p.Ala305Val: Pathogenic - same codon, not this variant`. Scoring was already
  correct -- PP5 requires an exact match, so the variant received
  `PM5_supporting`, not PP5.

## [1.1.0] - 2026-08-29

### Fixed — wrong answers

- **Coding and genomic HGVS were coerced into protein positions.** `p.` was
  prepended to whatever was typed, so `c.289C>T` scored residue 289 and
  `NM_000388.4:c.2968G>A` scored 388, the transcript version. Now refused
  outright, all-or-nothing: those notations cannot be placed on the sequence.
- **The reference residue was never checked.** `A2ML1 p.I554N` returned a full
  classification of residue 554, which carries V. Inputs are now compared
  against the UniProt canonical sequence; mismatches are skipped individually
  with a persistent warning, and the run is blocked only when none survive.
- **`highlight()` failed when every variant was filtered out** with "arguments
  imply differing number of rows: 0, 1", because the gate read the reactive
  that had already removed them instead of the raw input.
- **Gene-level APIs fired on rejected submissions** — UniProt, UCSC, ClinVar and
  gnomAD were all called before the notation was validated.

### Added

- **ClinGen gene-disease validity restored.** All three per-gene sources had
  failed silently: `ldh.genome.network` 404s for every gene, GenCC's
  `validity-prop` answers `{"message": ""}`, and the eRepo branch queried
  variant interpretations with a filter that endpoint ignores. Now read from the
  published curation table (~3668 curations, ~3029 genes), fetched once per
  session. **Does not change any classification**: of the 58 genes across both
  validation cohorts, the only three that could newly gain PP2 already have it
  from ClinVar counts, and the sole BP1-suppression candidate is already
  Pathogenic without BP1.
- **PM1 derivation on hover**, recorded in the new `PM1_Derivation` column where
  the points are decided — the ladder caps at 4, so a final `PM1_strong` cannot
  be decomposed after the fact.
- **Run-parameter header on exported TSVs**, stamped when Go is pressed rather
  than at download, including `variants_requested` alongside `variants` so a
  skipped entry is visible in the file.

### Changed

- The plot's **PS** row is now **Hot**. It draws permutation-significant ClinVar
  hotspots, and the old label read as the ACMG Strong tier — an empty row looked
  like a contradiction when a variant scored `PM1_strong` by another pathway.
  Renamed in the plot, the track checkbox, the landing page and help.
- Help documents all five rows of the ClinVar/PTM/CCRS/Hot panel and states that
  they are independent PM1 pathways.
- `ClinGen_Disease` and `ClinGen_MOI` no longer export empty (the call resolved
  to no function).
- Runtime scratch files write to `tempdir()` instead of accumulating in the app
  directory.
- The completion toast waits for the gene panel to render.

## [1.0.0] - 2026-08-26

State of the engine at Human Mutation submission, tagged
`pre-human_mutation-submission`. Every number in the manuscript and
supplementary was produced by this version.
