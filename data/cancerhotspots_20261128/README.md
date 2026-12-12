tp53_hotspot_counts.tsv is not distributed with VarViz. Fetch it with

    python3 analyses/fetch_third_party_tables.py --only hotspots

Source: cancerhotspots.org single-residue hotspots, https://www.cancerhotspots.org/api/hotspots/single.
The table keeps TP53 (ENST00000269305 = NM_000546),
single-residue records only, one row per somatic amino-acid change with its tumour count.
Used by the TP53 expert-panel PM1 rule (GN009): 10 or more occurrences of the same change
give Moderate, 2 to 9 give Supporting. cancerhotspots.org lists only statistically significant
hotspot residues; a change absent from the table is treated as fewer than 2 occurrences.
The benchmarks in CHANGELOG.md used the copy downloaded 2026-11-28; the live source can change.
