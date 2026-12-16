"""Merge a run with a rerun of some of its genes: rows of rerun genes replace the base rows.

usage: 31_merge_canon.py <base_run_dir> <rerun_dir> <out_dir>
Writes <out_dir>/summary.tsv. Fails if the rerun changes the variant set of a gene.
"""
import csv, glob, os, sys

base, rerun, out = sys.argv[1:4]
rows = list(csv.DictReader(open(f"{base}/summary.tsv"), delimiter="\t"))
cols = list(rows[0])
new = {}
for f in glob.glob(f"{rerun}/classifications/*__dual.tsv"):
    for r in csv.DictReader(open(f), delimiter="\t"):
        new[(r["gene"], r["p_notation"])] = r
genes = {g for g, _ in new}
old_keys = {(r["gene"], r["p_notation"]) for r in rows if r["gene"] in genes}
assert old_keys == set(new), (sorted(old_keys ^ set(new))[:5], base, rerun)
os.makedirs(out, exist_ok=False)
moved = 0
with open(f"{out}/summary.tsv", "w", newline="") as fh:
    w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
    w.writeheader()
    for r in rows:
        n = new.get((r["gene"], r["p_notation"]), r)
        moved += n["varviz_classification_full"] != r["varviz_classification_full"] or n["varviz_classification_blind"] != r["varviz_classification_blind"]
        w.writerow(n)
print(f"{out}: {len(rows)} rows, {len(genes)} genes replaced ({len(new)} rows), {moved} tier changes")
