"""Fetch the three reference tables VarViz reads but does not distribute.

They come from third parties whose redistribution terms are not stated, so the
repository carries this script instead of a copy. Run once from the repo root:

    python3 analyses/fetch_third_party_tables.py [--out-root DIR] [--only grantham,hotspots,misz]

  data/vcep/grantham_1974.tsv
      Amino-acid distances, Grantham 1974, from AAindex entry GRAR740104
      (genome.jp). Used by the PM5 Grantham check (TP53, GCK).
  data/cancerhotspots_20261128/tp53_hotspot_counts.tsv
      TP53 single-residue hotspot counts from the cancerhotspots.org API.
      Used by TP53 PM1.
  data/vcep/gnomad_v4_misz.tsv
      gnomAD v4.1.2 missense constraint for every gene, from the release file
      on the gnomAD public bucket (575 MB, read as a stream, not stored).
      Used by the PP2 constraint gate.

Live sources change. The hotspot and constraint tables fetched today can differ
from the ones a given release was benchmarked on; the script prints row counts.
"""
import argparse, json, os, re, sys, urllib.request, zlib

UA = {"User-Agent": "varviz-fetch"}


def get(url, data=None, headers=None):
    req = urllib.request.Request(url, data=data, headers={**UA, **(headers or {})})
    return urllib.request.urlopen(req, timeout=60).read()


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path + ".part", "w") as f:
        f.write(text)
    os.replace(path + ".part", path)
    print(f"wrote {path}: {text.count(chr(10)) - 1} rows")


def grantham(root):
    t = get("https://www.genome.jp/dbget-bin/www_bget?aaindex:GRAR740104").decode()
    m = re.search(r"M rows = (\w{20}), cols = (\w{20})\s*\n(.*?)\n//", t, re.S)
    if not m or m[1] != m[2]:
        sys.exit("grantham: AAindex entry GRAR740104 not in the expected format")
    aa = m[1]
    tri = [[float(x) for x in line.split()] for line in m[3].strip().split("\n")]
    if [len(r) for r in tri] != list(range(1, 21)):
        sys.exit("grantham: matrix is not 20-row lower triangular")
    d = lambda i, j: tri[max(i, j)][min(i, j)]
    rows = [f"{a}\t{b}\t{d(i, j):g}" for i, a in enumerate(aa) for j, b in enumerate(aa)]
    write(os.path.join(root, "data/vcep/grantham_1974.tsv"), "aa1\taa2\tdistance\n" + "\n".join(rows) + "\n")


def hotspots(root):
    d = json.loads(get("https://www.cancerhotspots.org/api/hotspots/single"))
    rows = []
    for r in d:
        if r.get("hugoSymbol") != "TP53" or r.get("transcriptId") != "ENST00000269305" or r.get("type") != "single residue":
            continue
        pos = r["aminoAcidPosition"]["start"]
        ref = re.sub(r"\d+$", "", r["residue"])
        rows += [(pos, ref, alt, n) for alt, n in r["variantAminoAcid"].items()]
    if not rows:
        sys.exit("hotspots: no TP53 single-residue records returned")
    rows.sort(key=lambda x: (x[0], x[1], x[2]))
    write(os.path.join(root, "data/cancerhotspots_20261128/tp53_hotspot_counts.tsv"),
          "gene\tpos\tref\talt\tcount\n" + "".join(f"TP53\t{p}\t{r}\t{a}\t{n}\n" for p, r, a, n in rows))


MISZ_URL = ("https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1.2/constraint/"
            "gnomad.v4.1.2.constraint_metrics.tsv.bgz")


def misz(root):
    """One row per gene: the MANE Select Ensembl transcript, else the canonical one."""
    r = urllib.request.urlopen(urllib.request.Request(MISZ_URL, headers=UA), timeout=120)
    z, buf, col, best = zlib.decompressobj(31), b"", None, {}
    want = ("mis.z_score", "mis.oe", "mis.oe_ci.upper")
    for chunk in iter(lambda: r.read(1 << 20), b""):
        while chunk:                                   # bgzf is concatenated gzip members
            buf += z.decompress(chunk)
            chunk = z.unused_data if z.eof else b""
            if z.eof:
                z = zlib.decompressobj(31)
        *lines, buf = buf.split(b"\n")
        for line in lines:
            c = line.decode().split("\t")
            if col is None:
                col = {n: c.index(n) for n in ("gene", "transcript", "canonical", "mane_select") + want}
                continue
            if len(c) <= max(col.values()) or not c[col["transcript"]].startswith("ENST"):
                continue
            rank = 0 if c[col["mane_select"]] == "true" else 1 if c[col["canonical"]] == "true" else 2
            try:
                v = [float(c[col[k]]) for k in want]
            except ValueError:
                continue
            g = c[col["gene"]]
            if rank < 2 and v[0] == v[0] and (g not in best or rank < best[g][0]):
                best[g] = (rank, v)
    if len(best) < 15000:
        sys.exit(f"misz: only {len(best)} genes parsed; nothing written")   # never write a short table
    write(os.path.join(root, "data/vcep/gnomad_v4_misz.tsv"), "gene\tmis_z\toe_mis\toe_mis_upper\n" +
          "".join(f"{g}\t" + "\t".join(repr(x) for x in best[g][1]) + "\n" for g in sorted(best)))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-root", default=".")
    ap.add_argument("--only", default="grantham,hotspots,misz")
    a = ap.parse_args()
    for what in a.only.split(","):
        {"grantham": grantham, "hotspots": hotspots, "misz": misz}[what](a.out_root)
