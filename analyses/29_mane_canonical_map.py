#!/usr/bin/env python3
"""Residue map from the MANE Select protein to the UniProt canonical isoform.

Variants are named on the MANE protein; the Pfam map behind MDS is numbered on
the UniProt canonical isoform. For genes where the two differ this writes, per
MANE position, the canonical position holding the same aligned residue.

usage: 29_mane_canonical_map.py <gene_mane.tsv> <fasta_cache_dir> <out.tsv> GENE [GENE ...]
       GENE may be ALL: every gene whose app accession and MANE protein differ in length.
A gene that cannot be fetched or checked is skipped, listed in <out.tsv>.failures.tsv and
on stderr, and the exit status is 1.
Sequences come from rest.uniprot.org (canonical) and rest.ensembl.org (MANE)
and are cached as plain text in fasta_cache_dir (an otherwise empty directory).
"""
import csv, os, sys, time, urllib.error, urllib.request
from Bio import Align
from Bio.Align import substitution_matrices

AA = set("ACDEFGHIKLMNPQRSTVWYUX")

def fetch(url, path):
    if not os.path.exists(path):
        req = urllib.request.Request(url, headers={"User-Agent": "sequence-fetch/1.0"})
        for wait in (0, 20, 60, 180):   # the servers answer 429 under sustained load
            time.sleep(wait)
            try:
                with urllib.request.urlopen(req, timeout=60) as r:
                    body = r.read()
                break
            except urllib.error.HTTPError as e:
                if e.code not in (429, 500, 502, 503, 504) or wait == 180: raise
            except (TimeoutError, urllib.error.URLError):   # a stalled read is retried like a 5xx
                if wait == 180: raise
        with open(path, "wb") as f:
            f.write(body)
        time.sleep(0.4)
    seq = "".join(l.strip() for l in open(path) if not l.startswith(">")).rstrip("*")
    if not seq or set(seq) - AA:
        raise ValueError(f"not a protein sequence: {path}")
    return seq

def main():
    mane_tsv, cache, out = sys.argv[1:4]
    genes = sys.argv[4:]
    rows = {r["gene_name"]: r for r in csv.DictReader(open(mane_tsv), delimiter="\t")}
    if genes == ["ALL"]:
        genes = sorted(g for g, r in rows.items() if r["uniprot_id"] and r["mane_ensembl"]
                       and r["uniprot_len"] != r["mane_prot_len"])
    failed = []
    al = Align.PairwiseAligner(mode="global", open_gap_score=-10, extend_gap_score=-0.5)
    al.substitution_matrix = substitution_matrices.load("BLOSUM62")
    with open(out, "w") as f:
        f.write("gene\tmane_pos\tcanon_pos\taa\n")
        for g in genes:
          try:
              r = rows[g]
              enst = r["mane_ensembl"].split(".")[0]
              canon = fetch(f"https://rest.uniprot.org/uniprotkb/{r['uniprot_id']}.fasta", f"{cache}/{r['uniprot_id']}.fasta")
              mane = fetch(f"https://rest.ensembl.org/sequence/id/{enst}?type=protein;content-type=text/plain", f"{cache}/{enst}.txt")
              # the stored lengths are the join's own record of both proteins
              assert len(canon) == int(r["uniprot_len"]), (g, "canonical length", len(canon), r["uniprot_len"])
              assert len(mane) == int(r["mane_prot_len"]), (g, "MANE length", len(mane), r["mane_prot_len"])
              # BLOSUM62 has no selenocysteine column; align it as X, compare the real letters below
              a = al.align(mane.replace("U", "X"), canon.replace("U", "X"))[0]
              n = 0
              for (ms, me), (cs, ce) in zip(*a.aligned):
                  for i in range(me - ms):
                      if mane[ms + i] == canon[cs + i]:   # identical residues only
                          f.write(f"{g}\t{ms + i + 1}\t{cs + i + 1}\t{mane[ms + i]}\n"); n += 1
              print(f"{g}: MANE {len(mane)} aa, canonical {len(canon)} aa, {n} positions mapped "
                    f"({100 * n / len(mane):.1f}% of MANE), {sum(1 for l in [1] if mane == canon)} identical")
          except Exception as e:   # one bad gene must not cost the rest; it is reported, not hidden
            failed.append((g, f"{type(e).__name__}: {e}")); print(f"FAILED {g}: {failed[-1][1]}", file=sys.stderr)
    with open(out + ".failures.tsv", "w") as f:
        f.write("gene\treason\n" + "".join(f"{g}\t{m}\n" for g, m in failed))
    print(f"{len(genes) - len(failed)} genes mapped, {len(failed)} failed", file=sys.stderr)
    sys.exit(1 if failed else 0)

if __name__ == "__main__":
    main()
