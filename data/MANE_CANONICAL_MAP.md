# mane_canonical_map.tsv

Residue map from the MANE Select protein to the UniProt canonical isoform, read by
`server.R` at start-up (`MANE_MAP`, used by `canonical_pos()`).

| Column | Meaning |
|---|---|
| `gene` | HGNC symbol |
| `mane_pos` | residue number on the MANE Select protein |
| `canon_pos` | residue number of the aligned, identical residue on the UniProt canonical isoform |
| `aa` | the residue, one-letter code |

1,590 genes, 1,268,023 rows. A gene is included when its MANE Select protein and its
UniProt canonical isoform differ in length; DUOX2 (equal length, one differing residue)
is also included. A MANE residue with no identical aligned residue has no row.

## How it was built

`analyses/29_mane_canonical_map.py`: global alignment of the two protein sequences
(BLOSUM62, gap open -10, gap extend -0.5), identical aligned residues only. Sequences
were retrieved on 2026-12-15 from the UniProt REST API (canonical isoform, by accession)
and the Ensembl REST API (MANE Select transcript, protein translation).

    python3 analyses/29_mane_canonical_map.py analyses/derived/gene_mane.tsv <cache_dir> <out.tsv> ALL

## Sources and terms

The file is derived data. It holds residue positions and residue letters taken from
the two source sequences, so the terms of both sources apply to it.

- **UniProt** (UniProt Consortium). Licensed under Creative Commons Attribution 4.0
  International (CC BY 4.0), https://www.uniprot.org/help/license. Attribution: The UniProt
  Consortium, UniProt: the Universal Protein Knowledgebase. Changes made: sequences were
  aligned to MANE Select proteins and reduced to a position map.
- **Ensembl** (EMBL-EBI). Ensembl places no restriction on access to or use of its data,
  https://www.ensembl.org/info/about/legal/disclaimer.html. MANE Select is a joint
  NCBI and EMBL-EBI transcript set.

The MIT licence of this repository covers the code. This file is redistributed under
CC BY 4.0, with the attribution above.

## Known gaps

- INTS6L, RAB12 and RNASEK have no rows. UniProt has replaced their canonical sequences
  with ones of the MANE Select length, while the AlphaMissense and Pfam tables still
  index the superseded sequences. No single map serves both, so these genes are read as
  given.
- Isoforms of equal length that differ in sequence are not detected (DUOX2 excepted).
