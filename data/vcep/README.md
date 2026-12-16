Rule tables read by the ACMG engine. Each VARVIZ_*_TSV environment variable overrides a default path.

Distributed here, extracted from ClinGen Criteria Specification Registry content (https://cspec.genome.network):
max_strength.tsv, curated_rules_20261117.tsv, scope_rules_20261128.tsv, freq_rules_20261210.tsv (frequency rules, 128 genes),
pm5_rules_20261210.tsv (PM5 reference rules, 127 genes),
frequency_exceptions_merged.tsv. misz_genes.txt is the 180-gene list the constraint table covered before 1.2.21; it is no longer read.

ClinGen releases its curated content under CC0 1.0 (https://clinicalgenome.org/docs/terms-of-use/) and asks for
attribution: this content was obtained from the Clinical Genome Resource (www.clinicalgenome.org); the date in each
file name is the date of extraction. The tables are a restatement for this software, not the specifications themselves.

Not distributed, fetched by `python3 analyses/fetch_third_party_tables.py`:
- gnomad_v4_misz.tsv: gnomAD v4.1.2 missense constraint for every gene (gnomAD release file, MANE Select transcript, else canonical).
- grantham_1974.tsv: amino-acid distances, Grantham 1974, AAindex entry GRAR740104.

server.R stops at start-up with the fetch command when one of these is missing.
