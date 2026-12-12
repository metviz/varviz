#!/usr/bin/env python3
"""Report every data-source failure recorded in a harness run's logs.

A source that fails inside the engine is caught and the gene is scored without
it, so the row count stays right and nothing stops. This reads the harness logs
of one or more run directories and lists each failure by gene and source.

    python3 analyses/report_silent_failures.py <run_dir> [<run_dir> ...]

For each gene only its last scoring pass counts as the result; a failure in an
earlier pass that a retry replaced is listed as "retried". A line that looks
like a failure but matches no known pattern is listed as "unclassified", so a
new kind of failure is shown rather than dropped. Writes
<run_dir>/silent_failures.tsv and exits 1 if any failure reached a result.
"""

import glob
import os
import re
import sys

GENE_START = re.compile(r"^\[\s*\d+/\d+\]\s+(\S+)")
CACHED = re.compile(r"^\s*\[(\S+)\] cached -> ", re.M)

# (source, pattern, sticky). A sticky failure is cached for the whole process,
# so it applies to every later gene in the same log until the source loads.
FAILURES = [
    ("ClinGen validity table", re.compile(r"\[ClinGen GV\] Could not load"), True),
    (
        "Ensembl lookup",
        re.compile(r"\[UCSC Cons\] Ensembl .*failed for .* after retries"),
        False,
    ),
    ("gene-level fetch", re.compile(r"FETCH FAILED"), False),
    ("predictor values", re.compile(r"DEGRADED:"), False),
    ("local predictors", re.compile(r"LOCAL PREDICTORS FAILED TO LOAD"), False),
    ("gene aborted", re.compile(r"\bABORT:"), False),
]
STICKY_CLEARED = {"ClinGen validity table": re.compile(r"\[ClinGen GV\] Loaded \d+")}

# Retries that were followed by another attempt, and the curl detail lines
# that trail an error already matched above.
TRANSIENT = re.compile(
    r"attempt \d+ (error|HTTP)|^Operation timed out after|^Server returned nothing"
)

# Looks like a failure, is not one: the source has nothing for this gene, or
# the line is a note the harness prints about its own guards.
BENIGN = re.compile(
    r"alphafold\.ebi\.ac\.uk|\[AlphaFold|\[ClinGen LDH\]|preload unavailable|not a failure"
    r"|Skipped \(|skipped \d+ non-missense|already exists|mds_unavailable"
    r"|^Warning messages?:|^There were \d+ warnings|\[harness\] FAIL:|Using primed"
    r"|\[ClinGen GV\] No curation|In file\(con"
)
SUSPECT = re.compile(
    r"fail|could not|cannot|error|timed? ?out|HTTP [45]\d\d|unreachable|refus|degraded",
    re.I,
)


def scan_log(path):
    """Yield (gene, source, detail) for every failure line in one log."""
    gene, sticky = "(startup)", {}
    with open(path, errors="replace") as fh:
        for raw in fh:
            line = raw.strip()
            m = GENE_START.match(line)
            if m:
                gene = m.group(1)
                for source, detail in sticky.items():
                    yield gene, source, detail + " (cached for the process)"
                continue
            for source, cleared in STICKY_CLEARED.items():
                if cleared.search(line):
                    sticky.pop(source, None)
            for source, pattern, is_sticky in FAILURES:
                if pattern.search(line):
                    if is_sticky:
                        sticky[source] = line[:160]
                    yield gene, source, line[:160]
                    break
            else:
                if TRANSIENT.search(line):
                    yield gene, "transient", line[:160]
                elif SUSPECT.search(line) and not BENIGN.search(line):
                    yield gene, "unclassified", line[:160]


def scan_run(run_dir):
    """Rows of (gene, source, status, n, detail) for one run directory."""
    logs = sorted(
        glob.glob(os.path.join(run_dir, "harness.*.log")), key=os.path.getmtime
    )
    last_log, found = {}, []
    for log in logs:
        for gene, source, detail in scan_log(log):
            found.append((log, gene, source, detail))
        with open(log, errors="replace") as fh:
            text = fh.read()
        # A later pass that only re-reads a gene's checkpoint did not score it.
        reused = set(CACHED.findall(text))
        for line in text.splitlines():
            m = GENE_START.match(line.strip())
            if m and m.group(1) not in reused:
                last_log[m.group(1)] = log
    rows = {}
    for log, gene, source, detail in found:
        if source == "transient":
            status = "retried"
        elif last_log.get(gene, log) != log:
            status = "retried"
        elif source == "gene aborted":
            status = "NOT IN RESULT"
        else:
            status = "IN RESULT"
        key = (gene, source, status)
        n, first = rows.get(key, (0, detail))
        rows[key] = (n + 1, first)
    return len(logs), [(g, s, st, n, d) for (g, s, st), (n, d) in sorted(rows.items())]


def main(run_dirs):
    bad = False
    for run_dir in run_dirs:
        n_logs, rows = scan_run(run_dir)
        name = os.path.basename(os.path.normpath(run_dir))
        if not n_logs:
            print(f"{name}: NO HARNESS LOGS FOUND")
            bad = True
            continue
        with open(os.path.join(run_dir, "silent_failures.tsv"), "w") as out:
            out.write("gene\tsource\tstatus\tlines\tfirst_line\n")
            for row in rows:
                out.write("\t".join(str(x) for x in row) + "\n")
        live = [r for r in rows if r[2] != "retried"]
        retried = sum(1 for r in rows if r[2] == "retried")
        print(
            f"{name}: {n_logs} logs, {len(live)} failures in the result, {retried} retried"
        )
        by_source = {}
        for gene, source, status, _, detail in live:
            by_source.setdefault((source, status), []).append((gene, detail))
        for (source, status), hits in sorted(by_source.items()):
            genes = sorted({g for g, _ in hits})
            shown = ", ".join(genes[:12]) + (
                f", +{len(genes) - 12} more" if len(genes) > 12 else ""
            )
            print(f"    {status} | {source} | {len(genes)} genes: {shown}")
            if source == "unclassified":
                for detail in sorted({d for _, d in hits})[:5]:
                    print(f"        {detail}")
        bad = bad or bool(live)
    return 1 if bad else 0


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1:]))
