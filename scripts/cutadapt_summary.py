#!/usr/bin/env python3
# Verbatim from nf-core/ampliseq 2.18.0 bin/cutadapt_summary.py

# --- Import libraries, do initializations  ---#
import os
import re, sys
from sys import argv

usage = "Usage: cutadapt_summary.py <single_end/paired_end> cutadapt_log_*.txt"

# --- Check and read arguments ---#
if len(argv) < 3:
    exit(usage)
if argv[1] != "single_end" and argv[1] != "paired_end":
    exit(usage)

regexes = [
    r" -o (\S+) ",
    r"Total (?:read pairs|reads) processed:\s+([0-9,,]+)",
    r"Reverse-complemented:\s+([0-9,,]+)",
    r"(?:Pairs|Reads) written .+?:\s+([0-9,,]+)",
    r"(?:Pairs|Reads) written .+?:.*?\(([^)]+)",
]

columns = [
    "sample",
    "cutadapt_total_processed",
    "cutadapt_reverse_complemented",
    "cutadapt_passing_filters",
    "cutadapt_passing_filters_percent",
]

# --- Sample-key normalization -------------------------------------
# cutadapt logs the -o path (e.g. work/cutadapt/sample.one.basic_1.fastq.gz).
# Strip only the known output suffix so sample names containing dots keep
# their full identity and match merge_stats.R's sample keys.  Splitting on
# the first "." truncated dotted names (sample.one -> sample).
_SUFFIX_RES = (
    re.compile(r"\.(?:basic|trimmed)_[12](?:\.trim)?\.fastq\.gz$"),
    re.compile(r"[._][12]\.fastq\.gz$"),
    re.compile(r"\.fastq\.gz$"),
)


def sample_name(path):
    base = os.path.basename(path)
    for pattern in _SUFFIX_RES:
        stripped = pattern.sub("", base)
        if stripped != base:
            return stripped
    return base


# --- Search each file using regex ---#
print("\t".join(columns))
for FILE in argv[2:]:
    with open(FILE) as x:
        results = []
        TEXT = x.read()
        for REGEX in regexes:
            match = re.search(REGEX, TEXT)
            if match:
                results.append(match.group(1))
            else:
                results.append("")

        # Normalize the sample key: paths like
        # "work/cutadapt/sample.one.basic_1.fastq.gz" and
        # "data/sample.one.trimmed_1.fastq.gz" both yield "sample.one",
        # the same key merge_stats.R uses.
        results[0] = sample_name(results[0]) if results[0] else ""

        # output per file
        print("\t".join(results))
