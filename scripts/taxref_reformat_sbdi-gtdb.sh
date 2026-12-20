#!/bin/sh
# Transcribed from nf-core/ampliseq 2.18.0 bin/taxref_reformat_sbdi-gtdb.sh
#
# Formatting script for sbdi-gtdb files.
#
# We get the files with numbers as names. Loop over them and find out which
# looks like assignTaxonomy and addSpecies respectively, gunzip to proper
# names.
#
# Port hardening: strict mode and an explicit gzip -t integrity check so a
# truncated/corrupt archive fails closed instead of silently producing no
# output; unmatched inputs also fail with a clear error. Detection/writing
# semantics are unchanged from the 2.18.0 baseline.
set -eu

found_assign=0
found_species=0
for f in *; do
    [ -f "$f" ] || continue
    if file -L "$f" | grep -q 'gzip'; then
        gzip -t "$f" || { echo "ERROR: corrupt or truncated gzip input: $f" >&2; exit 1; }
        first=$(gunzip -c "$f" | head -n 1)
        if printf '%s\n' "$first" | grep -q '^>.*;.*;.*;.*;.*'; then
            gunzip -c "$f" > assignTaxonomy.fna
            found_assign=1
        elif printf '%s\n' "$first" | grep -q '^>.* .*'; then
            gunzip -c "$f" > addSpecies.fna
            found_species=1
        fi
    fi
done
[ "$found_assign" -eq 1 ] || { echo "ERROR: no assignTaxonomy-style gzip FASTA input found" >&2; exit 1; }
[ "$found_species" -eq 1 ] || { echo "ERROR: no addSpecies-style gzip FASTA input found" >&2; exit 1; }
