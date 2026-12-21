#!/usr/bin/env bash
# Run DADA2 assignTaxonomy + addSpecies over chunked ASV FASTA files.
#
# Usage:
#   run_chunked_taxonomy.sh <input_fasta> <chunk_stem> <workdir> <assign_suffix> \
#     <assign_db> <species_db> <taxlevels_csv> <seed> <threads> <min_boot> \
#     <try_rc> <allow_multiple> <chunksize> <out_assign_tsv> <out_species_tsv>
#
# Every expected chunk is processed in order. Any Rscript failure aborts the
# run, every per-chunk table is checked for existence and row count against
# its chunk FASTA, and the concatenated tables are published only after all
# checks pass. Stale chunk files and previous output paths are removed before
# work starts so a failed or forced --rerun cannot reuse them as fresh results.
set -euo pipefail

# Locate sibling scripts relative to this script (works from the repo root,
# an external --workdir with source-linked scripts, or an absolute path).
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"

if [ "$#" -ne 15 ]; then
    echo "Usage: $0 <input_fasta> <chunk_stem> <workdir> <assign_suffix> <assign_db> <species_db> <taxlevels_csv> <seed> <threads> <min_boot> <try_rc> <allow_multiple> <chunksize> <out_assign_tsv> <out_species_tsv>" >&2
    exit 2
fi

input_fasta=$1
chunk_stem=$2
workdir=$3
assign_suffix=$4
assign_db=$5
species_db=$6
taxlevels=$7
seed=$8
threads=$9
min_boot=${10}
try_rc=${11}
allow_multiple=${12}
chunksize=${13}
out_assign=${14}
out_species=${15}

for f in "$input_fasta" "$assign_db" "$species_db"; do
    [ -s "$f" ] || { echo "ERROR: missing or empty input: $f" >&2; exit 1; }
done
case "$chunksize" in
    ''|*[!0-9]*|0) echo "ERROR: chunksize must be a positive integer: $chunksize" >&2; exit 1 ;;
esac
[ -n "$chunk_stem" ] || { echo "ERROR: empty chunk stem" >&2; exit 1; }
[ -n "$assign_suffix" ] || { echo "ERROR: empty assign suffix" >&2; exit 1; }
if [ -z "$workdir" ] || [ "$workdir" = "/" ] || [ "$workdir" = "." ] || [ "$workdir" = ".." ]; then
    echo "ERROR: refusing unsafe workdir: '$workdir'" >&2
    exit 1
fi
case "/$workdir/" in
    */../*) echo "ERROR: refusing unsafe workdir: '$workdir'" >&2; exit 1 ;;
esac

# Drop stale final outputs first: a failure below must not leave an older
# table that looks like a fresh publish.
rm -f -- "$out_assign" "$out_species"
# Fresh per-run scratch: removes stale chunks/tables from earlier runs.
rm -rf -- "$workdir"
mkdir -p -- "$workdir"

nseq=$(awk '/^>/{n++} END{print n+0}' "$input_fasta")
[ "$nseq" -gt 0 ] || { echo "ERROR: input FASTA has no sequences: $input_fasta" >&2; exit 1; }
nchunks=$(( (nseq + chunksize - 1) / chunksize ))

awk -v cs="$chunksize" -v stem="$chunk_stem" -v wd="$workdir" '
    BEGIN { n=0; c=0 }
    /^>/ {
        n++
        if ((n - 1) % cs == 0) {
            c++
            if (file) close(file)
            file = sprintf("%s/%s_%d.fasta", wd, stem, c)
        }
    }
    { if (file == "") exit 1; print > file }
' "$input_fasta" || { echo "ERROR: failed to split $input_fasta into chunks" >&2; exit 1; }

seen_seq=0
for ((i=1; i<=nchunks; i++)); do
    chunk="$workdir/${chunk_stem}_${i}.fasta"
    [ -s "$chunk" ] || { echo "ERROR: missing chunk $i expected at $chunk" >&2; exit 1; }
    chunk_n=$(awk '/^>/{n++} END{print n+0}' "$chunk")
    [ "$chunk_n" -gt 0 ] && [ "$chunk_n" -le "$chunksize" ] || {
        echo "ERROR: chunk $chunk has unexpected sequence count $chunk_n" >&2; exit 1;
    }
    seen_seq=$((seen_seq + chunk_n))

    echo "chunk $i/$nchunks: assignTaxonomy ($chunk_n sequences)" >&2
    if ! Rscript "$SCRIPT_DIR/dada2_assign_taxonomy.R" "$chunk" "$assign_db" "$assign_suffix" "$taxlevels" "$seed" "$threads" "$min_boot" "$try_rc" "$workdir"; then
        echo "ERROR: dada2_assign_taxonomy.R failed on chunk $i ($chunk)" >&2
        exit 1
    fi
    assign_tsv="$workdir/${chunk_stem}_${i}${assign_suffix}.tsv"
    rds="$workdir/${chunk_stem}_${i}${assign_suffix}.rds"
    [ -s "$assign_tsv" ] || { echo "ERROR: assignTaxonomy produced no non-empty table for chunk $i: $assign_tsv" >&2; exit 1; }
    [ -s "$rds" ] || { echo "ERROR: assignTaxonomy produced no RDS for chunk $i: $rds" >&2; exit 1; }

    echo "chunk $i/$nchunks: addSpecies" >&2
    if ! Rscript "$SCRIPT_DIR/dada2_add_species.R" "$rds" "$species_db" "$taxlevels" "$seed" "$allow_multiple" "$try_rc" "$workdir"; then
        echo "ERROR: dada2_add_species.R failed on chunk $i ($rds)" >&2
        exit 1
    fi
    species_tsv="$workdir/${chunk_stem}_${i}${assign_suffix}.species.tsv"
    [ -s "$species_tsv" ] || { echo "ERROR: addSpecies produced no non-empty table for chunk $i: $species_tsv" >&2; exit 1; }

    rows_a=$(( $(awk 'END{print NR+0}' "$assign_tsv") - 1 ))
    rows_s=$(( $(awk 'END{print NR+0}' "$species_tsv") - 1 ))
    [ "$rows_a" -eq "$chunk_n" ] || {
        echo "ERROR: $assign_tsv has $rows_a data rows, expected $chunk_n" >&2; exit 1;
    }
    [ "$rows_s" -eq "$chunk_n" ] || {
        echo "ERROR: $species_tsv has $rows_s data rows, expected $chunk_n" >&2; exit 1;
    }
    hdr_a=$(head -n 1 "$assign_tsv")
    hdr_s=$(head -n 1 "$species_tsv")
    [ -n "$hdr_a" ] && [ -n "$hdr_s" ] || { echo "ERROR: empty header in chunk $i tables" >&2; exit 1; }
    [ "$(printf '%s\n' "$hdr_a" | cut -f1)" = "ASV_ID" ] || { echo "ERROR: unexpected header in $assign_tsv" >&2; exit 1; }
    [ "$(printf '%s\n' "$hdr_s" | cut -f1)" = "ASV_ID" ] || { echo "ERROR: unexpected header in $species_tsv" >&2; exit 1; }
    if [ "$i" -eq 1 ]; then
        first_hdr_a=$hdr_a
        first_hdr_s=$hdr_s
    else
        [ "$hdr_a" = "$first_hdr_a" ] || { echo "ERROR: header mismatch between chunks in $assign_tsv" >&2; exit 1; }
        [ "$hdr_s" = "$first_hdr_s" ] || { echo "ERROR: header mismatch between chunks in $species_tsv" >&2; exit 1; }
    fi
done
[ "$seen_seq" -eq "$nseq" ] || { echo "ERROR: processed $seen_seq sequences, expected $nseq" >&2; exit 1; }

tmp_assign="$workdir/.aggregate_assign.tsv"
tmp_species="$workdir/.aggregate_species.tsv"
head -n 1 "$workdir/${chunk_stem}_1${assign_suffix}.tsv" > "$tmp_assign"
for ((i=1; i<=nchunks; i++)); do
    tail -n +2 "$workdir/${chunk_stem}_${i}${assign_suffix}.tsv"
done | sort >> "$tmp_assign"
head -n 1 "$workdir/${chunk_stem}_1${assign_suffix}.species.tsv" > "$tmp_species"
for ((i=1; i<=nchunks; i++)); do
    tail -n +2 "$workdir/${chunk_stem}_${i}${assign_suffix}.species.tsv"
done | sort >> "$tmp_species"

rows_a=$(( $(awk 'END{print NR+0}' "$tmp_assign") - 1 ))
rows_s=$(( $(awk 'END{print NR+0}' "$tmp_species") - 1 ))
[ "$rows_a" -eq "$nseq" ] || { echo "ERROR: aggregated taxonomy table has $rows_a rows, expected $nseq" >&2; exit 1; }
[ "$rows_s" -eq "$nseq" ] || { echo "ERROR: aggregated species table has $rows_s rows, expected $nseq" >&2; exit 1; }

mkdir -p -- "$(dirname "$out_assign")" "$(dirname "$out_species")"
mv -f -- "$tmp_assign" "$out_assign"
mv -f -- "$tmp_species" "$out_species"
[ -s "$out_assign" ] && [ -s "$out_species" ] || { echo "ERROR: published output missing/empty" >&2; exit 1; }
echo "chunked taxonomy complete: $nchunks chunk(s), $nseq sequences" >&2
