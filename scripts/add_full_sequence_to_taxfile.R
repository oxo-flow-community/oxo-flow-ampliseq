#!/usr/bin/env Rscript
# Base-R replacement for upstream bin/add_full_sequence_to_taxfile.py
# (nf-core/ampliseq 3.1.0 FORMAT_TAXRESULTS ITS branch).
#
# Maps an ITS-cut DADA2 taxonomy table back onto the full-length ASV
# sequences: drop the ITS-cut `sequence` column, outer-join the taxonomy
# table to the full ASV FASTA on ASV_ID, and write the full sequence in
# the trailing `sequence` column. Uses base R only so it runs in the
# R-only dada2 environment (envs/dada2.yaml); the upstream Python helper
# required pandas (and pandas' removed DataFrame.append), which is not
# present in that environment.
#
# Usage: Rscript add_full_sequence_to_taxfile.R <ASV_tax.tsv> <ASV_seqs.fasta> <outfile.tsv>
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
    stop("Usage: add_full_sequence_to_taxfile.R <ASV_tax.tsv> <ASV_seqs.fasta> <outfile.tsv>")
}
taxfile <- args[1]
fastafile <- args[2]
outfile <- args[3]

if (!file.exists(taxfile) || file.info(taxfile)$size <= 0) {
    stop("taxonomy table missing or empty: ", taxfile)
}
if (!file.exists(fastafile) || file.info(fastafile)$size <= 0) {
    stop("ASV FASTA missing or empty: ", fastafile)
}

tax <- read.table(taxfile, sep = "\t", header = TRUE, check.names = FALSE,
                  quote = "", comment.char = "", colClasses = "character",
                  na.strings = character(0), stringsAsFactors = FALSE)
if (!all(c("ASV_ID", "sequence") %in% colnames(tax))) {
    stop("taxonomy table must contain ASV_ID and sequence columns: ", taxfile)
}
if (nrow(tax) < 1) {
    stop("taxonomy table has no data rows: ", taxfile)
}
tax_ids <- tax$ASV_ID
if (any(is.na(tax_ids) | !nzchar(tax_ids))) {
    stop("taxonomy table has an empty ASV_ID")
}
if (anyDuplicated(tax_ids)) {
    stop("taxonomy table has duplicate ASV_ID values: ",
         paste(unique(tax_ids[duplicated(tax_ids)]), collapse = ", "))
}

read_fasta <- function(path) {
    lines <- readLines(path, warn = FALSE)
    ids <- character(0)
    seqs <- character(0)
    cur_id <- NULL
    cur_seq <- character(0)
    for (line in lines) {
        if (startsWith(line, ">")) {
            if (!is.null(cur_id)) {
                ids <- c(ids, cur_id)
                seqs <- c(seqs, paste0(cur_seq, collapse = ""))
            }
            cur_id <- trimws(sub("^>+", "", line))
            cur_seq <- character(0)
        } else if (!is.null(cur_id)) {
            cur_seq <- c(cur_seq, sub("[[:space:]]+$", "", line))
        } else if (nzchar(trimws(line))) {
            stop("malformed FASTA (sequence data before first header): ", path)
        }
    }
    if (!is.null(cur_id)) {
        ids <- c(ids, cur_id)
        seqs <- c(seqs, paste0(cur_seq, collapse = ""))
    }
    data.frame(id = ids, sequence = seqs, stringsAsFactors = FALSE)
}

seqs <- read_fasta(fastafile)
if (nrow(seqs) < 1) {
    stop("ASV FASTA has no sequences: ", fastafile)
}
if (any(!nzchar(seqs$id))) {
    stop("ASV FASTA has an empty sequence identifier")
}
if (anyDuplicated(seqs$id)) {
    stop("ASV FASTA has duplicate sequence identifiers: ",
         paste(unique(seqs$id[duplicated(seqs$id)]), collapse = ", "))
}
missing_full <- setdiff(tax_ids, seqs$id)
if (length(missing_full) > 0) {
    stop("taxonomy ASV_ID(s) absent from the full ASV FASTA: ",
         paste(missing_full, collapse = ", "))
}

tax_cols <- setdiff(colnames(tax), c("ASV_ID", "sequence"))
# Preserve the upstream outer-join row order: taxonomy rows first, then
# full-length ASVs that had no ITS-cut taxonomy prediction (empty ranks).
out_ids <- c(tax_ids, setdiff(seqs$id, tax_ids))
tax_match <- match(out_ids, tax_ids)
seq_match <- match(out_ids, seqs$id)
out <- data.frame(ASV_ID = out_ids, check.names = FALSE, stringsAsFactors = FALSE)
for (col in tax_cols) {
    vals <- tax[[col]][tax_match]
    vals[is.na(tax_match)] <- ""
    out[[col]] <- vals
}
out[["sequence"]] <- seqs$sequence[seq_match]
if (any(is.na(out[["sequence"]]) | !nzchar(out[["sequence"]]))) {
    stop("failed to map every ASV_ID to a non-empty full-length sequence")
}

outdir <- dirname(outfile)
if (!dir.exists(outdir) && nzchar(outdir)) {
    dir.create(outdir, recursive = TRUE)
}
write.table(out, file = outfile, sep = "\t", row.names = FALSE,
            col.names = TRUE, quote = FALSE, na = "")
if (!file.exists(outfile) || file.info(outfile)$size <= 0) {
    stop("failed to write mapped taxonomy table: ", outfile)
}
