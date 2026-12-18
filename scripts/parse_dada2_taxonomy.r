#!/usr/bin/env Rscript
# Verbatim from nf-core/ampliseq 2.18.0 bin/parse_dada2_taxonomy.r
# (used by the QIIME2_INTAX module), with porting changes:
#   - the output file can be given as an optional second argument
#     (default "tax.tsv"), because all oxo-flow rules share one workdir;
#   - synced with upstream 3.1.0's non-rank column filter and
#     character-typed read: ASV_ID, sequence, confidence/classifier/
#     database, SH, BOLD_bin and *_confidence/*_exact columns are not
#     taxonomy ranks and must not become bogus ranks in the QIIME2
#     taxonomy string.  An all-empty rank column stays empty instead of
#     being typed logical and rendered as the literal string "NA".

args = commandArgs(trailingOnly=TRUE)

if(length(args) != 1 && length(args) != 2){
    stop("Usage: parse_dada2_taxonomy.r <ASV_tax_species.tsv> [<out.tsv>]")
}

tax_file <- args[1]
OUT <- if (length(args) == 2) args[2] else "tax.tsv"

.script_dir <- local({
    f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else getwd()
})
source(file.path(.script_dir, "rank_columns.R"))

# read required files as character throughout
tax = read.table(tax_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE,
                 comment.char = '', quote = '', colClasses = "character",
                 na.strings = character(0))
if (!"ASV_ID" %in% colnames(tax)) {
    stop("taxonomy table is missing the ASV_ID column: ", tax_file)
}
r <- taxonomy_rank_columns(colnames(tax))
if (length(r) == 0) {
    stop("taxonomy table has no rank columns: ", tax_file)
}
tax$taxonomy <- do.call(paste, c(tax[r], sep = ';'))

#write
print (paste("write",OUT))
write.table(tax[,c('ASV_ID', 'taxonomy')], file = OUT, quote=FALSE, col.names=FALSE, row.names=FALSE, sep="\t")
