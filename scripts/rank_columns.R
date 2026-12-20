# Shared taxonomy column classification.
#
# A taxonomy table's rank columns are only the true taxonomic ranks; the
# identifier, sequence, confidence scores and provenance fields are not
# ranks.  Upstream ampliseq 3.1.0's parse_dada2_taxonomy.r filters these
# non-rank columns (matched by exact name and by the _confidence/_exact
# suffix patterns); the phyloseq / TreeSummarizedExperiment readers need
# the same exclusion so they do not treat them as bogus ranks.
non_rank_columns <- function(cols) {
  cols %in% c(
    "ASV_ID", "sequence", "confidence", "classifier", "database",
    "SH", "BOLD_bin"
  ) | grepl("_confidence$|_exact$", cols)
}

taxonomy_rank_columns <- function(cols) {
  cols[!non_rank_columns(cols)]
}

# TSE keeps the sequence column (it moves it into the referenceSeq slot),
# so allow callers to preserve it while still dropping every other
# non-rank column.
drop_non_rank_columns <- function(df, keep_sequence = FALSE) {
  mask <- non_rank_columns(colnames(df))
  if (keep_sequence) {
    mask <- mask & colnames(df) != "sequence"
  }
  df[, !mask, drop = FALSE]
}

# A tree path is usable only when it exists as a non-empty regular file:
# passing a 0-byte file (historically created with `cp /dev/null`) makes
# phyloseq::read_tree / ape::read.tree fail on empty input, while a
# non-existent path is treated as "no tree staged" by the callers.
usable_tree_file <- function(path) {
  !is.null(path) && length(path) == 1L && !is.na(path) &&
    nzchar(path) && file.exists(path) && !dir.exists(path) &&
    isTRUE(file.info(path)$size > 0)
}
