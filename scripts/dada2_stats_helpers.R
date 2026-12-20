# Sample-key normalization shared by the DADA2 read-tracking helpers.
#
# Sample names may contain dots (e.g. "sample.one") and the DADA2_STATS
# inputs use different file-name suffixes depending on which upstream
# stage produced them:
#   - filter_stats ID: "{sample}.trimmed_1.trim.fastq.gz" (cutadapt) or
#     "{sample}_1.fastq.gz" (no cutadapt / upstream staging)
#   - DADA2 objects / sequence tables: "{sample}_1.filt.fastq.gz" or
#     "{sample}_2.filt.fastq.gz" (and single-end "{sample}.filt.fastq.gz")
# Truncating at the first dot (the historical upstream regex) turned
# "sample.one" into "sample", so the filter table and ASV table keys no
# longer matched and counts were merged onto the wrong row or left NA.
# Strip only known read-file suffixes, repeatedly, preserving dots in the
# sample identifier.
normalize_sample_key <- function(x) {
  x <- basename(as.character(x))
  patterns <- c(
    "\\.(?:basic|trimmed)_[12](?:\\.trim)?\\.fastq\\.gz$",
    "_[12]\\.filt\\.fastq\\.gz$",
    "\\.filt\\.fastq\\.gz$",
    "_[12]\\.fastq\\.gz$"
  )
  repeat {
    before <- x
    for (pattern in patterns) {
      x <- sub(pattern, "", x, perl = TRUE)
    }
    if (identical(x, before)) break
  }
  x
}
