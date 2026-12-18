# Select paired DADA2 filtered FASTQ inputs from an explicit file list.
#
# The denoising rule passes only its declared current-sample inputs (no
# directory glob), so files left over from earlier runs or removed samples
# cannot be picked up.  This helper keeps the selection/validation logic
# testable without loading the dada2 package.
select_filtered_pairs <- function(files, require_exists = TRUE) {
  filtFs <- sort(grep("_1\\.filt\\.fastq\\.gz$", files, value = TRUE))
  if (length(filtFs) == 0L) {
    stop("no *_1.filt.fastq.gz inputs provided")
  }
  if (anyDuplicated(filtFs)) {
    stop("duplicate *_1.filt.fastq.gz inputs: ",
         paste(unique(filtFs[duplicated(filtFs)]), collapse = ", "))
  }
  filtRs <- sub("_1\\.filt\\.fastq\\.gz$", "_2.filt.fastq.gz", filtFs)
  if (require_exists) {
    present <- file.exists(c(filtFs, filtRs))
    if (!all(present)) {
      missing <- c(filtFs, filtRs)[!present]
      stop("filtered FASTQ input(s) not found: ", paste(missing, collapse = ", "))
    }
  }
  list(filtFs = filtFs, filtRs = filtRs)
}
