#!/usr/bin/env Rscript
# Transcription of nf-core/ampliseq 3.1.0 module DADA2_STATS (2.18.0
# baseline; multi-sample track table synced to the 3.1.0 #1057 key-merge fix)
# (modules/local/dada2_stats/main.nf). The port passes all input files
# as argv; the script picks the per-sample filter_stats files and the
# run-level rds files by suffix (upstream lists "./filter_and_trim_files"
# and reads rds by position).
#
# Scientific correctness: the "nonchim" column is the post-chimera read
# count and must come from the post-chimera ASV table (.ASVtable.rds,
# produced by dada2_rmchimera), not the pre-chimera sequence table
# (.seqtab.rds). Sample names containing dots are normalized consistently
# across the filter-stats table and the DADA2 sequence tables by stripping
# only known read-file suffixes (scripts/dada2_stats_helpers.R).
#
# Usage: Rscript dada2_track_stats.R <prefix> <stats_out>
#     <*.filter_stats.tsv...> <_1.dada.rds> <_2.dada.rds>
#     <*.mergers.rds> <*.ASVtable.rds>
suppressPackageStartupMessages(library(dada2))

.script_dir <- local({
    f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else getwd()
})
source(file.path(.script_dir, "dada2_stats_helpers.R"))

argv <- commandArgs(trailingOnly = TRUE)
if (length(argv) < 2) {
    stop("dada2_track_stats.R: expected <prefix> <stats_out> and input files")
}
prefix <- argv[1]
stats_out <- argv[2]
files <- argv[-(1:2)]

pick_one <- function(pattern, label) {
    hits <- grep(pattern, files, value = TRUE)
    if (length(hits) != 1) {
        stop("dada2_track_stats.R: expected exactly one ", label,
             " input matching '", pattern, "', found ", length(hits))
    }
    hits
}

# combine filter_and_trim files
filter_stats_files <- sort(grep("\\.filter_stats\\.tsv$", files, value = TRUE))
if (length(filter_stats_files) < 1) {
    stop("dada2_track_stats.R: no *.filter_stats.tsv inputs")
}
filter_and_trim <- NULL
for (data in filter_stats_files) {
    temp <- read.csv(data, header = TRUE, sep = "\t", check.names = FALSE,
                     stringsAsFactors = FALSE)
    if (is.null(filter_and_trim)) {
        filter_and_trim <- temp
    } else {
        filter_and_trim <- unique(rbind(filter_and_trim, temp))
    }
}
if (is.null(filter_and_trim) || nrow(filter_and_trim) < 1 ||
    !"ID" %in% colnames(filter_and_trim)) {
    stop("dada2_track_stats.R: filter_stats inputs have no rows or no ID column")
}
filter_keys <- normalize_sample_key(filter_and_trim$ID)
if (anyDuplicated(filter_keys)) {
    stop("dada2_track_stats.R: duplicate sample keys in filter_stats: ",
         paste(unique(filter_keys[duplicated(filter_keys)]), collapse = ", "))
}
rownames(filter_and_trim) <- filter_keys
filter_and_trim["ID"] <- NULL

# read data: nonchim MUST be the post-chimera ASV table
dadaFs <- readRDS(pick_one("_1\\.dada\\.rds$", "forward dada"))
dadaRs <- readRDS(pick_one("_2\\.dada\\.rds$", "reverse dada"))
mergers <- readRDS(pick_one("\\.mergers\\.rds$", "mergers"))
nochim <- readRDS(pick_one("\\.ASVtable\\.rds$", "post-chimera ASV table"))

# track reads through pipeline
getN <- function(x) sum(getUniques(x))
get_acc <- function(x) sum(x$abundance[x$accept])

extract_counts <- function(x, fun, samples, label) {
    if (is.data.frame(x)) {
        # single-sample DADA2 objects are plain data.frames in the fixture
        # and dada-class objects in real runs; both are handled by getN()
        vals <- as.numeric(fun(x))
        if (length(vals) != length(samples)) {
            stop("dada2_track_stats.R: ", label, " count length mismatch")
        }
        return(vals)
    }
    if (!is.list(x)) {
        vals <- as.numeric(fun(x))
        if (length(vals) != length(samples)) {
            stop("dada2_track_stats.R: ", label, " count length mismatch")
        }
        return(vals)
    }
    vals <- vapply(x, function(el) as.numeric(fun(el)), numeric(1))
    keys <- names(x)
    if (!is.null(keys) && length(keys) == length(vals)) {
        keys <- normalize_sample_key(keys)
        if (anyDuplicated(keys)) {
            stop("dada2_track_stats.R: duplicate sample keys in ", label, ": ",
                 paste(unique(keys[duplicated(keys)]), collapse = ", "))
        }
        if (length(keys) != length(samples) || !setequal(keys, samples)) {
            stop("dada2_track_stats.R: sample keys in ", label,
                 " do not match the post-chimera ASV table")
        }
        names(vals) <- keys
        vals <- vals[samples]
    } else if (length(vals) != length(samples)) {
        stop("dada2_track_stats.R: ", label, " has ", length(vals),
             " samples, expected ", length(samples))
    }
    as.numeric(unname(vals))
}

sample_keys <- normalize_sample_key(rownames(nochim))
if (length(sample_keys) != nrow(nochim) || anyDuplicated(sample_keys)) {
    stop("dada2_track_stats.R: post-chimera ASV table has missing or duplicate sample names")
}
if (length(filter_keys) != length(sample_keys) || !setequal(filter_keys, sample_keys)) {
    stop("dada2_track_stats.R: sample keys in filter_stats (",
         paste(filter_keys, collapse = ", "),
         ") do not match the post-chimera ASV table (",
         paste(sample_keys, collapse = ", "), ")")
}

nonchim <- as.numeric(unname(rowSums(nochim)))
if (length(nonchim) != length(sample_keys)) {
    stop("dada2_track_stats.R: nonchim counts do not match sample keys")
}

if (length(sample_keys) == 1L) {
    track <- cbind(
        filter_and_trim[1, , drop = FALSE],
        denoisedF = as.numeric(getN(dadaFs)),
        denoisedR = as.numeric(getN(dadaRs)),
        denoisedPairs = as.numeric(getN(mergers)),
        merged = as.numeric(get_acc(mergers)),
        nonchim = nonchim
    )
    rownames(track) <- sample_keys
} else {
    # Merge on the normalized sample key; a positional cbind mislabels
    # counts when one sample name is a prefix of another, and the old
    # dot-truncating key broke dotted names such as "sample.one".
    track <- data.frame(sample_key = filter_keys, filter_and_trim,
                        check.names = FALSE, stringsAsFactors = FALSE)
    track <- merge(track, data.frame(
        sample_key = sample_keys,
        denoisedF = extract_counts(dadaFs, getN, sample_keys, "dadaFs"),
        denoisedR = extract_counts(dadaRs, getN, sample_keys, "dadaRs"),
        denoisedPairs = extract_counts(mergers, getN, sample_keys, "mergers"),
        merged = extract_counts(mergers, get_acc, sample_keys, "mergers"),
        nonchim = nonchim,
        stringsAsFactors = FALSE
    ), by = "sample_key", all = FALSE, sort = FALSE)
    if (nrow(track) != length(sample_keys)) {
        stop("dada2_track_stats.R: merge lost samples")
    }
    # keep the deterministic filter_and_trim row order
    track <- track[order(match(track$sample_key, filter_keys)), ]
    rownames(track) <- track$sample_key
    track$sample_key <- NULL
}
if (ncol(track) != 7L) {
    stop("dada2_track_stats.R: expected 7 tracking columns, got ", ncol(track))
}
colnames(track) <- c("DADA2_input", "filtered", "denoisedF", "denoisedR",
                     "denoisedPairs", "merged", "nonchim")
# The sample labels must follow track's row order (filter_and_trim order,
# which differs from the ASV-table order when the two inputs sort
# differently, e.g. config order S10/S1 vs sorted filter files S1/S10).
if (is.null(rownames(track)) || length(rownames(track)) != nrow(track)) {
    stop("dada2_track_stats.R: missing sample labels for track rows")
}
track <- cbind(sample = rownames(track), track)
write.table(track, file = stats_out, sep = "\t", row.names = FALSE,
            quote = FALSE, na = "")
