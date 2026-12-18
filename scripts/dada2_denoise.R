#!/usr/bin/env Rscript
# Transcription of nf-core/ampliseq 3.1.0 module DADA2_DENOISING
# (modules/local/dada2_denoising/main.nf) with conf/modules.config
# DADA2_DENOISING ext.args / ext.args2 defaults.
# The port wires mergepairs_strategy (merge | concatenate | consensus,
# the last implemented exactly as upstream: merge + justConcatenate,
# reconciled at the mergepairs_consensus_percentile_cutoff overlap
# quantile), sample_inference -> pool, and seed -> set.seed() before
# denoising.  Input FASTQ paths are passed explicitly from the rule's
# declared current-sample inputs (no directory glob), so stale files in
# intermediates/dada2 cannot enter the ASV table.
#
# Usage: Rscript dada2_denoise.R <prefix> <rds_out_dir> <log_out_dir>
#     <args_out_dir> <errF.rds> <errR.rds> <seed> <quality_type>
#     <threads> <mergepairs_strategy> <sample_inference>
#     <consensus_match> <consensus_mismatch> <consensus_gap>
#     <consensus_minoverlap> <consensus_maxmismatch>
#     <consensus_percentile_cutoff> <declared input paths...>
suppressPackageStartupMessages(library(dada2))

.script_dir <- local({
    f <- grep("^--file=", commandArgs(FALSE), value = TRUE)
    if (length(f)) dirname(normalizePath(sub("^--file=", "", f[1]))) else getwd()
})
source(file.path(.script_dir, "filtered_pairs.R"))
source(file.path(.script_dir, "consensus_merge.R"))

argv <- commandArgs(trailingOnly = TRUE)
if (length(argv) < 17) {
    stop("dada2_denoise.R: expected at least 17 arguments, got ", length(argv))
}
prefix <- argv[1]
rds_out_dir <- argv[2]
log_out_dir <- argv[3]
args_out_dir <- argv[4]
errF_path <- argv[5]
errR_path <- argv[6]
seed <- suppressWarnings(as.integer(argv[7]))
if (length(seed) != 1L || is.na(seed)) stop("invalid seed: ", argv[7])
quality_type <- argv[8]
threads <- suppressWarnings(as.integer(argv[9]))
if (length(threads) != 1L || is.na(threads) || threads < 1L) stop("invalid threads: ", argv[9])
mergepairs_strategy <- validate_mergepairs_strategy(argv[10])
sample_inference <- argv[11]
consensus_match <- suppressWarnings(as.integer(argv[12]))
consensus_mismatch <- suppressWarnings(as.integer(argv[13]))
consensus_gap <- suppressWarnings(as.integer(argv[14]))
consensus_minoverlap <- suppressWarnings(as.integer(argv[15]))
consensus_maxmismatch <- suppressWarnings(as.integer(argv[16]))
consensus_quantile <- suppressWarnings(as.numeric(argv[17]))
if (any(is.na(c(consensus_match, consensus_mismatch, consensus_gap,
                consensus_minoverlap, consensus_maxmismatch, consensus_quantile)))) {
    stop("invalid mergepairs_consensus_* parameter value")
}
files <- argv[-(1:17)]

errF <- readRDS(errF_path)
errR <- readRDS(errR_path)

pairs <- select_filtered_pairs(files)
filtFs <- pairs$filtFs
filtRs <- pairs$filtRs

pool_arg <- if (sample_inference == "pseudo") "pseudo" else if (sample_inference == "pooled") TRUE else FALSE
pool_str <- if (sample_inference == "pseudo") "\"pseudo\"" else if (sample_inference == "pooled") "TRUE" else "FALSE"

args_str <- paste0("selfConsist = FALSE, priors = character(0), DETECT_SINGLETONS = FALSE, GAPLESS = TRUE, GAP_PENALTY = -8, GREEDY = TRUE, KDIST_CUTOFF = 0.42, MATCH = 5, MAX_CLUST = 0, MAX_CONSIST = 10, MIN_ABUNDANCE = 1, MIN_FOLD = 1, MIN_HAMMING = 1, MISMATCH = -4, OMEGA_A = 1e-40, OMEGA_C = 1e-40, OMEGA_P = 1e-4, PSEUDO_ABUNDANCE = Inf, PSEUDO_PREVALENCE = 2, SSE = 2, USE_KMERS = TRUE, USE_QUALS = TRUE, VECTORIZED_ALIGNMENT = TRUE,BAND_SIZE = 16, HOMOPOLYMER_GAP_PENALTY = NULL,pool = ", pool_str)

# Initialize the R RNG so seeded runs are reproducible across the
# denoising/merge steps (matching upstream DADA2_ADDSPECIES/TAXONOMY).
set.seed(seed)

# denoising
sink(file = file.path(log_out_dir, paste0(prefix, ".dada.log")))
if (quality_type == "Auto") {
    # Avoid using memory-inefficient derepFastq() if not necessary
    dadaFs <- dada(filtFs, err = errF, selfConsist = FALSE, priors = character(0), DETECT_SINGLETONS = FALSE, GAPLESS = TRUE, GAP_PENALTY = -8, GREEDY = TRUE, KDIST_CUTOFF = 0.42, MATCH = 5, MAX_CLUST = 0, MAX_CONSIST = 10, MIN_ABUNDANCE = 1, MIN_FOLD = 1, MIN_HAMMING = 1, MISMATCH = -4, OMEGA_A = 1e-40, OMEGA_C = 1e-40, OMEGA_P = 1e-4, PSEUDO_ABUNDANCE = Inf, PSEUDO_PREVALENCE = 2, SSE = 2, USE_KMERS = TRUE, USE_QUALS = TRUE, VECTORIZED_ALIGNMENT = TRUE, BAND_SIZE = 16, HOMOPOLYMER_GAP_PENALTY = NULL, pool = pool_arg, multithread = threads)
    dadaRs <- dada(filtRs, err = errR, selfConsist = FALSE, priors = character(0), DETECT_SINGLETONS = FALSE, GAPLESS = TRUE, GAP_PENALTY = -8, GREEDY = TRUE, KDIST_CUTOFF = 0.42, MATCH = 5, MAX_CLUST = 0, MAX_CONSIST = 10, MIN_ABUNDANCE = 1, MIN_FOLD = 1, MIN_HAMMING = 1, MISMATCH = -4, OMEGA_A = 1e-40, OMEGA_C = 1e-40, OMEGA_P = 1e-4, PSEUDO_ABUNDANCE = Inf, PSEUDO_PREVALENCE = 2, SSE = 2, USE_KMERS = TRUE, USE_QUALS = TRUE, VECTORIZED_ALIGNMENT = TRUE, BAND_SIZE = 16, HOMOPOLYMER_GAP_PENALTY = NULL, pool = pool_arg, multithread = threads)
} else {
    derepFs <- derepFastq(filtFs, qualityType = quality_type)
    dadaFs <- dada(derepFs, err = errF, selfConsist = FALSE, priors = character(0), DETECT_SINGLETONS = FALSE, GAPLESS = TRUE, GAP_PENALTY = -8, GREEDY = TRUE, KDIST_CUTOFF = 0.42, MATCH = 5, MAX_CLUST = 0, MAX_CONSIST = 10, MIN_ABUNDANCE = 1, MIN_FOLD = 1, MIN_HAMMING = 1, MISMATCH = -4, OMEGA_A = 1e-40, OMEGA_C = 1e-40, OMEGA_P = 1e-4, PSEUDO_ABUNDANCE = Inf, PSEUDO_PREVALENCE = 2, SSE = 2, USE_KMERS = TRUE, USE_QUALS = TRUE, VECTORIZED_ALIGNMENT = TRUE, BAND_SIZE = 16, HOMOPOLYMER_GAP_PENALTY = NULL, pool = pool_arg, multithread = threads)
    derepRs <- derepFastq(filtRs, qualityType = quality_type)
    dadaRs <- dada(derepRs, err = errR, selfConsist = FALSE, priors = character(0), DETECT_SINGLETONS = FALSE, GAPLESS = TRUE, GAP_PENALTY = -8, GREEDY = TRUE, KDIST_CUTOFF = 0.42, MATCH = 5, MAX_CLUST = 0, MAX_CONSIST = 10, MIN_ABUNDANCE = 1, MIN_FOLD = 1, MIN_HAMMING = 1, MISMATCH = -4, OMEGA_A = 1e-40, OMEGA_C = 1e-40, OMEGA_P = 1e-4, PSEUDO_ABUNDANCE = Inf, PSEUDO_PREVALENCE = 2, SSE = 2, USE_KMERS = TRUE, USE_QUALS = TRUE, VECTORIZED_ALIGNMENT = TRUE, BAND_SIZE = 16, HOMOPOLYMER_GAP_PENALTY = NULL, pool = pool_arg, multithread = threads)
}
saveRDS(dadaFs, file.path(rds_out_dir, paste0(prefix, "_1.dada.rds")))
saveRDS(dadaRs, file.path(rds_out_dir, paste0(prefix, "_2.dada.rds")))
sink(file = NULL)

if (mergepairs_strategy == "consensus") {
    args2_str <- paste0(
        "homo_gap = NULL, endsfree = TRUE, vec = FALSE, propagateCol = character(0), trimOverhang = FALSE, returnRejects = TRUE,match = ", consensus_match,
        ", mismatch = ", consensus_mismatch,
        ", minOverlap = ", consensus_minoverlap,
        ", maxMismatch = ", consensus_maxmismatch,
        ", gap = ", consensus_gap
    )
    mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs,
        homo_gap = NULL, endsfree = TRUE, vec = FALSE, propagateCol = character(0),
        trimOverhang = FALSE, returnRejects = TRUE,
        match = consensus_match, mismatch = consensus_mismatch, gap = consensus_gap,
        minOverlap = consensus_minoverlap, maxMismatch = consensus_maxmismatch,
        justConcatenate = FALSE, verbose = TRUE)
    concats <- mergePairs(dadaFs, filtFs, dadaRs, filtRs,
        homo_gap = NULL, endsfree = TRUE, vec = FALSE, propagateCol = character(0),
        trimOverhang = FALSE, returnRejects = TRUE,
        match = consensus_match, mismatch = consensus_mismatch, gap = consensus_gap,
        minOverlap = consensus_minoverlap, maxMismatch = consensus_maxmismatch,
        justConcatenate = TRUE, verbose = TRUE)
    mergers <- reconcile_consensus_mergers(mergers, concats, consensus_quantile)
} else {
    just_concat <- (mergepairs_strategy == "concatenate")
    args2_str <- paste0("homo_gap = NULL, endsfree = TRUE, vec = FALSE, propagateCol = character(0), trimOverhang = FALSE, returnRejects = TRUE,justConcatenate = ", if (just_concat) "TRUE" else "FALSE", ", match = 1, mismatch = -64, gap = -64, minOverlap = 12, maxMismatch = 0")
    mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, homo_gap = NULL, endsfree = TRUE, vec = FALSE, propagateCol = character(0), trimOverhang = FALSE, returnRejects = TRUE, justConcatenate = just_concat, match = 1, mismatch = -64, gap = -64, minOverlap = 12, maxMismatch = 0, verbose = TRUE)
}

saveRDS(mergers, file.path(rds_out_dir, paste0(prefix, ".mergers.rds")))

# make table
seqtab <- makeSequenceTable(mergers)
saveRDS(seqtab, file.path(rds_out_dir, paste0(prefix, ".seqtab.rds")))

write.table(paste0('dada\t', args_str), file = file.path(args_out_dir, "dada.args.txt"), row.names = FALSE, col.names = FALSE, quote = FALSE, na = '')
write.table(paste0('mergePairs\t', args2_str), file = file.path(args_out_dir, "mergePairs.args.txt"), row.names = FALSE, col.names = FALSE, quote = FALSE, na = '')
