# Validation and mergePairs reconciliation for DADA2 denoising.
#
# Ported from nf-core/ampliseq 3.1.0 DADA2_DENOISING's "consensus"
# mergepairs_strategy: mergePairs is run twice (normal merge and
# justConcatenate); pairs that failed to merge and whose total overlap is
# shorter than the low quantile of accepted overlaps are replaced by their
# concatenated version, then unaccepted rows are dropped.  Kept in a
# base-R helper so tests can exercise the decision logic without dada2.

validate_mergepairs_strategy <- function(strategy) {
  if (!strategy %in% c("merge", "concatenate", "consensus")) {
    stop("unsupported mergepairs_strategy '", strategy,
         "' (expected merge, concatenate or consensus)")
  }
  strategy
}

reconcile_consensus_mergers <- function(mergers, concats, quantile_cutoff = 0.001) {
  if (!is.numeric(quantile_cutoff) || length(quantile_cutoff) != 1L ||
      is.na(quantile_cutoff) || quantile_cutoff < 0 || quantile_cutoff > 1) {
    stop("mergepairs consensus percentile cutoff must be between 0 and 1")
  }
  if (is.data.frame(mergers)) {
    mergers <- list(sample = mergers)
  }
  if (is.data.frame(concats)) {
    concats <- list(sample = concats)
  }
  if (!is.list(mergers) || !is.list(concats) || length(mergers) != length(concats)) {
    stop("mergePairs results for merged and concatenated pairs do not match")
  }

  min_overlap_obs <- lapply(mergers, function(X) {
    accepted <- X[["accept"]]
    if (sum(accepted) > 0) {
      overlap <- X[["nmatch"]][accepted] + X[["nmismatch"]][accepted]
      rep(overlap, X[["abundance"]][accepted])
    } else {
      NA
    }
  })
  min_overlap_obs <- Reduce(c, min_overlap_obs)
  min_overlap_obs <- min_overlap_obs[!is.na(min_overlap_obs)]
  if (length(min_overlap_obs) == 0L) {
    stop("consensus merge found no accepted read pairs to define the overlap threshold")
  }
  min_overlap_obs <- stats::quantile(min_overlap_obs, quantile_cutoff, names = FALSE)

  for (x in names(mergers)) {
    to_concat <- !mergers[[x]][["accept"]] &
      (mergers[[x]][["nmismatch"]] + mergers[[x]][["nmatch"]]) < min_overlap_obs
    if (sum(to_concat) > 0) {
      mergers[[x]][to_concat, ] <- concats[[x]][to_concat, ]
      mergers[[x]] <- mergers[[x]][mergers[[x]][["accept"]], , drop = FALSE]
    }
  }
  if (length(mergers) == 1L) {
    mergers <- mergers[[1]]
  }
  mergers
}
