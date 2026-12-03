# Percentile intervals use the successful bootstrap estimates without resampling.
bootstrapTable <- function(tab, draws, level) {
  checkConfidenceLevel(level)
  if (!is.matrix(draws) || !is.numeric(draws) || nrow(draws) < 2L ||
      ncol(draws) != nrow(tab) || any(!is.finite(draws))) {
    stop("Saved bootstrap estimates are unavailable or invalid; recompute bootstrap inference.")
  }
  se <- apply(draws, 2L, stats::sd)
  wald <- waldTable(tab[, 1L], se)
  probs <- c((1-level)/2, (1+level)/2)
  intervals <- t(apply(draws, 2L, stats::quantile, probs = probs, names = FALSE))
  colnames(intervals) <- paste0(format(100*probs, trim = TRUE), " %")
  out <- cbind(wald[, 1L, drop = FALSE], `Boot Mean` = colMeans(draws),
                `Boot SE` = se, wald[, 3:4, drop = FALSE], intervals)
  rownames(out) <- rownames(tab)
  out
}
