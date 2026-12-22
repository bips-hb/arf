#' @keywords internal
#' @noRd

# Numeric arguments recycled to a common length n, for the C routines in
# src/truncnorm.c. rep_len() copies even at full length, which hot paths would
# pay, so arguments already of length n pass through.
arf_recycle <- function(n, ...) {
  lapply(list(...), function(x) if (length(x) == n && is.double(x)) x else rep_len(as.double(x), n))
}

# log(P(a <= X <= b)) for X ~ N(mu, sigma^2), from whichever tail probabilities
# are small (lower tail when b <= mu, else upper), so it stays representable far
# out where pnorm() itself rounds to 0 or 1.
arf_log_truncnorm_const <- function(a, b, mu, sigma) {
  n <- max(length(a), length(b), length(mu), length(sigma))
  do.call(.Call, c(list(C_arf_log_truncnorm_const), arf_recycle(n, a, b, mu, sigma)))
}

# Truncated normal log density on the closed support [a, b]. The normalizer
# depends only on the leaf, so hot paths can compute it once per leaf and pass
# it as `lognorm`.
arf_log_dtruncnorm <- function(x, a, b, mu, sigma, lognorm = NULL) {
  n <- max(length(x), length(a), length(b), length(mu), length(sigma))
  args <- arf_recycle(n, x, a, b, mu, sigma)
  if (!is.null(lognorm)) {
    lognorm <- arf_recycle(n, lognorm)[[1]]
  }
  .Call(C_arf_log_dtruncnorm, args[[1]], args[[2]], args[[3]], args[[4]], args[[5]], lognorm)
}

# Mean of the truncated normal, mu + sigma * (phi(alpha) - phi(beta)) / Z with
# Z from the log normalizer, so far-tail intervals keep their location.
arf_etruncnorm <- function(a, b, mu, sigma) {
  lz <- arf_log_truncnorm_const(a, b, mu, sigma)
  da <- stats::dnorm((a - mu) / sigma, log = TRUE) - lz
  db <- stats::dnorm((b - mu) / sigma, log = TRUE) - lz
  out <- mu + sigma * (exp(da) - exp(db))
  # Rounding can push a very narrow far-tail interval's mean past its bounds
  pmin(pmax(out, a), b)
}

# Location and scale for which the normal truncated to [a, b] has mean `mean` and
# sd `sd`, as list(mu, sigma). Where [a, b] is too short for that sd, only the
# mean is matched, by a nearly exponential density; see src/truncnorm.c.
arf_match_truncnorm <- function(a, b, mean, sd) {
  args <- arf_recycle(length(a), a, b, mean, sd)
  .Call(C_arf_match_truncnorm, args[[1]], args[[2]], args[[3]], args[[4]])
}

# Truncated normal draws, one per element; see src/truncnorm.c
arf_rtruncnorm <- function(n, a, b, mu, sigma) {
  args <- arf_recycle(n, a, b, mu, sigma)
  .Call(C_arf_rtruncnorm, args[[1]], args[[2]], args[[3]], args[[4]])
}
