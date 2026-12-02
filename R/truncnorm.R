#' @keywords internal
#' @noRd

# log(1 - exp(-x)) for x >= 0, switching at log(2) to keep both ends accurate
# (Maechler 2012, "Accurately computing log(1 - exp(-|a|))").
arf_log1mexp <- function(x) {
  near <- x <= log(2)
  x[near] <- log(-expm1(-x[near]))
  x[!near] <- log1p(-exp(-x[!near]))
  x
}

# log(P(a <= X <= b)) for X ~ N(mu, sigma^2). The difference is taken between
# whichever tail probabilities are small (lower tail when b <= mu, else upper),
# so it stays representable far out where pnorm() itself rounds to 0 or 1.
arf_log_truncnorm_const <- function(a, b, mu, sigma) {
  n <- max(length(a), length(b), length(mu), length(sigma))
  a <- rep_len(a, n)
  b <- rep_len(b, n)
  mu <- rep_len(mu, n)
  sigma <- rep_len(sigma, n)
  # Subsets rather than fifelse(), which would evaluate all four pnorm() calls
  left <- b <= mu
  hi <- lo <- numeric(n)
  hi[left] <- stats::pnorm(b[left], mu[left], sigma[left], log.p = TRUE)
  lo[left] <- stats::pnorm(a[left], mu[left], sigma[left], log.p = TRUE)
  r <- !left
  hi[r] <- stats::pnorm(a[r], mu[r], sigma[r], lower.tail = FALSE, log.p = TRUE)
  lo[r] <- stats::pnorm(b[r], mu[r], sigma[r], lower.tail = FALSE, log.p = TRUE)
  hi + arf_log1mexp(hi - lo)
}

# Truncated normal log density on the closed support [a, b]. The normalizer
# depends only on the leaf, so hot paths compute it once per leaf and pass it.
arf_log_dtruncnorm <- function(x, a, b, mu, sigma, lognorm = arf_log_truncnorm_const(a, b, mu, sigma)) {
  out <- stats::dnorm(x, mu, sigma, log = TRUE) - lognorm
  out[x < a | x > b] <- -Inf
  out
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

# Per-leaf part of arf_rtruncnorm(): which tail to invert (lower when b <= mu,
# else upper, as in the normalizer), its log probability at the near bound, and
# expm1(far - near). Callers that draw many times per leaf compute this once.
arf_truncnorm_tails <- function(a, b, mu, sigma) {
  n <- max(length(a), length(b), length(mu), length(sigma))
  a <- rep_len(a, n)
  b <- rep_len(b, n)
  mu <- rep_len(mu, n)
  sigma <- rep_len(sigma, n)
  left <- b <= mu
  near <- far <- numeric(n)
  near[left] <- stats::pnorm(b[left], mu[left], sigma[left], log.p = TRUE)
  far[left] <- stats::pnorm(a[left], mu[left], sigma[left], log.p = TRUE)
  r <- !left
  near[r] <- stats::pnorm(a[r], mu[r], sigma[r], lower.tail = FALSE, log.p = TRUE)
  far[r] <- stats::pnorm(b[r], mu[r], sigma[r], lower.tail = FALSE, log.p = TRUE)
  list(left = left, near = near, d = expm1(far - near))
}

# Inverse-CDF sampler on the log scale: the tail probability at the draw is
# near + log1p(u * d), so draws stay inside [a, b] where pnorm() saturates, and
# qnorm(log.p = TRUE) stays accurate far beyond that.
arf_rtruncnorm <- function(n, a, b, mu, sigma, tails = arf_truncnorm_tails(a, b, mu, sigma)) {
  a <- rep_len(a, n)
  b <- rep_len(b, n)
  mu <- rep_len(mu, n)
  sigma <- rep_len(sigma, n)
  left <- rep_len(tails$left, n)
  lp <- rep_len(tails$near, n) + log1p(stats::runif(n) * rep_len(tails$d, n))
  out <- numeric(n)
  out[left] <- stats::qnorm(lp[left], mu[left], sigma[left], log.p = TRUE)
  r <- !left
  out[r] <- stats::qnorm(lp[r], mu[r], sigma[r], lower.tail = FALSE, log.p = TRUE)
  pmin(pmax(out, a), b)
}
