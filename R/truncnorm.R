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
