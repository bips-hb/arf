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

# Inverse-CDF sampler on the log scale. Like the normalizer, it inverts the
# small tail (lower when b <= mu, else upper), so draws stay inside [a, b] where
# pnorm() saturates; qnorm(log.p = TRUE) stays accurate far beyond that.
arf_rtruncnorm <- function(n, a, b, mu, sigma) {
  a <- rep_len(a, n)
  b <- rep_len(b, n)
  mu <- rep_len(mu, n)
  sigma <- rep_len(sigma, n)
  u <- stats::runif(n)
  out <- numeric(n)
  left <- b <= mu
  if (any(left)) {
    i <- which(left)
    lb <- stats::pnorm(b[i], mu[i], sigma[i], log.p = TRUE)
    la <- stats::pnorm(a[i], mu[i], sigma[i], log.p = TRUE)
    lp <- lb + log1p((1 - u[i]) * expm1(la - lb))
    out[i] <- stats::qnorm(lp, mu[i], sigma[i], log.p = TRUE)
  }
  if (!all(left)) {
    i <- which(!left)
    la <- stats::pnorm(a[i], mu[i], sigma[i], lower.tail = FALSE, log.p = TRUE)
    lb <- stats::pnorm(b[i], mu[i], sigma[i], lower.tail = FALSE, log.p = TRUE)
    lp <- la + log1p(u[i] * expm1(lb - la))
    out[i] <- stats::qnorm(lp, mu[i], sigma[i], lower.tail = FALSE, log.p = TRUE)
  }
  pmin(pmax(out, a), b)
}
