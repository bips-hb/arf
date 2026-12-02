#' @keywords internal
#' @noRd

# log(1 - exp(-x)) for x >= 0, switching at log(2) to keep both ends accurate
# (Maechler 2012, "Accurately computing log(1 - exp(-|a|))").
arf_log1mexp <- function(x) {
  fifelse(x <= log(2), log(-expm1(-x)), log1p(-exp(-x)))
}

# log(P(a <= X <= b)) for X ~ N(mu, sigma^2). The difference is taken between
# whichever tail probabilities are small (lower tail when b <= mu, else upper),
# so it stays representable far out where pnorm() itself rounds to 0 or 1.
arf_log_truncnorm_const <- function(a, b, mu, sigma) {
  left <- b <= mu
  hi <- fifelse(
    left,
    stats::pnorm(b, mu, sigma, log.p = TRUE),
    stats::pnorm(a, mu, sigma, lower.tail = FALSE, log.p = TRUE)
  )
  lo <- fifelse(
    left,
    stats::pnorm(a, mu, sigma, log.p = TRUE),
    stats::pnorm(b, mu, sigma, lower.tail = FALSE, log.p = TRUE)
  )
  hi + arf_log1mexp(hi - lo)
}

# Truncated normal log density on the closed support [a, b]. The normalizer
# depends only on the leaf, so hot paths compute it once per leaf and pass it.
arf_log_dtruncnorm <- function(x, a, b, mu, sigma, lognorm = arf_log_truncnorm_const(a, b, mu, sigma)) {
  out <- stats::dnorm(x, mu, sigma, log = TRUE) - lognorm
  out[x < a | x > b] <- -Inf
  out
}
