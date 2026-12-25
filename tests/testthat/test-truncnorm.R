# Reference normalizer by quadrature, scaled by the density at the bound
# nearest the mean so tail intervals do not underflow inside integrate().
log_const_ref <- function(a, b, mu, sigma) {
  peak <- stats::dnorm(min(max(mu, a), b), mu, sigma, log = TRUE)
  f <- function(y) exp(stats::dnorm(y, mu, sigma, log = TRUE) - peak)
  peak + log(stats::integrate(f, a, b, rel.tol = 1e-12)$value)
}

test_that("log normalizer is accurate for very narrow and very wide intervals", {
  # Narrow: the tail difference cancels, P ~ w * dnorm(midpoint)
  for (w in c(1e-12, 1e-8, 1e-4)) {
    w1 <- (1 + w) - 1 # the width the doubles actually span
    expect_equal(arf_log_truncnorm_const(1, 1 + w, 0, 1), log(stats::dnorm(1 + w1 / 2) * w1), tolerance = 1e-9)
    expect_equal(arf_log_truncnorm_const(30, 30 + w, 0, 1), log_const_ref(30, 30 + w, 0, 1), tolerance = 1e-9)
  }
  # Just past the midpoint rule's range, the tail difference takes over
  expect_equal(arf_log_truncnorm_const(1, 1.002, 0, 1), log_const_ref(1, 1.002, 0, 1), tolerance = 1e-9)
  # Wide: P = 1 - (tiny tails), where log(-expm1()) would round to 0 badly
  expect_equal(arf_log_truncnorm_const(-40, 10, 0, 1), stats::pnorm(10, log.p = TRUE), tolerance = 1e-14)
})

test_that("log normalizer matches truncnorm in the bulk", {
  # Bulk: mean inside the interval and sigma on its scale, as forde estimates them
  set.seed(3)
  a <- stats::rnorm(50)
  b <- a + stats::rexp(50)
  mu <- stats::runif(50, a, b)
  sigma <- (b - a) * stats::runif(50, 0.2, 2)
  expected <- log(stats::pnorm(b, mu, sigma) - stats::pnorm(a, mu, sigma))
  expect_equal(arf_log_truncnorm_const(a, b, mu, sigma), expected, tolerance = 1e-12)
})

test_that("log normalizer stays finite and accurate in both tails", {
  # Upper-tail-only differences return Inf for the left-tail interval
  cases <- list(c(20, 22), c(-22, -20), c(38, 39), c(-39, -38), c(8, 8.5))
  for (ab in cases) {
    got <- arf_log_truncnorm_const(ab[1], ab[2], 0, 1)
    expect_equal(got, log_const_ref(ab[1], ab[2], 0, 1), tolerance = 1e-9)
  }
  # Scale and location pass through rather than being standardized by hand
  expect_equal(
    arf_log_truncnorm_const(20 * 3 + 5, 22 * 3 + 5, 5, 3),
    arf_log_truncnorm_const(20, 22, 0, 1)
  )
})

test_that("log normalizer handles infinite bounds", {
  expect_equal(arf_log_truncnorm_const(-Inf, Inf, 1, 2), 0)
  expect_equal(arf_log_truncnorm_const(-Inf, 1, 1, 2), log(0.5))
  expect_equal(arf_log_truncnorm_const(1, Inf, 1, 2), log(0.5))
  expect_equal(arf_log_truncnorm_const(30, Inf, 0, 1), stats::pnorm(30, lower.tail = FALSE, log.p = TRUE))
})

test_that("log density matches truncnorm in the bulk, -Inf outside the support", {
  skip_if_not_installed("truncnorm")
  set.seed(4)
  a <- stats::rnorm(50)
  b <- a + stats::rexp(50)
  mu <- stats::runif(50, a, b)
  sigma <- (b - a) * stats::runif(50, 0.2, 2)
  x <- stats::runif(50, a, b)
  expect_equal(
    arf_log_dtruncnorm(x, a, b, mu, sigma),
    log(truncnorm::dtruncnorm(x, a, b, mu, sigma)),
    tolerance = 1e-12
  )
  # Closed support, as truncnorm
  expect_true(all(is.finite(arf_log_dtruncnorm(c(-1, 1), -1, 1, 0, 1))))
  expect_equal(arf_log_dtruncnorm(c(-1.001, 1.001), -1, 1, 0, 1), c(-Inf, -Inf))
})

test_that("log density is exact where truncnorm falls back to uniform", {
  # truncnorm returns 0.5 for both points
  x <- c(20.5, 21.5)
  expected <- stats::dnorm(x, log = TRUE) - log_const_ref(20, 22, 0, 1)
  expect_equal(arf_log_dtruncnorm(x, 20, 22, 0, 1), expected, tolerance = 1e-9)
})

test_that("a precomputed normalizer gives the same density", {
  lognorm <- arf_log_truncnorm_const(-1, 2, 0.5, 1.5)
  x <- c(-0.5, 0, 1.9)
  expect_identical(
    arf_log_dtruncnorm(x, -1, 2, 0.5, 1.5, lognorm = lognorm),
    arf_log_dtruncnorm(x, -1, 2, 0.5, 1.5)
  )
})

# Reference mean by quadrature, scaled like log_const_ref()
mean_ref <- function(a, b, mu, sigma) {
  peak <- stats::dnorm(min(max(mu, a), b), mu, sigma, log = TRUE)
  f <- function(y) exp(stats::dnorm(y, mu, sigma, log = TRUE) - peak)
  num <- stats::integrate(function(y) y * f(y), a, b, rel.tol = 1e-12)$value
  num / stats::integrate(f, a, b, rel.tol = 1e-12)$value
}

test_that("truncated mean matches truncnorm in the bulk", {
  skip_if_not_installed("truncnorm")
  set.seed(5)
  a <- stats::rnorm(50)
  b <- a + stats::rexp(50)
  mu <- stats::runif(50, a, b)
  sigma <- (b - a) * stats::runif(50, 0.2, 2)
  expect_equal(arf_etruncnorm(a, b, mu, sigma), truncnorm::etruncnorm(a, b, mu, sigma), tolerance = 1e-10)
  expect_equal(arf_etruncnorm(-Inf, Inf, 2, 3), 2)
  expect_equal(arf_etruncnorm(0, Inf, 0, 1), sqrt(2 / pi))
})

test_that("truncated mean is exact where truncnorm returns the midpoint", {
  # truncnorm::etruncnorm(20, 22, 0, 1) is 21
  for (ab in list(c(20, 22), c(-22, -20), c(38, 39))) {
    expect_equal(arf_etruncnorm(ab[1], ab[2], 0, 1), mean_ref(ab[1], ab[2], 0, 1), tolerance = 1e-9)
  }
})

test_that("sampler draws from the truncated normal in the bulk", {
  skip_if_not_installed("truncnorm")
  set.seed(6)
  for (p in list(c(-1, 2, 0.5, 1), c(-Inf, 0, 1, 2), c(1, Inf, 0, 0.5), c(-3, -2, 0, 1))) {
    x <- arf_rtruncnorm(5000, p[1], p[2], p[3], p[4])
    expect_true(all(x >= p[1] & x <= p[2]))
    ks <- stats::ks.test(x, function(q) truncnorm::ptruncnorm(q, p[1], p[2], p[3], p[4]))
    expect_gt(ks$p.value, 0.001)
  }
})

test_that("sampler stays inside far-tail intervals with the right mean", {
  set.seed(7)
  for (ab in list(c(20, 22), c(-22, -20), c(38, 39))) {
    x <- arf_rtruncnorm(5000, ab[1], ab[2], 0, 1)
    expect_true(all(is.finite(x) & x >= ab[1] & x <= ab[2]))
    # Within 5 standard errors of the exact mean
    expect_lt(abs(mean(x) - mean_ref(ab[1], ab[2], 0, 1)), 5 * stats::sd(x) / sqrt(5000))
  }
})

test_that("sampler recycles parameters and handles degenerate intervals", {
  set.seed(8)
  x <- arf_rtruncnorm(4, a = c(0, 10), b = c(1, 11), mu = 0, sigma = 1)
  expect_true(all(x[c(1, 3)] >= 0 & x[c(1, 3)] <= 1))
  expect_true(all(x[c(2, 4)] >= 10 & x[c(2, 4)] <= 11))
  expect_equal(arf_rtruncnorm(3, 2, 2, 0, 1), rep(2, 3))
})

test_that("C sampler matches its R reference draw for draw", {
  # The R implementation the C code ports: one uniform per draw, in order
  r_ref <- function(n, a, b, mu, sigma) {
    left <- b <= mu
    near <- ifelse(
      left,
      stats::pnorm(b, mu, sigma, log.p = TRUE),
      stats::pnorm(a, mu, sigma, lower.tail = FALSE, log.p = TRUE)
    )
    far <- ifelse(
      left,
      stats::pnorm(a, mu, sigma, log.p = TRUE),
      stats::pnorm(b, mu, sigma, lower.tail = FALSE, log.p = TRUE)
    )
    lp <- near + log1p(stats::runif(n) * expm1(far - near))
    x <- ifelse(
      left,
      stats::qnorm(lp, mu, sigma, log.p = TRUE),
      stats::qnorm(lp, mu, sigma, lower.tail = FALSE, log.p = TRUE)
    )
    pmin(pmax(x, a), b)
  }
  set.seed(10)
  n <- 2000
  a <- stats::rnorm(n, sd = 5)
  b <- a + stats::rexp(n)
  mu <- stats::rnorm(n, sd = 5)
  sigma <- stats::rexp(n) + 0.05
  set.seed(11)
  ref <- r_ref(n, a, b, mu, sigma)
  set.seed(11)
  expect_identical(arf_rtruncnorm(n, a, b, mu, sigma), ref)
})

test_that("moment matching reproduces the target mean and sd", {
  # Targets are the moments of known truncated normals, so solutions exist
  a <- c(-1, -1, 0, 0, -Inf, 2, -Inf)
  b <- c(1, 1, 1, Inf, 0.5, 3, Inf)
  mu <- c(0, 0.7, 2, -1, 1, 0, 3)
  sigma <- c(0.5, 1, 0.8, 1, 0.3, 1, 2)
  m <- arf_etruncnorm(a, b, mu, sigma)
  s <- vapply(
    seq_along(a),
    function(i) {
      f <- function(x) (x - m[i])^2 * exp(arf_log_dtruncnorm(x, a[i], b[i], mu[i], sigma[i]))
      sqrt(stats::integrate(f, a[i], b[i], rel.tol = 1e-11)$value)
    },
    numeric(1)
  )
  # Location and scale of the data must not matter
  fit <- arf_match_truncnorm(10 * a + 5, 10 * b + 5, 10 * m + 5, 10 * s)
  expect_equal(fit$mu, 10 * mu + 5, tolerance = 1e-5)
  expect_equal(fit$sigma, 10 * sigma, tolerance = 1e-5)
})

test_that("moment matching keeps the mean where the interval is too short for the sd", {
  # In order: uniform, more spread than uniform, exponential with one infinite
  # bound, and means close to a bound
  a <- c(0, 0, 0, -Inf, 0, 0)
  b <- c(1, 1, Inf, 0, 1, 1)
  m <- c(0.5, 0.3, 1, -1, 1e-4, 1 - 1e-4)
  s <- c(1 / sqrt(12), 0.45, 1.5, 1.5, 1e-2, 1e-2)
  fit <- arf_match_truncnorm(a, b, m, s)
  expect_true(all(is.finite(fit$mu)) && all(fit$sigma > 0))
  expect_lt(max(abs(arf_etruncnorm(a, b, fit$mu, fit$sigma) - m) / s), 1e-3)
  # The uniform's own moments give a flat density
  d <- exp(arf_log_dtruncnorm(c(0.01, 0.5, 0.99), 0, 1, fit$mu[1], fit$sigma[1]))
  expect_equal(d, rep(1, 3), tolerance = 1e-3)
})

test_that("moment matching finds solutions with a mean close to a bound or an sd close to the limit", {
  # The first Newton step for these goes to a very large sigma
  m <- c(0.926113174, 0.001973328, 0.838310299)
  s <- c(0.0582045, 0.001923801, 0.156454018)
  fit <- arf_match_truncnorm(rep(0, 3), rep(1, 3), m, s)
  sd_fit <- vapply(
    1:3,
    function(i) {
      f <- function(x) (x - m[i])^2 * exp(arf_log_dtruncnorm(x, 0, 1, fit$mu[i], fit$sigma[i]))
      sqrt(stats::integrate(f, 0, 1, rel.tol = 1e-10, subdivisions = 1000)$value)
    },
    numeric(1)
  )
  expect_lt(max(abs(sd_fit / s - 1)), 1e-4)
  expect_lt(max(abs(arf_etruncnorm(0, 1, fit$mu, fit$sigma) - m) / s), 1e-4)
})

test_that("moment matching leaves a mean on a bound alone", {
  fit <- arf_match_truncnorm(c(0, 0), c(1, 1), c(0, 1), c(0.2, 0.2))
  expect_identical(fit, list(mu = c(0, 1), sigma = c(0.2, 0.2)))
})
