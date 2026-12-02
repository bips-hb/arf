# Reference normalizer by quadrature, scaled by the density at the bound
# nearest the mean so tail intervals do not underflow inside integrate().
log_const_ref <- function(a, b, mu, sigma) {
  peak <- stats::dnorm(min(max(mu, a), b), mu, sigma, log = TRUE)
  f <- function(y) exp(stats::dnorm(y, mu, sigma, log = TRUE) - peak)
  peak + log(stats::integrate(f, a, b, rel.tol = 1e-12)$value)
}

test_that("log1mexp is accurate at both ends", {
  x <- c(1e-20, 1e-8, 0.1, log(2), 1, 10, 50)
  # Small x: log(x) + log(1 - x/2 + x^2/6), from the series of 1 - exp(-x)
  small <- function(x) log(x) + log1p(-x / 2 + x^2 / 6)
  expected <- c(small(1e-20), small(1e-8), log(-expm1(-0.1)), log(0.5), log1p(-exp(-1)), log1p(-exp(-10)), -exp(-50))
  expect_equal(arf_log1mexp(x), expected, tolerance = 1e-14)
  expect_equal(arf_log1mexp(c(0, Inf)), c(-Inf, 0))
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
