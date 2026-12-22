# Skewed columns with ties, a factor and missing values
match_data <- function(n = 300) {
  set.seed(1)
  z <- stats::rnorm(n)
  x <- data.frame(
    a = exp(z),
    b = exp(0.5 * z + stats::rnorm(n)),
    c = round(stats::rexp(n), 1),
    f = factor(sample(letters[1:3], n, replace = TRUE))
  )
  x$b[1:20] <- NA
  x
}

fit_pair <- function(x, ..., min_node_size = 10) {
  set.seed(2)
  arf <- adversarial_rf(x, num_trees = 5, min_node_size = min_node_size, verbose = FALSE, parallel = FALSE)
  list(
    arf = arf,
    off = forde(arf, x, ..., parallel = FALSE),
    on = forde(arf, x, ..., parallel = FALSE, match_moments = TRUE)
  )
}

test_that("matched leaves have the mean and at most the sd of their data", {
  x <- match_data()
  for (fb in c("no", "local")) {
    p <- fit_pair(x, finite_bounds = fb, epsilon = if (fb == "local") 1e-3 else 0)
    on <- p$on$cnt
    off <- p$off$cnt
    expect_identical(on$leaf_mean, off$mu)
    expect_identical(on[, .(f_idx, variable, min, max, NA_share)], off[, .(f_idx, variable, min, max, NA_share)])
    # In units of the leaf sd
    err <- function(d) max(abs(arf_etruncnorm(d$min, d$max, d$mu, d$sigma) - off$mu) / off$sigma)
    expect_lt(err(on), 1e-3)
    expect_gt(err(off), 0.1)
  }
})

test_that("only match_moments = TRUE changes the parameters", {
  p <- fit_pair(match_data())
  expect_named(p$off$cnt, c("f_idx", "variable", "min", "max", "mu", "sigma", "NA_share"))
  expect_named(p$on$cnt, c("f_idx", "variable", "min", "max", "mu", "sigma", "NA_share", "leaf_mean"))
  expect_identical(p$on[c("cat", "forest", "meta", "levels")], p$off[c("cat", "forest", "meta", "levels")])
})

test_that("leaves with a single value keep their prior", {
  x <- match_data(60)
  set.seed(2)
  arf <- adversarial_rf(x[, "a", drop = FALSE], num_trees = 5, min_node_size = 5, verbose = FALSE, parallel = FALSE)
  new <- x[c(7, 21:24), "a", drop = FALSE]
  off <- forde(arf, new, finite_bounds = "local", epsilon = 0.1, parallel = FALSE)
  on <- forde(arf, new, finite_bounds = "local", epsilon = 0.1, parallel = FALSE, match_moments = TRUE)
  single <- off$forest[abs(cvg - 1 / 5) < 1e-8, f_idx]
  expect_gt(length(single), 0)
  expect_lt(length(single), nrow(off$forest))
  expect_identical(on$cnt[f_idx %in% single, .(mu, sigma)], off$cnt[f_idx %in% single, .(mu, sigma)])
})

test_that("expct() uses leaf means, not the matched location", {
  # Without NAs: expct() skips all-NA leaves, forge() draws from them
  p <- fit_pair(match_data()[-(1:20), ], finite_bounds = "local", epsilon = 1e-3)
  q <- c("a", "b", "c")
  expect_equal(expct(p$on, query = q, parallel = FALSE), expct(p$off, query = q, parallel = FALSE))

  # expct() and the mean of forge() draws then agree, also under evidence on
  # another variable, on the queried one, and where only some leaves narrow
  evi <- data.frame(a = c("(1,2)", NA, "<3"), f = c(NA, "b", "a"))
  e <- expct(p$on, query = q, evidence = evi, parallel = FALSE)
  set.seed(3)
  s <- forge(p$on, n_synth = 20000, evidence = evi, round = FALSE, parallel = FALSE)
  g <- rep(1:3, each = 20000)
  for (v in q) {
    se <- tapply(s[[v]], g, stats::sd) / sqrt(20000)
    expect_lt(max(abs(tapply(s[[v]], g, mean) - e[[v]]) / se), 4.5)
  }
})

test_that("likelihoods are finite and agree with and without the arf", {
  x <- match_data()[-(1:20), ]
  p <- fit_pair(x)
  l1 <- lik(p$on, x, arf = p$arf, parallel = FALSE)
  l2 <- suppressWarnings(lik(p$on, x, parallel = FALSE))
  expect_true(all(is.finite(l1)))
  expect_equal(l1, l2)
})

test_that("match_moments is checked and ignored for uniform leaves", {
  x <- match_data()
  set.seed(2)
  arf <- adversarial_rf(x, num_trees = 2, verbose = FALSE, parallel = FALSE)
  expect_error(forde(arf, x, match_moments = NA, parallel = FALSE), "must be TRUE or FALSE")
  expect_warning(
    u <- forde(arf, x, family = "unif", finite_bounds = "local", match_moments = TRUE, parallel = FALSE),
    "is ignored"
  )
  expect_identical(u, forde(arf, x, family = "unif", finite_bounds = "local", parallel = FALSE))
})

test_that("the shortcut functions pass match_moments on", {
  x <- match_data()
  set.seed(4)
  arf <- adversarial_rf(x, num_trees = 5, verbose = FALSE, parallel = FALSE)
  p <- forde(arf, x, match_moments = TRUE, parallel = FALSE)
  expect_equal(
    darf(x[-(1:20), ], arf = arf, match_moments = TRUE, parallel = FALSE),
    lik(forde(arf, x[-(1:20), ], match_moments = TRUE, parallel = FALSE), x[-(1:20), ], arf = arf, parallel = FALSE)
  )
  expect_equal(earf(x, arf = arf, match_moments = TRUE, parallel = FALSE), expct(p, parallel = FALSE))
})
