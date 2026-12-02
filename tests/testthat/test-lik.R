# Independent brute-force mixture density: logsumexp over all leaves of
# log(wt) + sum_j log p_j(x_j), with no short-cuts and no filtering, so a leaf
# where one variable has zero density contributes nothing. Deliberately not
# sharing code with lik(): the normalizer is the naive pnorm difference, exact
# for the bulk intervals forde produces. Support is (min, max] as ranger splits
# x <= threshold. truncnorm only.
lik_ref <- function(psi, query, log = TRUE) {
  query <- as.data.frame(query)
  f_idx <- as.character(psi$forest$f_idx)
  log_wt <- log(psi$forest$cvg / max(psi$forest$tree))
  out <- vapply(
    seq_len(nrow(query)),
    function(i) {
      ld <- stats::setNames(rep(0, length(f_idx)), f_idx)
      for (v in colnames(query)) {
        xv <- query[i, v]
        lp <- stats::setNames(rep(-Inf, length(f_idx)), f_idx)
        if (is.factor(xv)) {
          prob <- psi$cat[variable == v & val == as.character(xv)]
          lp[as.character(prob$f_idx)] <- log(prob$prob)
        } else {
          cnt <- psi$cnt[variable == v]
          d <- stats::dnorm(xv, cnt$mu, cnt$sigma, log = TRUE) -
            log(stats::pnorm(cnt$max, cnt$mu, cnt$sigma) - stats::pnorm(cnt$min, cnt$mu, cnt$sigma))
          d[xv <= cnt$min | xv > cnt$max] <- -Inf
          lp[as.character(cnt$f_idx)] <- d
        }
        ld <- ld + lp
      }
      lw <- log_wt + ld
      m <- max(lw)
      if (is.finite(m)) m + log(sum(exp(lw - m))) else m
    },
    numeric(1)
  )
  if (isTRUE(log)) out else exp(out)
}

make_mixed <- function(n) {
  data.frame(
    matrix(stats::rnorm(n * 2), n),
    g = factor(sample(letters[1:5], n, TRUE), levels = letters[1:5]),
    h = factor(sample(c("u", "v"), n, TRUE), levels = c("u", "v"))
  )
}

set.seed(1)
dat <- make_mixed(300)
new_dat <- make_mixed(20)
arf <- adversarial_rf(dat, num_trees = 5, parallel = FALSE, verbose = FALSE)
psi <- forde(arf, dat, parallel = FALSE)

test_that("mixed partial evidence matches brute-force mixture", {
  q <- dat[1:5, c("X1", "g")]
  expect_equal(lik(psi, q, parallel = FALSE), lik_ref(psi, q))
})

test_that("mixed total evidence matches brute-force mixture, with and without arf", {
  x <- new_dat[1:10, ]
  expect_equal(lik(psi, x, arf = arf, parallel = FALSE), lik_ref(psi, x))
  expect_equal(suppressWarnings(lik(psi, x, parallel = FALSE)), lik_ref(psi, x))
})

test_that("mixed likelihoods do not depend on the rest of the batch", {
  q <- dat[1:5, c("X1", "X2", "g")]
  per_row <- vapply(seq_len(nrow(q)), function(i) lik(psi, q[i, ], parallel = FALSE), numeric(1))
  expect_equal(lik(psi, q, parallel = FALSE), per_row)
  expect_equal(lik(psi, q, batch = 2, parallel = FALSE), per_row)
  expect_equal(lik(psi, q[5:1, ], parallel = FALSE), rev(per_row))
})

test_that("duplicate categorical patterns get their own likelihoods", {
  # Non-adjacent duplicates: row 3 repeats row 1's factor pattern
  q <- data.frame(
    X1 = dat$X1[1:4],
    X2 = dat$X2[1:4],
    g = factor(c("a", "b", "a", "c"), levels = letters[1:5]),
    h = factor(c("u", "v", "u", "v"), levels = c("u", "v"))
  )
  expect_equal(suppressWarnings(lik(psi, q, parallel = FALSE)), lik_ref(psi, q))

  q_cat <- q[, c("g", "h")]
  expect_equal(lik(psi, q_cat, parallel = FALSE), lik_ref(psi, q_cat))
})

test_that("pure continuous and pure categorical queries match brute-force mixture", {
  q_cnt <- new_dat[1:10, c("X1", "X2")]
  expect_equal(lik(psi, q_cnt, parallel = FALSE), lik_ref(psi, q_cnt))

  q_cat <- new_dat[1:10, c("g", "h")]
  expect_equal(lik(psi, q_cat, parallel = FALSE), lik_ref(psi, q_cat))
})

test_that("far-out rows get their exact log-likelihood, not -Inf", {
  # Edge leaves are unbounded with finite_bounds = "no", so 1e6 has a tiny but
  # positive density: the exact log value, which a natural-scale product
  # underflows to -Inf
  q <- dat[1:3, c("X1", "g")]
  q$X1[2] <- 1e6
  res <- lik(psi, q, parallel = FALSE)
  expect_equal(res, lik_ref(psi, q))
  expect_true(all(is.finite(res)))
  expect_lt(res[2], -1e10)
  expect_equal(lik(psi, q, log = FALSE, parallel = FALSE), exp(res))
})

test_that("rows outside a finite support get zero likelihood", {
  psi_global <- forde(arf, dat, finite_bounds = "global", parallel = FALSE)
  q <- dat[1:3, c("X1", "g")]
  q$X1[2] <- 1e6
  res <- lik(psi_global, q, parallel = FALSE)
  expect_equal(res, lik_ref(psi_global, q))
  expect_equal(res[2], -Inf)
})

test_that("many narrow variables do not overflow (#74)", {
  set.seed(1)
  small <- as.data.frame(matrix(stats::rnorm(100 * 120, sd = 1e-3), nrow = 100))
  arf_small <- adversarial_rf(small, num_trees = 2, parallel = FALSE, verbose = FALSE)
  psi_small <- forde(arf_small, small, parallel = FALSE)
  res <- lik(psi_small, small[1:5, ], arf = arf_small, parallel = FALSE)
  expect_true(all(is.finite(res)))
  expect_equal(res, lik_ref(psi_small, small[1:5, ]))
})

test_that("many wide variables do not underflow", {
  set.seed(1)
  wide <- as.data.frame(matrix(stats::rnorm(100 * 800), nrow = 100))
  arf_wide <- adversarial_rf(wide, num_trees = 2, parallel = FALSE, verbose = FALSE)
  psi_wide <- forde(arf_wide, wide, parallel = FALSE)
  res <- lik(psi_wide, wide[1:3, ], arf = arf_wide, parallel = FALSE)
  expect_true(all(is.finite(res)))
  expect_equal(res, lik_ref(psi_wide, wide[1:3, ]))
})
