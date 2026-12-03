# Leaf weights by brute force: coverage times the likelihood of the evidence
# under each leaf, normalized, over leaves matching every condition
brute_weights <- function(psi, x1, s2, f) {
  res <- vapply(
    psi$forest$f_idx,
    function(l) {
      a <- psi$cnt[f_idx == l & variable == "x1"]
      b <- psi$cnt[f_idx == l & variable == "x2"]
      k <- psi$cat[f_idx == l & variable == "f" & val %in% f]
      if (!(a$min < x1 && x1 <= a$max) || !(b$max >= s2) || nrow(k) == 0) {
        return(NA_real_)
      }
      d1 <- stats::dnorm(x1, a$mu, a$sigma) / diff(stats::pnorm(c(a$min, a$max), a$mu, a$sigma))
      p2 <- diff(stats::pnorm(c(max(b$min, s2), b$max), b$mu, b$sigma)) /
        diff(stats::pnorm(c(b$min, b$max), b$mu, b$sigma))
      psi$forest$cvg[l] * d1 * p2 * sum(k$prob)
    },
    numeric(1)
  )
  keep <- !is.na(res) & res > 0
  data.table::data.table(f_idx_uncond = psi$forest$f_idx[keep], cvg = res[keep] / sum(res[keep]))
}

test_that("cforde() leaf weights match a direct computation", {
  set.seed(1)
  x <- data.frame(x1 = rnorm(300), x2 = rnorm(300), f = factor(sample(c("a", "b", "c"), 300, TRUE)))
  arf <- adversarial_rf(x, num_trees = 3, parallel = FALSE, verbose = FALSE)
  psi <- forde(arf, x, parallel = FALSE)
  cp <- cforde(psi, data.frame(x1 = 0.2, x2 = ">-0.5", f = "a|c"), parallel = FALSE)
  got <- cp$forest[, .(f_idx_uncond, cvg)]
  expect_gt(nrow(got), 5)
  expect_equal(got, brute_weights(psi, 0.2, -0.5, c("a", "c")), tolerance = 1e-10, ignore_attr = TRUE)
})

test_that("conditional leaf parameters narrow, fix and split as the evidence says", {
  set.seed(2)
  x <- data.frame(x1 = rnorm(300), x2 = rnorm(300), f = factor(sample(c("a", "b", "c"), 300, TRUE)))
  arf <- adversarial_rf(x, num_trees = 3, parallel = FALSE, verbose = FALSE)
  psi <- forde(arf, x, parallel = FALSE)
  cp <- cforde(psi, data.frame(x1 = "<-1|>1", x2 = 0.3, f = "!b"), parallel = FALSE)
  cnt <- arf_cond_leaf_params(psi, cp, cp$forest, "cnt")
  cat <- arf_cond_leaf_params(psi, cp, cp$forest, "cat")

  x2 <- cnt[variable == "x2"]
  expect_true(all(x2$val == 0.3 & x2$prob == 1))
  x1 <- cnt[variable == "x1" & prob > 0]
  expect_true(all(x1$max <= -1 | x1$min >= 1))
  expect_equal(x1[, sum(prob), by = .(c_idx, f_idx)]$V1, rep(1, uniqueN(x1[, .(c_idx, f_idx)])))
  expect_false(any(cat$val == "b"))
  expect_equal(cat[, sum(prob), by = .(c_idx, f_idx)]$V1, rep(1, uniqueN(cat[, .(c_idx, f_idx)])))
})
