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

test_that("cforde() weights match a direct computation for uniform leaves", {
  set.seed(3)
  x <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
  arf <- adversarial_rf(x, num_trees = 3, parallel = FALSE, verbose = FALSE)
  psi <- forde(arf, x, family = "unif", finite_bounds = "local", parallel = FALSE)
  cp <- cforde(psi, data.frame(x1 = "0.2|0.5", x2 = "<-1|>1"), parallel = FALSE)

  res <- vapply(
    psi$forest$f_idx,
    function(l) {
      a <- psi$cnt[f_idx == l & variable == "x1"]
      b <- psi$cnt[f_idx == l & variable == "x2"]
      d1 <- sum(a$min < c(0.2, 0.5) & c(0.2, 0.5) <= a$max) / (a$max - a$min)
      p2 <- (max(0, min(b$max, -1) - b$min) + max(0, b$max - max(b$min, 1))) / (b$max - b$min)
      psi$forest$cvg[l] * d1 * p2
    },
    numeric(1)
  )
  keep <- res > 0
  expect_gt(sum(keep), 5)
  expect_equal(cp$forest$f_idx_uncond, psi$forest$f_idx[keep])
  expect_equal(cp$forest$cvg, res[keep] / sum(res[keep]), tolerance = 1e-10)

  # Points split evenly within a leaf, intervals by their overlap
  cnt <- arf_cond_leaf_params(psi, cp, cp$forest, "cnt")
  x1 <- cnt[variable == "x1"]
  expect_true(all(x1$prob %in% c(0, 0.5, 1)))
  expect_equal(x1[, sum(prob), by = .(c_idx, f_idx)]$V1, rep(1, uniqueN(x1[, .(c_idx, f_idx)])))
  x2 <- cnt[variable == "x2"]
  expect_true(all(x2$max <= -1 | x2$min >= 1))
  expect_equal(x2[, sum(prob), by = .(c_idx, f_idx)]$V1, rep(1, uniqueN(x2[, .(c_idx, f_idx)])))

  e <- expct(psi, query = "x2", evidence = data.frame(x2 = ">1"), parallel = FALSE)
  expect_gt(e$x2, 1)
})

test_that("'or' evidence rows that no leaf matches carry no weight", {
  set.seed(4)
  x <- data.frame(x1 = rnorm(300), x2 = rnorm(300))
  arf <- adversarial_rf(x, num_trees = 3, parallel = FALSE, verbose = FALSE)
  psi <- forde(arf, x, parallel = FALSE)
  ev <- data.frame(x1 = c(0.2, 1e6))
  args <- list(params = psi, evidence_row_mode = "or", nomatch = "na", parallel = FALSE)

  set.seed(5)
  got <- do.call(forge, c(args, list(n_synth = 20, evidence = ev)))
  set.seed(5)
  ref <- do.call(forge, c(args, list(n_synth = 20, evidence = ev[1, , drop = FALSE])))
  expect_equal(got, ref)

  got <- do.call(expct, c(args, list(query = "x2", evidence = ev)))
  ref <- do.call(expct, c(args, list(query = "x2", evidence = ev[1, , drop = FALSE])))
  expect_equal(got, ref)
})
