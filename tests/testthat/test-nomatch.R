test_that("nomatch = 'force' fills impossible evidence rows in separate mode", {
  set.seed(42)
  n <- 200
  dat <- data.frame(
    x1 = runif(n, 0, 10),
    x2 = runif(n, 0, 10),
    z = factor(sample(c("a", "b"), n, TRUE))
  )
  arf <- adversarial_rf(dat, num_trees = 20, verbose = FALSE, parallel = FALSE)
  psi <- forde(arf, dat, finite_bounds = "local", parallel = FALSE)
  # Row 1 matches leaves; rows 2/3 lie outside all leaf bounds
  evidence <- data.frame(x1 = c(5, 999, -5), z = factor(c(NA, "a", NA), levels = c("a", "b")))
  evidence$x2 <- c(NA, NA, 999)

  expect_warning(
    x_synth <- forge(psi, n_synth = 4, evidence = evidence, evidence_row_mode = "separate", parallel = FALSE),
    "no matching leaves"
  )
  expect_equal(nrow(x_synth), 12)
  expect_false(anyNA(x_synth))
  expect_s3_class(x_synth$z, "factor")
  expect_equal(x_synth$x1[5:8], rep(999, 4))
  expect_equal(as.character(x_synth$z[5:8]), rep("a", 4))
  expect_equal(x_synth$x2[9:12], rep(999, 4))

  expect_warning(
    e <- expct(psi, evidence = evidence, evidence_row_mode = "separate", parallel = FALSE),
    "no matching leaves"
  )
  expect_equal(nrow(e), 3)
  expect_false(anyNA(e))
})

test_that("nomatch = 'force' works with data.table input", {
  set.seed(42)
  n <- 200
  dat <- data.table::data.table(x1 = runif(n, 0, 10), x2 = runif(n, 0, 10))
  arf <- adversarial_rf(dat, num_trees = 20, verbose = FALSE, parallel = FALSE)
  psi <- forde(arf, dat, finite_bounds = "local", parallel = FALSE)
  evidence <- data.table::data.table(x1 = c(5, 999))

  expect_warning(
    x_synth <- forge(psi, n_synth = 3, evidence = evidence, evidence_row_mode = "separate", parallel = FALSE),
    "no matching leaves"
  )
  expect_s3_class(x_synth, "data.table")
  expect_equal(nrow(x_synth), 6)
  expect_false(anyNA(x_synth))

  expect_warning(
    e <- expct(psi, evidence = evidence, evidence_row_mode = "separate", parallel = FALSE),
    "no matching leaves"
  )
  expect_equal(nrow(e), 2)
  expect_false(anyNA(e))
  expect_named(e, "x2")
})

test_that("rows without a matching leaf keep evidence values and column types", {
  set.seed(1)
  x <- iris
  x$int <- sample(1:9, nrow(x), replace = TRUE)
  arf <- adversarial_rf(x, num_trees = 5, verbose = FALSE, parallel = FALSE)
  psi <- forde(arf, x, finite_bounds = "local", parallel = FALSE)
  # Mixed evidence types, and several values for one variable in rows 2 and 3
  evi <- data.frame(Sepal.Length = c("5", "100|200", "100"), Species = c("setosa", "virginica", "!setosa"))
  cols <- names(x)

  for (nomatch in c("na", "force")) {
    res <- suppressWarnings(list(
      expct(psi, query = cols, evidence = evi, nomatch = nomatch, parallel = FALSE),
      forge(psi, n_synth = 1, evidence = evi, nomatch = nomatch, round = FALSE, parallel = FALSE)
    ))
    for (r in res) {
      expect_true(all(vapply(r[setdiff(cols, "Species")], is.numeric, logical(1))))
      expect_equal(r$Sepal.Length[c(1, 3)], c(5, 100))
      expect_equal(as.character(r$Species[1:2]), c("setosa", "virginica"))
      if (nomatch == "na") {
        expect_true(is.na(r$Sepal.Length[2]) && is.na(r$Species[3]))
        expect_true(all(is.na(r[2:3, c("Petal.Length", "int")])))
      } else {
        expect_false(anyNA(r))
        expect_true(all(r$Petal.Length >= 1))
      }
    }
  }
  # Integer expectations are not truncated by a trip through character
  e <- suppressWarnings(expct(psi, query = "int", evidence = evi, nomatch = "na", parallel = FALSE))
  expect_equal(e$int[1], expct(psi, query = "int", evidence = evi[1, ], parallel = FALSE)$int)
})
