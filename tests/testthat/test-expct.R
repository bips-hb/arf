arf <- adversarial_rf(iris, parallel = FALSE)
psi <- forde(arf, iris, parallel = FALSE)

test_that("expct returns correct values", {
  # For all classes
  res <- expct(psi, query = "Sepal.Length", parallel = FALSE)
  expect_equal(colnames(res), "Sepal.Length")
  expect_equal(res$Sepal.Length, mean(iris$Sepal.Length))

  # Only for setosa
  res <- expct(psi, query = "Sepal.Length", evidence = data.frame(Species = "setosa"), parallel = FALSE)
  expect_equal(res$Sepal.Length, mean(iris[iris$Species == "setosa", "Sepal.Length"]), tolerance = 0.1)
})

test_that("expct works for vectorized evidence", {
  evi <- data.frame(Species = c("setosa", "versicolor", "virginica"))
  res <- expct(psi, query = "Petal.Width", evidence = evi, parallel = FALSE)
  expect_equal(res$Petal.Width, c(0.2, 1.3, 2.0), tolerance = 0.2)
})

test_that("expct works with NAs", {
  evi <- iris[1:3, ]
  evi[1, 1] <- NA_real_
  evi[1, 5] <- NA_character_
  evi[2, 2] <- NA_real_
  res <- expct(psi, evidence = evi, parallel = FALSE)

  # Result should be the same but with expected values for NAs
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), nrow(evi))
  expect_equal(ncol(res), ncol(evi))
  expect_equal(colnames(res), colnames(evi))
  expect_equal(res[1, 2], evi[1, 2])
})

test_that("expct works with partial sample", {
  # Petal.* missing
  evi <- iris[1:3, c(1:2, 5)]
  res <- expct(psi, evidence = evi, parallel = FALSE)
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), nrow(evi))
  expect_equal(ncol(res), ncol(iris) - ncol(evi))
  expect_equal(colnames(res), colnames(iris)[3:4])

  # Petal.* and Species missing
  evi <- iris[1:3, 1:2]
  res <- expct(psi, evidence = evi, parallel = FALSE)
  expect_s3_class(res, "data.frame")
  expect_equal(nrow(res), nrow(evi))
  expect_equal(ncol(res), ncol(iris) - ncol(evi))
  expect_equal(colnames(res), colnames(iris)[3:5])
})

test_that("if nomatch='force', do not return NA", {
  # Zero likelihood case (no finite bounds)
  psi_no <- forde(arf, iris, finite_bounds = "no", parallel = FALSE)
  x_synth <- expct(
    psi_no,
    evidence = data.frame(Sepal.Length = 100),
    nomatch = "force",
    verbose = FALSE,
    parallel = FALSE
  )
  expect_true(all(!is.na(x_synth) & x_synth$Sepal.Length == 100))

  # No matching leaf case (finite bounds)
  psi_global <- forde(arf, iris, finite_bounds = "global", parallel = FALSE)
  x_synth <- expct(
    psi_global,
    evidence = data.frame(Sepal.Length = 100),
    nomatch = "force",
    verbose = FALSE,
    parallel = FALSE
  )
  expect_true(all(!is.na(x_synth) & x_synth$Sepal.Length == 100))
})

test_that("if nomatch='na', return NA", {
  # Zero likelihood case (no finite bounds)
  psi_no <- forde(arf, iris, finite_bounds = "no", parallel = FALSE)
  x_synth <- expct(psi_no, evidence = data.frame(Sepal.Length = 100), nomatch = "na", verbose = FALSE, parallel = FALSE)
  expect_true(all(is.na(x_synth[, -1]) & x_synth$Sepal.Length == 100))

  # No matching leaf case (finite bounds)
  psi_global <- forde(arf, iris, finite_bounds = "global", parallel = FALSE)
  x_synth <- expct(
    psi_global,
    evidence = data.frame(Sepal.Length = 100),
    nomatch = "na",
    verbose = FALSE,
    parallel = FALSE
  )
  expect_true(all(is.na(x_synth[, -1]) & x_synth$Sepal.Length == 100))
})

test_that("interval evidence on the queried variable gives a mean inside the interval", {
  set.seed(1)
  arf_i <- adversarial_rf(iris, num_trees = 20, parallel = FALSE, verbose = FALSE)
  psi_i <- forde(arf_i, iris, parallel = FALSE)
  e <- expct(psi_i, query = "Sepal.Length", evidence = data.frame(Sepal.Length = c(">7", "<5")), parallel = FALSE)
  expect_gt(e$Sepal.Length[1], 7)
  expect_lt(e$Sepal.Length[2], 5)
  # Agrees with the mean of conditional draws from the same model
  x <- forge(psi_i, n_synth = 2e4, evidence = data.frame(Sepal.Length = ">7"), parallel = FALSE)
  expect_equal(e$Sepal.Length[1], mean(x$Sepal.Length), tolerance = 5 * stats::sd(x$Sepal.Length) / sqrt(2e4) / 7)
})

test_that("unif leaves give midpoint expectations, not zero", {
  set.seed(1)
  arf_u <- adversarial_rf(iris, num_trees = 20, parallel = FALSE, verbose = FALSE)
  psi_u <- forde(arf_u, iris, family = "unif", finite_bounds = "local", parallel = FALSE)
  e <- expct(psi_u, parallel = FALSE)
  expect_equal(unlist(e[, 1:4]), colMeans(iris[, 1:4]), tolerance = 0.05)
})

test_that("evidence on every variable estimates all of them by default", {
  evi <- data.frame(Sepal.Length = 5.1, Sepal.Width = 3.5, Petal.Length = ">1", Petal.Width = 0.2, Species = "setosa")
  res <- expct(psi, evidence = evi, parallel = FALSE)
  expect_named(res, colnames(iris))
  expect_equal(res[c("Sepal.Length", "Sepal.Width", "Petal.Width")], evi[c(1, 2, 4)], ignore_attr = TRUE)
  expect_gt(res$Petal.Length, 1)
  expect_equal(as.character(res$Species), "setosa")
})
