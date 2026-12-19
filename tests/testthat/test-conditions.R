arf <- adversarial_rf(iris, parallel = FALSE)
psi <- forde(arf, iris, parallel = FALSE)

test_that("numeric conditions work", {
  synth <- forge(psi, evidence = data.frame(Sepal.Length = "5"), n_synth = 10, parallel = FALSE)
  expect_equal(synth$Sepal.Length, rep(5, 10))
})

test_that("same result with different conditioning syntax", {
  set.seed(10)
  synth1 <- forge(psi, evidence = data.frame(Sepal.Length = ">5", Species = "setosa"), n_synth = 10, parallel = FALSE)
  set.seed(10)
  synth2 <- forge(
    psi,
    evidence = data.frame(Sepal.Length = "(5,Inf)", Species = "setosa"),
    n_synth = 10,
    parallel = FALSE
  )
  expect_equal(synth1, synth2) #all(synth1 == synth2)
})

test_that("categorical conditions work", {
  synth <- forge(psi, evidence = data.frame(Species = "setosa"), n_synth = 10, parallel = FALSE)
  expect_equal(as.character(synth$Species), rep("setosa", 10))
})

test_that("categorical conditions work with not", {
  synth <- forge(psi, evidence = data.frame(Species = "!setosa"), n_synth = 10, parallel = FALSE)
  expect_in(as.character(synth$Species), c("versicolor", "virginica"))
})

test_that("if nomatch='force' and verbose=TRUE, run through with a warning", {
  # Zero likelihood case (no finite bounds): far enough out that the log density overflows
  psi_no <- forde(arf, iris, finite_bounds = "no", parallel = FALSE)
  expect_warning(
    x_synth <- forge(
      psi_no,
      evidence = data.frame(Sepal.Length = 1e200),
      nomatch = "force",
      verbose = TRUE,
      n_synth = 10,
      parallel = FALSE
    ),
    "All leaves have zero likelihood for some entered evidence rows\\. This is probably because evidence contains an \\(almost\\) impossible combination\\. Sampling from all possible leaves with equal probability \\(can be changed with 'nomatch' argument\\)\\."
  )
  expect_true(all(!is.na(x_synth) & x_synth$Sepal.Length == 1e200))

  # No matching leaf case (finite bounds)
  psi_global <- forde(arf, iris, finite_bounds = "global", parallel = FALSE)
  expect_warning(
    x_synth <- forge(
      psi_global,
      evidence = data.frame(Sepal.Length = 100),
      nomatch = "force",
      verbose = TRUE,
      n_synth = 10,
      parallel = FALSE
    ),
    "For some entered evidence rows, no matching leaves could be found\\. This is probably because evidence lies outside of the distribution calculated by FORDE\\. For continuous data, consider setting epsilon>0 or finite_bounds='no' in forde\\(\\)\\. For categorical data, consider setting alpha>0 in forde\\(\\)\\. Sampling from all leaves with equal probability \\(can be changed with 'nomatch' argument\\)\\."
  )
  expect_true(all(!is.na(x_synth) & x_synth$Sepal.Length == 100))
})

test_that("if nomatch='force' and verbose=FALSE, run through without a warning", {
  # Zero likelihood case (no finite bounds): far enough out that the log density overflows
  psi_no <- forde(arf, iris, finite_bounds = "no", parallel = FALSE)
  expect_silent(
    x_synth <- forge(
      psi_no,
      evidence = data.frame(Sepal.Length = 1e200),
      nomatch = "force",
      verbose = FALSE,
      n_synth = 10,
      parallel = FALSE
    )
  )
  expect_true(all(!is.na(x_synth) & x_synth$Sepal.Length == 1e200))

  # No matching leaf case (finite bounds)
  psi_global <- forde(arf, iris, finite_bounds = "global", parallel = FALSE)
  expect_silent(
    x_synth <- forge(
      psi_global,
      evidence = data.frame(Sepal.Length = 100),
      nomatch = "force",
      verbose = FALSE,
      n_synth = 10,
      parallel = FALSE
    )
  )
  expect_true(all(!is.na(x_synth) & x_synth$Sepal.Length == 100))
})

test_that("if nomatch='na' and verbose=TRUE, run through with a warning and return NA", {
  # Zero likelihood case (no finite bounds): far enough out that the log density overflows
  psi_no <- forde(arf, iris, finite_bounds = "no", parallel = FALSE)
  expect_warning(
    x_synth <- forge(
      psi_no,
      evidence = data.frame(Sepal.Length = 1e200),
      nomatch = "na",
      verbose = TRUE,
      n_synth = 10,
      parallel = FALSE
    ),
    "All leaves have zero likelihood for some entered evidence rows\\. This is probably because evidence contains an \\(almost\\) impossible combination\\. Returning NA for those rows \\(can be changed with 'nomatch' argument\\)\\."
  )
  expect_true(all(is.na(x_synth[, -1]) & x_synth$Sepal.Length == 1e200))

  # No matching leaf case (finite bounds)
  psi_global <- forde(arf, iris, finite_bounds = "global", parallel = FALSE)
  expect_warning(
    x_synth <- forge(
      psi_global,
      evidence = data.frame(Sepal.Length = 100),
      nomatch = "na",
      verbose = TRUE,
      n_synth = 10,
      parallel = FALSE
    ),
    "For some entered evidence rows, no matching leaves could be found\\. This is probably because evidence lies outside of the distribution calculated by FORDE\\. For continuous data, consider setting epsilon>0 or finite_bounds='no' in forde\\(\\)\\. For categorical data, consider setting alpha>0 in forde\\(\\)\\. Returning NA for those rows \\(can be changed with 'nomatch' argument\\)\\."
  )
  expect_true(all(is.na(x_synth[, -1]) & x_synth$Sepal.Length == 100))
})

test_that("if nomatch='na' and verbose=FALSE, run through without a warning and return NA", {
  # Zero likelihood case (no finite bounds): far enough out that the log density overflows
  psi_no <- forde(arf, iris, finite_bounds = "no", parallel = FALSE)
  expect_silent(
    x_synth <- forge(
      psi_no,
      evidence = data.frame(Sepal.Length = 1e200),
      nomatch = "na",
      verbose = FALSE,
      n_synth = 10,
      parallel = FALSE
    )
  )
  expect_true(all(is.na(x_synth[, -1]) & x_synth$Sepal.Length == 1e200))

  # No matching leaf case (finite bounds)
  psi_global <- forde(arf, iris, finite_bounds = "global", parallel = FALSE)
  expect_silent(
    x_synth <- forge(
      psi_global,
      evidence = data.frame(Sepal.Length = 100),
      nomatch = "na",
      verbose = FALSE,
      n_synth = 10,
      parallel = FALSE
    )
  )
  expect_true(all(is.na(x_synth[, -1]) & x_synth$Sepal.Length == 100))
})

test_that("far-out evidence under unbounded edge leaves samples from those leaves", {
  # The density at 100 is tiny but positive with finite_bounds = "no", so this
  # is a valid condition, not an impossible one
  psi_no <- forde(arf, iris, finite_bounds = "no", parallel = FALSE)
  expect_silent(
    x_synth <- forge(psi_no, evidence = data.frame(Sepal.Length = 100), n_synth = 20, verbose = TRUE, parallel = FALSE)
  )
  expect_false(anyNA(x_synth))
  expect_true(all(x_synth$Sepal.Length == 100))
})

test_that("interval evidence that splits leaves draws sub-leaf areas", {
  set.seed(3)
  x <- forge(psi, evidence = data.frame(Sepal.Length = "(5.3, 5.9)"), n_synth = 30, parallel = FALSE)
  expect_equal(nrow(x), 30)
  expect_true(all(x$Sepal.Length >= 5.3 & x$Sepal.Length <= 5.9))
})

test_that("evidence_row_mode = 'or' with impossible evidence follows nomatch", {
  psi_no <- forde(arf, iris, finite_bounds = "no", parallel = FALSE)
  evi <- data.frame(Sepal.Length = c(1e200, 2e200))
  expect_warning(
    x_force <- forge(
      psi_no,
      evidence = evi,
      evidence_row_mode = "or",
      nomatch = "force",
      verbose = TRUE,
      n_synth = 4,
      parallel = FALSE
    ),
    "Sampling from all possible leaves"
  )
  expect_equal(nrow(x_force), 4)
  # nomatch = "na" in "or" mode errors here (pre-existing, see TODO); not covered yet
})

test_that("all-NA evidence rows count wherever they appear", {
  for (species in list(c("setosa", NA), c(NA, "setosa"), c("setosa", NA, NA))) {
    evi <- data.frame(Species = species)
    expect_equal(nrow(forge(psi, evidence = evi, n_synth = 3, parallel = FALSE)), 3 * length(species))
    # A step made only of all-NA rows is unconditional, not leaf weights
    expect_equal(nrow(forge(psi, evidence = evi, n_synth = 3, stepsize = 1, parallel = FALSE)), 3 * length(species))
    e <- expct(psi, query = "Sepal.Length", evidence = evi, stepsize = 1, parallel = FALSE)
    expect_equal(e, expct(psi, query = "Sepal.Length", evidence = evi, parallel = FALSE))
    expect_equal(nrow(e), length(species))
  }
})

test_that("evidence_row_mode = 'or' with zero-likelihood evidence and nomatch = 'na' returns NA rows", {
  psi_no <- forde(arf, iris, finite_bounds = "no", parallel = FALSE)
  # Far enough out that the density underflows in every leaf
  evi <- data.frame(Sepal.Length = c(1e200, 2e200))
  x <- suppressWarnings(forge(
    psi_no,
    evidence = evi,
    evidence_row_mode = "or",
    nomatch = "na",
    n_synth = 4,
    parallel = FALSE
  ))
  expect_equal(nrow(x), 4)
  expect_true(all(is.na(x)))
  expect_s3_class(x$Species, "factor")
  e <- suppressWarnings(expct(psi_no, evidence = evi, evidence_row_mode = "or", nomatch = "na", parallel = FALSE))
  expect_equal(nrow(e), 1)
  expect_true(all(is.na(e)))
})

test_that("within-row or is split when the column also has NAs", {
  set.seed(1)
  arf <- adversarial_rf(iris, num_trees = 5, verbose = FALSE, parallel = FALSE)
  psi <- forde(arf, iris, parallel = FALSE)

  evi <- data.frame(Sepal.Length = c(5.8, 6), Species = c("setosa|virginica", NA))
  expect_no_warning(x <- forge(psi, n_synth = 50, evidence = evi, parallel = FALSE))
  expect_true(all(x$Species[1:50] %in% c("setosa", "virginica")))

  evi <- data.frame(Sepal.Length = c("<5|>7", NA), Species = c(NA, "setosa"))
  expect_no_warning(x <- forge(psi, n_synth = 50, evidence = evi, parallel = FALSE))
  expect_true(all(x$Sepal.Length[1:50] <= 5 | x$Sepal.Length[1:50] >= 7))
})
