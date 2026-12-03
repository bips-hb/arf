test_that("group sampler draws rows with their within-group probabilities", {
  set.seed(1)
  group <- c(1L, 1L, 1L, 2L, 3L, 3L)
  prob <- c(0.2, 0.5, 0.3, 1, 2, 6) # group 3 unnormalized
  draw <- rep(c(1L, 2L, 3L), each = 1e5)
  rows <- arf_sample_groups(group, prob, draw = draw)
  expect_true(all(group[rows] == draw))
  expect_equal(as.numeric(prop.table(table(rows[draw == 1]))), c(0.2, 0.5, 0.3), tolerance = 0.01)
  expect_true(all(rows[draw == 2] == 4L))
  expect_equal(mean(rows[draw == 3] == 6L), 0.75, tolerance = 0.01)
})

test_that("group sampler never draws zero-probability rows", {
  set.seed(2)
  group <- c(1L, 1L, 1L, 1L, 2L, 2L)
  prob <- c(0, 0.5, 0.5, 0, 0, 1)
  rows <- arf_sample_groups(group, prob, draw = rep(1:2, 1e4))
  expect_setequal(unique(rows), c(2L, 3L, 6L))
})

test_that("group sampler defaults to one draw per group and handles empty input", {
  set.seed(3)
  rows <- arf_sample_groups(c(1L, 1L, 2L, 3L, 3L, 3L), c(1, 1, 1, 1, 1, 1))
  expect_equal(c(1L, 1L, 2L, 3L, 3L, 3L)[rows], 1:3)
  expect_identical(arf_sample_groups(integer(), numeric()), integer())
})
