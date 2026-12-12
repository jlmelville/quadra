test_that("same-label precision follows query and cutoff order with the full pool", {
  nn <- list(idx = rbind(c(2, 3, 4), c(1, 4, 3), c(4, 2, 1), c(3, 1, 2)))
  labels <- factor(c("a", "a", "b", "a"), levels = c("b", "a", "unused"))
  result <- label_precision(
    nn,
    labels,
    c(3, 1, 2),
    c(4, 3, 1),
    ret_extra = TRUE
  )
  # Row 2 is a candidate even though it isn't a query. Row 3 has no match.
  expected <- rbind(c(2 / 3, 0, 1 / 2), c(0, 0, 0), c(2 / 3, 1, 1 / 2))
  colnames(expected) <- c("precision3", "precision1", "precision2")
  expect_identical(result$query_rows, c(4L, 3L, 1L))
  expect_equal(result$query_precision, expected)
  expect_equal(result$precision, colMeans(expected))
  expect_identical(
    label_precision(nn, labels, c(3, 1, 2), c(4, 3, 1)),
    result$precision
  )
  expect_equal(label_precision(nn, labels, 1), c(precision1 = 0.5))
})

test_that("precision uses stored order after removing self, including at a tie", {
  nn <- list(
    idx = rbind(c(2, 1, 3), c(2, 3, 1), c(1, 2, 3)),
    dist = matrix(0, 3, 3)
  )
  labels <- c(1, 1 + 1e-15, 1)
  expect_warning(
    result <- label_precision(nn, labels, 1, query_rows = 1, ret_extra = TRUE),
    "self-neighbors"
  )
  expect_identical(result$precision, c(precision1 = 0))
  expect_identical(dim(result$query_precision), c(1L, 1L))
  expect_identical(result$query_rows, 1:1)
  expect_warning(
    all_rows <- label_precision(nn, labels, 1, ret_extra = TRUE),
    "self-neighbors"
  )
  expect_identical(all_rows$query_rows, 1:3)
  expect_equal(as.vector(all_rows$query_precision), c(0, 0, 1))
})

test_that("precision validates the whole graph, labels, cutoffs and query rows", {
  nn <- list(idx = matrix(c(2, 3, 1), 3))
  labels <- c("a", "b", "a")
  expect_error(label_precision(nn, labels, 2), "non-self neighbors")
  expect_error(label_precision(nn, labels, c(1, 1)), "unique")
  expect_error(label_precision(nn, labels, 0), "positive")
  expect_error(label_precision(nn, labels, 1, 4), "outside")
  expect_error(label_precision(nn, labels, 1, c(1, 1)), "unique")
  expect_error(label_precision(nn, labels[1:2], 1), "length")
  expect_error(label_precision(nn, c(1, NA, 1), 1), "missing")
  expect_error(label_precision(nn, labels, 1, ret_extra = 1), "ret_extra")
  nn$idx <- cbind(nn$idx, c(3, 1, 1))
  expect_error(label_precision(nn, labels, 1, query_rows = 1), "duplicate")
})
