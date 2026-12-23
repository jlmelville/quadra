# Direct calls to generated internal wrappers are intentional here. These tests
# cover cheap guards before narrowing, allocation, indexing, or thread setup.
# Public semantics are tested through exported R functions.

test_that("the native graph scanner rejects empty dimensions", {
  for (idx in list(matrix(integer(), 4, 0), matrix(numeric(), 0, 2))) {
    expect_error(scan_neighbor_indices(idx), "at least one row and one column")
  }
})

test_that("native graph counts check both index types before using offsets", {
  idx <- matrix(c(2L, 1L), ncol = 1)
  for (value in list(NA_integer_, 0L, 3L, NA_real_, NaN, Inf, 0, 1.5, 3)) {
    bad <- idx
    bad[1, 1] <- value
    expect_error(neighbor_overlap_counts(idx, bad, 1L), "neighbor indices")
    expect_error(mutual_neighbor_counts_cpp(bad, 1L), "neighbor indices")
  }
})

test_that("neighbor-overlap native boundary protects unchecked access", {
  idx <- matrix(c(2, 1), ncol = 1)

  expect_error(
    neighbor_overlap_counts(idx, idx[-1, , drop = FALSE], 1L),
    "same number of rows"
  )
  expect_error(
    neighbor_overlap_counts(idx, idx, integer()),
    "k must be nonempty"
  )
  expect_error(
    neighbor_overlap_counts(idx, idx, -1L),
    "k must contain positive integers"
  )
  # Public validation already rejects zero; this protects the native query loop.
  for (k in list(0L, c(0L, 1L), c(1L, 0L))) {
    expect_error(neighbor_overlap_counts(idx, idx, k), "positive integers")
  }
  expect_error(
    neighbor_overlap_counts(idx, idx, 2L),
    "larger than the number of columns"
  )
  expect_error(
    neighbor_overlap_counts(idx, idx, 1L, -1),
    "n_threads must be one finite, whole, nonnegative value"
  )
  expect_error(
    neighbor_overlap_counts(idx, idx, 1L, .Machine$integer.max + 1),
    "supported integer range"
  )
})

test_that("native overlap requires unique cutoffs and preserves their order", {
  idx <- rbind(c(2, 3, 4), c(3, 4, 1), c(4, 1, 2), c(1, 2, 3))
  for (k in list(c(2L, 1L, 2L), rep(1L, 4))) {
    expect_error(neighbor_overlap_counts(idx, idx, k), "k must contain unique")
  }
  expect_identical(
    neighbor_overlap_counts(idx, idx, c(2L, 1L)),
    cbind(rep(2L, 4), rep(1L, 4))
  )
})

test_that("random-distance native boundary protects native setup", {
  xin <- matrix(c(0, 1), nrow = 1)

  expect_error(
    random_distances(
      matrix(numeric(), 0, 0),
      matrix(numeric(), 0, 0),
      n_pairs = 1
    ),
    "at least one feature and two observations"
  )
  expect_error(
    random_distances(xin, matrix(c(0, 1, 2), nrow = 1), n_pairs = 1),
    "same number of observations"
  )
  expect_error(
    random_distances(xin, xin, n_pairs = -1),
    "n_pairs must be finite, whole, and nonnegative"
  )
  expect_error(
    random_distances(xin, xin, n_pairs = 1, n_threads = -1),
    "n_threads must be one finite, whole, nonnegative value"
  )
  expect_error(
    random_distances(
      xin,
      xin,
      n_pairs = 1,
      n_threads = .Machine$integer.max + 1
    ),
    "supported integer range"
  )
  expect_error(
    random_distances(
      xin,
      xin,
      pairs = matrix(integer(), nrow = 0, ncol = 2)
    ),
    "at least one row and exactly two columns"
  )
  expect_error(
    random_distances(xin, xin, pairs = matrix(1L, nrow = 1, ncol = 1)),
    "at least one row and exactly two columns"
  )
  expect_error(
    random_distances(xin, xin, pairs = matrix(c(0L, 2L), nrow = 1)),
    "indices between 1 and the number of observations"
  )
  expect_error(
    random_distances(xin, xin, pairs = matrix(c(1L, NA_integer_), nrow = 1)),
    "indices between 1 and the number of observations"
  )
})

test_that("exact-rank native boundaries protect matrix indexing", {
  empty <- matrix(numeric(), 0, 0)
  square <- diag(3)
  nonsquare <- matrix(1, nrow = 2, ncol = 3)

  expect_error(rnx_auc_direct(empty, empty), "at least three observations")
  expect_error(rnx_auc_direct(square, nonsquare), "same dimensions")
  expect_error(rnx_curve_direct(square, square, integer()), "nonempty")
  expect_error(rnx_curve_direct(square, square, 0L), "positive integers")
  expect_error(
    rnx_curve_direct(square, square, 2L),
    "less than the number of non-self observations"
  )
  expect_error(
    trustworthiness_exact_multi(square, nonsquare, 1L),
    "same dimensions"
  )
  expect_error(
    continuity_exact_multi(nonsquare, nonsquare, 1L),
    "square distance"
  )
  expect_error(
    trustworthiness_exact_multi(square, square, integer()),
    "nonempty"
  )
  expect_error(
    continuity_exact_multi(square, square, 0L),
    "positive integers"
  )
  expect_error(
    trustworthiness_exact_multi(square, square, 2L),
    "less than half"
  )
})

test_that("native rank routines reject duplicate cutoffs and query rows", {
  square <- diag(7)
  k <- c(2L, 1L, 2L)
  for (score in list(
    trustworthiness_exact_multi,
    continuity_exact_multi,
    pointwise_rank_preservation_exact,
    rnx_curve_direct,
    pointwise_rnx_exact
  )) {
    expect_error(score(square, square, k), "k must contain unique values")
  }
  profiles <- function(k, rows) {
    coordinate_rank_profiles(square, list(square), k, FALSE, rows, FALSE)
  }
  expect_error(profiles(k, 1:3), "k must contain unique values")
  expect_error(profiles(1L, c(2L, 1L, 2L)), "query_rows must contain unique")
  expect_error(profiles(1L, integer()), "query_rows must be nonempty")
  expect_error(profiles(1L, c(1L, NA_integer_)), "outside the reference")
})

test_that("explicit-triplet native boundary protects native indexing", {
  xin <- matrix(c(0, 1, 2), nrow = 1)
  # fmt: skip
  legacy <- matrix(
    c(
      1, 0, 0,
      2, 2, 1
    ),
    nrow = 2,
    byrow = TRUE
  )
  plan <- matrix(c(1L, 2L, 3L), nrow = 1)

  expect_error(
    triplet_sample(legacy, xin, matrix(c(0, 1, 2, 3), nrow = 1)),
    "same number of observations"
  )
  expect_error(
    triplet_sample(matrix(0, nrow = 2, ncol = 2), xin, xin),
    "one column per observation"
  )
  expect_error(
    triplet_sample(matrix(0, nrow = 3, ncol = 3), xin, xin),
    "even number of rows"
  )

  for (endpoint in c(-1, 3, 1.5, NA_real_, Inf)) {
    invalid <- legacy
    invalid[1, 1] <- endpoint
    expect_error(
      triplet_sample(invalid, xin, xin),
      "zero-based observation indices"
    )
  }

  expect_error(
    triplet_plan_sample(matrix(integer(), nrow = 0, ncol = 3), xin, xin),
    "at least one row"
  )
  expect_error(
    triplet_plan_sample(matrix(c(1L, 2L, NA_integer_), nrow = 1), xin, xin),
    "indices between 1"
  )
  expect_error(
    triplet_plan_sample(matrix(c(1L, 2L, 4L), nrow = 1), xin, xin),
    "indices between 1"
  )
  expect_error(
    triplet_plan_sample(matrix(c(1L, 2L, 2L), nrow = 1), xin, xin),
    "three distinct indices"
  )

  expect_error(
    triplet_sample(legacy, xin, xin, n_threads = -1),
    "n_threads must be one finite, whole, nonnegative value"
  )
  expect_error(
    triplet_plan_sample(
      plan,
      xin,
      xin,
      n_threads = .Machine$integer.max + 1
    ),
    "supported integer range"
  )
})

test_that("random-triplet native boundary protects native setup", {
  xin <- matrix(c(0, 1, 2), nrow = 1)

  expect_error(
    random_triplet_sample(matrix(numeric(), 0, 0), matrix(numeric(), 0, 0)),
    "at least one feature and three observations"
  )
  expect_error(
    random_triplet_sample(xin, matrix(c(0, 1, 2, 3), nrow = 1)),
    "same number of observations"
  )
  expect_error(
    random_triplet_sample(xin, xin, n_triplets = -1),
    "n_triplets must be finite, whole, and nonnegative"
  )
  expect_error(
    random_triplet_sample(xin, xin, n_threads = -1),
    "n_threads must be one finite, whole, nonnegative value"
  )
  expect_error(
    random_triplet_sample(
      xin,
      xin,
      n_threads = .Machine$integer.max + 1
    ),
    "supported integer range"
  )
})
