test_that("distance-matrix neighborhood preservation excludes self", {
  din <- distance_matrix(matrix(c(0, 1, 3, 10), ncol = 1))
  dout <- distance_matrix(matrix(c(0, 10, 3, 1), ncol = 1))

  expect_equal(nbr_pres(din, din, k = 1), rep(1, 4))
  expect_equal(nbr_pres(din, dout, k = 1), rep(0, 4))
  expect_error(nbr_pres(din, dout, k = 4), "non-self observations")
})

test_that("distance-matrix overlap includes boundary ties and caps scores at one", {
  din <- dout <- matrix(0, 5, 5)
  din[1, ] <- c(0, 1, 2, 2, 4)
  dout[1, ] <- c(0, 4, 3, 1, 2)

  # Only neighbor 4 is shared, via the tie with neighbor 3 in din.
  expected <- c(0.5, 1, 1, 1, 1)
  expect_identical(nbr_pres(din, dout, k = 2), expected)
  expect_identical(nbr_pres(dout, din, k = 2), expected)
  expect_identical(nbr_pres(din, dout, k = 4), rep(1, 5))
})

test_that("nearest-neighbor matrix preservation uses the supplied neighbors", {
  # fmt: skip
  kin <- matrix(
    c(
      2, 3,
      1, 3,
      2, 1,
      3, 2
    ),
    nrow = 4,
    byrow = TRUE
  )
  # fmt: skip
  kout <- matrix(
    c(
      4, 3,
      3, 4,
      4, 1,
      1, 3
    ),
    nrow = 4,
    byrow = TRUE
  )

  expect_equal(nbr_pres_knn(kin, kin, k = 1), rep(1, 4))
  expect_equal(nbr_pres_knn(kin, kout, k = 1), rep(0, 4))
  expect_equal(nbr_pres_knn(kin, kout, k = 2), rep(0.5, 4))
  expect_equal(
    nbr_pres_knn(kin, kout, k = 2, n_threads = 0),
    nbr_pres_knn(kin, kout, k = 2, n_threads = 2)
  )
})

test_that("nearest-neighbor matrix preservation rejects duplicate indices", {
  # fmt: skip
  kin <- matrix(
    c(
      2, 2, 3,
      1, 1, 3,
      1, 1, 2,
      1, 1, 2
    ),
    nrow = 4,
    byrow = TRUE
  )
  # fmt: skip
  kout <- matrix(
    c(
      3, 4, 2,
      3, 4, 1,
      2, 4, 1,
      2, 3, 1
    ),
    nrow = 4,
    byrow = TRUE
  )

  expect_error(nbr_pres_knn(kin, kout, k = 2), "duplicate indices")
  expect_error(nbr_pres_knn(kin, kout, k = 3), "duplicate indices")
})

test_that("nearest-neighbor matrix preservation validates inputs", {
  # fmt: skip
  kin <- matrix(
    c(
      2, 3,
      1, 3,
      2, 1,
      3, 2
    ),
    nrow = 4,
    byrow = TRUE
  )
  kout <- kin

  expect_error(nbr_pres_knn(kin[, 1], kout, k = 1), "kin must be a matrix")
  expect_error(nbr_pres_knn(kin, kout[, 1], k = 1), "kout must be a matrix")
  expect_error(nbr_pres_knn(kin, kout, k = 0), "positive integer")
  expect_error(nbr_pres_knn(kin, kout, k = 3), "at least 3 non-self neighbors")
  expect_error(nbr_pres_knn(kin, kout[-1, ], k = 1), "same number of rows")
  expect_error(nbr_pres_knn(kin, kout, k = 4), "non-self observations")

  bad_values <- list(NA_real_, Inf, 1.5, 5)
  for (bad_value in bad_values) {
    bad_kin <- kin
    bad_kin[1, 1] <- bad_value
    expect_error(nbr_pres_knn(bad_kin, kout, k = 1), "idx")
  }
})

test_that("impossible graph dimensions are rejected before scanning indices", {
  for (idx in list(matrix(integer(), 4, 0), matrix(numeric(), 0, 2))) {
    expect_error(
      nbr_pres_knn(idx, idx, k = 1),
      "kin idx must have at least one row and one column"
    )
  }
  short <- matrix(NA_integer_, 4, 1)
  expect_error(
    nbr_pres_knn(short, short, k = 2),
    "at least 2 non-self neighbors"
  )
})

test_that("nearest-neighbor matrix preservation normalizes self-neighbors", {
  self_only <- matrix(seq_len(4), ncol = 1)
  expect_error(
    nbr_pres_knn(self_only, self_only, k = 1),
    "does not contain at least 1 non-self neighbors"
  )

  # fmt: skip
  self_inclusive <- matrix(
    c(
      1, 2, 3,
      2, 1, 3,
      3, 2, 1,
      4, 3, 2
    ),
    nrow = 4,
    byrow = TRUE
  )
  # fmt: skip
  self_excluded <- matrix(
    c(
      2, 3,
      1, 3,
      2, 1,
      3, 2
    ),
    nrow = 4,
    byrow = TRUE
  )

  expect_equal(
    nbr_pres_knn(self_inclusive, self_excluded, k = 2),
    rep(1, 4)
  )
  expect_equal(nbr_pres_knn(self_excluded, self_excluded, k = 2), rep(1, 4))
})

test_that("co-ranking matrices exclude self-neighbors", {
  din <- distance_matrix(matrix(c(0, 1, 3, 10), ncol = 1))
  dout <- distance_matrix(matrix(c(0, 10, 3, 1), ncol = 1))

  expect_equal(coranking_matrix(din, din), diag(4, 3))
  # fmt: skip
  expected_crm <- matrix(
    c(
      0, 1, 3,
      1, 2, 1,
      3, 1, 0
    ),
    nrow = 3,
    byrow = TRUE
  )
  expect_equal(
    coranking_matrix(din, dout),
    expected_crm
  )
})

test_that("QNX and RNX use self-excluded co-ranking denominators", {
  din <- distance_matrix(matrix(c(0, 1, 3, 10), ncol = 1))
  dout <- distance_matrix(matrix(c(0, 10, 3, 1), ncol = 1))
  crm <- coranking_matrix(din, dout)

  expect_equal(qnx_crm(coranking_matrix(din, din), k = 1), 1)
  expect_equal(rnx_auc(din, din), 1)
  expect_equal(qnx_crm(crm, k = 1), 0)
  expect_equal(rnx_crm(crm, k = 1), -0.5)
  expect_equal(rnx_auc(din, dout), -0.5)
})

test_that("QNX and RNX match hand calculations on tiny co-ranking matrices", {
  # fmt: skip
  crm <- matrix(
    c(
      1, 1, 2,
      0, 2, 2,
      3, 1, 0
    ),
    nrow = 3,
    byrow = TRUE
  )

  expect_equal(qnx_crm(crm, k = 1), 1 / 4)
  expect_equal(qnx_crm(crm, k = 2), 1 / 2)
  expect_equal(rnx_crm(crm, k = 1), -1 / 8)
  expect_equal(rnx_crm(crm, k = 2), -1 / 2)
  expect_equal(rnx_auc_crm(crm), -1 / 4)
})

test_that("direct RNX AUC matches co-ranking reference with tied ranks", {
  # fmt: skip
  din <- matrix(
    c(
      0, 1, 1, 2, 2,
      1, 0, 3, 3, 2,
      1, 3, 0, 2, 2,
      2, 3, 2, 0, 1,
      2, 2, 2, 1, 0
    ),
    nrow = 5,
    byrow = TRUE
  )
  # fmt: skip
  dout <- matrix(
    c(
      0, 2, 1, 1, 2,
      2, 0, 2, 3, 3,
      1, 2, 0, 3, 3,
      1, 3, 3, 0, 2,
      2, 3, 3, 2, 0
    ),
    nrow = 5,
    byrow = TRUE
  )

  expect_equal(
    rnx_auc(din, dout),
    rnx_auc_crm(coranking_matrix(din, dout))
  )
})

test_that("distance-matrix metrics reject nonfinite off-diagonal entries", {
  dm <- distance_matrix(matrix(c(0, 1, 4, 9, 16), ncol = 1))
  metrics <- list(
    nbr_pres = function(din, dout) nbr_pres(din, dout, k = 1),
    trustworthiness = function(din, dout) {
      trustworthiness(din, dout, k = 1)
    },
    continuity = function(din, dout) continuity(din, dout, k = 1),
    rnx_auc = rnx_auc
  )

  for (metric_name in names(metrics)) {
    metric <- metrics[[metric_name]]
    for (input_name in c("din", "dout")) {
      for (value in list(NA_real_, NaN, Inf, -Inf)) {
        inputs <- list(din = dm, dout = dm)
        inputs[[input_name]][1, 2] <- value
        expect_error(
          do.call(metric, inputs),
          paste0(
            "`",
            input_name,
            "` must contain only finite off-diagonal distances"
          ),
          info = paste(metric_name, input_name, value)
        )
      }
    }
  }
})

test_that("distance-matrix metrics ignore diagonal values", {
  dm <- distance_matrix(matrix(c(0, 1, 4, 9, 16), ncol = 1))
  nonfinite_diagonal <- dm
  diag(nonfinite_diagonal) <- c(NA_real_, NaN, Inf, -Inf, 0)
  metrics <- list(
    nbr_pres = function(din, dout) nbr_pres(din, dout, k = 1),
    trustworthiness = function(din, dout) {
      trustworthiness(din, dout, k = 1)
    },
    continuity = function(din, dout) continuity(din, dout, k = 1),
    rnx_auc = rnx_auc
  )

  for (metric_name in names(metrics)) {
    metric <- metrics[[metric_name]]
    expected <- metric(dm, dm)
    expect_equal(
      metric(nonfinite_diagonal, dm),
      expected,
      info = paste(metric_name, "din")
    )
    expect_equal(
      metric(dm, nonfinite_diagonal),
      expected,
      info = paste(metric_name, "dout")
    )
  }
})

test_that("trustworthiness and continuity are one for exact rank preservation", {
  din <- distance_matrix(matrix(c(0, 1, 4, 9, 16), ncol = 1))

  expect_equal(trustworthiness(din, din, k = 1), 1)
  expect_equal(continuity(din, din, k = 1), 1)
  expect_equal(trustworthiness(din, din, k = 2), 1)
  expect_equal(continuity(din, din, k = 2), 1)
})

test_that("trustworthiness and continuity match hand-computed rank penalties", {
  din <- distance_matrix(matrix(c(0, 1, 4, 9, 16), ncol = 1))
  dout <- distance_matrix(matrix(c(0, 4, 16, 1, 9), ncol = 1))

  expect_equal(trustworthiness(din, dout, k = 1), 1 / 5)
  expect_equal(continuity(din, dout, k = 1), 7 / 15)
  expect_equal(trustworthiness(din, dout, k = 2), 7 / 15)
  expect_equal(continuity(din, dout, k = 2), 1 / 3)
  expect_equal(
    continuity(din, dout, k = 1),
    trustworthiness(dout, din, k = 1)
  )
})

test_that("trustworthiness and continuity validate k and sample size", {
  din <- distance_matrix(matrix(c(0, 1, 4, 9, 16), ncol = 1))
  tiny <- distance_matrix(matrix(c(0, 1), ncol = 1))

  expect_error(trustworthiness(din, din, k = 0), "positive integer")
  expect_error(continuity(din, din, k = 3), "less than half")
  expect_error(trustworthiness(tiny, tiny, k = 1), "at least three")
  expect_error(rnx_auc(tiny, tiny), "at least three")
})

test_that("distance-matrix metrics validate public input shapes", {
  din <- diag(3)
  dout <- diag(3)

  expect_error(nbr_pres(data.frame(x = 1:3), dout, k = 1), "numeric matrix")
  expect_error(
    nbr_pres(din, matrix("x", nrow = 3, ncol = 3), k = 1),
    "numeric matrix"
  )
  expect_error(rnx_auc(din, dout[-1, ]), "same dimensions")
  expect_error(
    trustworthiness(
      matrix(1, nrow = 2, ncol = 3),
      matrix(1, nrow = 2, ncol = 3),
      k = 1
    ),
    "square distance matrices"
  )
})
