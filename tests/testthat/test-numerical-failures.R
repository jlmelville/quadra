test_that("nonfinite triplet distances fail before becoming ties or disagreements", {
  small <- matrix(c(0, 1, 2), ncol = 1)
  large <- small * 1e200
  explicit <- matrix(c(1L, 2L, 3L), nrow = 1)
  legacy <- rbind(c(1, 0, 0), c(2, 2, 1))
  for (threads in c(0, 2)) {
    for (input_large in c(FALSE, TRUE)) {
      xin <- if (input_large) large else small
      for (sample in list(1, legacy)) {
        expect_error(
          random_triplet_accuracy(
            xin,
            large,
            n_triplets = sample,
            n_threads = threads
          ),
          "nonfinite distance"
        )
      }
      expect_error(
        random_triplet_accuracy(
          xin,
          large,
          triplets = explicit,
          n_threads = threads
        ),
        "nonfinite distance"
      )
    }
  }
})

test_that("nonfinite pair distances fail before aggregation", {
  small <- matrix(c(0, 1, 2), ncol = 1)
  large <- small * 1e200
  pairs <- rbind(c(1L, 2L), c(1L, 3L))
  metrics <- list(
    random_pair_distance_correlation,
    random_pair_distance_emd,
    random_pair_distance_stress
  )
  for (fun in metrics) {
    for (threads in c(0, 2)) {
      for (sample in list(NULL, pairs)) {
        expect_error(
          fun(large, small, pairs = sample, n_pairs = 4, n_threads = threads),
          "nonfinite distance"
        )
        expect_error(
          fun(small, large, pairs = sample, n_pairs = 4, n_threads = threads),
          "nonfinite distance"
        )
      }
    }
  }
})

test_that("cosine and correlation distances survive large finite rescaling", {
  x <- rbind(c(1, 2), c(2, 1), c(1, -1))
  pairs <- rbind(c(1L, 2L), c(1L, 3L))
  expected <- list(cosine = c(0.2, 1 + 1 / sqrt(10)), correlation = c(2, 2))
  for (metric in names(expected)) {
    values <- random_pair_distance_stress(
      x,
      x * 1e100,
      pairs = pairs,
      metric_in = metric,
      metric_out = metric,
      ret_extra = TRUE,
      range_scale = FALSE
    )
    expect_equal(values$distance_in, expected[[metric]])
    expect_equal(values$distance_out, expected[[metric]])
  }
})

test_that("NaN angular distances also cause numerical-failure errors", {
  x <- rbind(c(1, 2), c(2, 1), c(3, 4))
  for (metric in c("cosine", "correlation")) {
    for (threads in c(0, 2)) {
      expect_error(
        random_pair_distance_stress(
          x,
          x * 1e200,
          pairs = rbind(c(1L, 2L), c(1L, 3L)),
          metric_in = metric,
          metric_out = metric,
          n_threads = threads
        ),
        "nonfinite distance"
      )
      expect_error(
        random_triplet_accuracy(
          x,
          x * 1e200,
          triplets = matrix(c(1L, 2L, 3L), nrow = 1),
          metric_in = metric,
          metric_out = metric,
          n_threads = threads
        ),
        "nonfinite distance"
      )
    }
  }
})

test_that("stress scales residuals before squaring", {
  pairs <- rbind(c(1L, 2L), c(1L, 3L))
  # Manhattan distances stay representable at both scales. Squared residuals do not.
  for (scale in c(1e200, 1e-200)) {
    x <- matrix(c(0, 1, 2) * scale, ncol = 1)
    result <- random_pair_distance_stress(
      x,
      x / 2,
      pairs = pairs,
      metric_in = "manhattan",
      metric_out = "manhattan",
      range_scale = FALSE,
      ret_extra = TRUE
    )
    expect_true(is.finite(result$stress))
    expect_equal(result$stress / scale, sqrt(5 / 8))
    expect_equal(result$distance_in / scale, c(1, 2))
    expect_equal(result$distance_out / scale, c(0.5, 1))
    expect_identical(
      random_pair_distance_stress(
        x,
        x,
        pairs = pairs,
        metric_in = "manhattan",
        metric_out = "manhattan",
        range_scale = FALSE
      ),
      0
    )
  }
})

test_that("identical endpoints have zero angular distances before scaling", {
  pairs <- rbind(c(1, 2), c(3, 4))
  for (metric in c("cosine", "correlation")) {
    x <- if (metric == "cosine") {
      rbind(c(1, 1), c(1, 1), c(1, 0), c(1, 0))
    } else {
      rbind(c(1, 0, 0), c(1, 0, 0), c(2, 1, 0), c(2, 1, 0))
    }
    for (threads in c(0, 2)) {
      s <- random_pair_distance_stress(
        x,
        3 * x,
        pairs = pairs,
        metric_in = metric,
        metric_out = metric,
        ret_extra = TRUE,
        n_threads = threads
      )
      expect_identical(s$distance_in, c(0, 0))
      expect_identical(s$distance_out, c(0, 0))
      expect_identical(s$stress, 0)
      expect_warning(
        bands <- random_pair_distance_band_profile(
          3 * x,
          matrix(1:4),
          pairs = pairs,
          bands = 1,
          metric_in = metric,
          ret_extra = TRUE,
          n_threads = threads
        ),
        "undefined"
      )
      expect_identical(bands$profile$radius, 0)
      expect_identical(bands$profile$normalized_stress, NA_real_)
      expect_identical(bands$fitted_scale, 0)
    }
  }
  tiny <- matrix(c(0, 1e-17, 1))
  result <- random_pair_distance_stress(
    tiny,
    tiny,
    pairs = pairs[1, , drop = FALSE],
    metric_in = "euclidean",
    ret_extra = TRUE
  )
  expect_identical(result$distance_in, 1e-17)
})

test_that("computed correlation graphs give reusable nonnegative radii", {
  x <- as.matrix(iris[, 1:4])
  x <- rbind(x, x)
  g <- nn_preservation(
    x,
    x,
    k = 5,
    nn_method_in = "brute",
    metric_in = "correlation",
    metric_out = "correlation",
    ret_extra = TRUE
  )
  expect_true(all(g$nn_in$dist[, 1] == 0))
  expect_equal(local_radius_correlation(g$nn_in, g$nn_out, 5), c(lrc5 = 1))
  expect_equal(
    local_radius_correlation(
      x,
      x,
      k = 5,
      nn_method_in = "brute",
      metric_in = "correlation",
      metric_out = "correlation"
    ),
    c(lrc5 = 1)
  )
})

test_that("wide duplicate rows have constant zero radii after approximate search", {
  set.seed(42)
  x <- matrix(rnorm(150 * 1024), 150)
  z <- rbind(x, x)
  set.seed(42)
  result <- local_radius_correlation(
    z,
    z,
    k = 1,
    metric_in = "cosine",
    metric_out = "cosine",
    nn_method_out = "nnd",
    ret_extra = TRUE
  )
  expect_true(all(result$scale_in == 0))
  expect_true(all(result$scale_out == 0))
  expect_identical(unname(result$lrc), NA_real_)
})

test_that("angular graph corrections distinguish duplicates from close rows with equal sums", {
  # Inject a residual larger than four float epsilons regardless of which
  # rnndescent version or compiler produced the installed search kernels.
  x <- rbind(c(1, 0, 0), c(0.9992, 0.0008, 0), c(1, 0, 0))
  graph <- list(
    idx = rbind(c(2, 3, 1), c(2, 1, 3), c(3, 1, 2)),
    dist = rbind(c(3e-7, 1e-6, 1e-6), c(0, 3e-7, 3e-7), c(0, 0, 3e-7))
  )
  expected <- list(
    idx = rbind(c(3, 1, 2), c(2, 1, 3), c(3, 1, 2)),
    dist = rbind(c(0, 0, 3e-7), c(0, 3e-7, 3e-7), c(0, 0, 3e-7))
  )
  expect_identical(fix_angular_graph(graph, x, FALSE), expected)
  expect_identical(fix_angular_graph(graph, t(x), TRUE), expected)
  skip_if_not_installed("Matrix")
  sparse <- Matrix::Matrix(x, sparse = TRUE)
  expect_identical(fix_angular_graph(graph, sparse, FALSE), expected)
  expect_identical(fix_angular_graph(graph, Matrix::t(sparse), TRUE), expected)
})
