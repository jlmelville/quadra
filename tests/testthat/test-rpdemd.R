test_that("sampled EMD compares the sorted Euclidean distances", {
  scale01 <- function(x) (x - min(x)) / diff(range(x))
  for (threads in c(0, 2)) {
    set.seed(42)
    result <- random_pair_distance_emd(
      m,
      n,
      n_pairs = 1000,
      n_threads = threads,
      ret_extra = TRUE
    )
    din <- sort(as.matrix(stats::dist(m))[result$pairs])
    dout <- sort(as.matrix(stats::dist(n))[result$pairs])
    expect_equal(result$emd, mean(abs(scale01(din) - scale01(dout))))

    set.seed(42)
    expect_equal(
      random_pair_distance_emd(
        m,
        n,
        n_pairs = 1000,
        n_threads = threads,
        range_scale = FALSE
      ),
      mean(abs(din - dout))
    )
  }

  set.seed(42)
  emd <- random_pair_distance_emd(m, n, n_pairs = 1000)
  set.seed(42)
  expect_equal(
    random_pair_distance_emd(t(m), t(n), n_pairs = 1000, is_transposed = TRUE),
    emd
  )
})

test_that("constant random pair distances have zero EMD", {
  x <- matrix(1, nrow = 4, ncol = 2)

  expect_equal(random_pair_distance_emd(x, x, n_pairs = 10), 0)
})

test_that("random pair EMD validates scalar logical controls", {
  expect_error(
    random_pair_distance_emd(m, n, range_scale = NA),
    "range_scale must be TRUE or FALSE"
  )
  expect_error(
    random_pair_distance_emd(m, n, is_transposed = 0),
    "is_transposed must be TRUE or FALSE"
  )
})

test_that("random pair distance stress matches sampled distances", {
  set.seed(987)
  randlist <- random_pair_distances(m, n, n_pairs = 50)
  expected <- sqrt(
    mean(
      (rescale_unit_interval(randlist$din) -
        rescale_unit_interval(randlist$dout))^2
    )
  )

  set.seed(987)
  expect_equal(
    random_pair_distance_stress(m, n, n_pairs = 50),
    expected
  )

  set.seed(987)
  expect_equal(
    random_pair_distance_stress(m, n, n_pairs = 50, range_scale = FALSE),
    sqrt(mean((randlist$din - randlist$dout)^2))
  )
})

test_that("random pair distance stress handles identity and scale", {
  x <- matrix(c(0, 1, 4, 10, 20), ncol = 1)

  expect_equal(random_pair_distance_stress(x, x, n_pairs = 20), 0)

  set.seed(42)
  expect_equal(random_pair_distance_stress(x, x * 2, n_pairs = 100), 0)

  set.seed(42)
  expect_gt(
    random_pair_distance_stress(
      x,
      x * 2,
      n_pairs = 100,
      range_scale = FALSE
    ),
    0
  )
})

test_that("random pair distance stress sampling is reproducible", {
  set.seed(2024)
  serial_1 <- random_pair_distance_stress(m, n, n_pairs = 50, n_threads = 0)
  set.seed(2024)
  serial_2 <- random_pair_distance_stress(m, n, n_pairs = 50, n_threads = 0)
  expect_equal(serial_2, serial_1)

  set.seed(2024)
  parallel_1 <- random_pair_distance_stress(m, n, n_pairs = 50, n_threads = 2)
  set.seed(2024)
  parallel_2 <- random_pair_distance_stress(m, n, n_pairs = 50, n_threads = 2)
  expect_equal(parallel_2, parallel_1)
})

test_that("random pair distance stress validates inputs", {
  expect_error(
    random_pair_distance_stress(
      m[1, , drop = FALSE],
      n[1, , drop = FALSE]
    ),
    "at least 2 observations"
  )
  expect_error(
    random_pair_distance_stress(m, n, n_pairs = 0),
    "n_pairs must be a positive integer"
  )
  expect_error(
    random_pair_distance_stress(m, n, metric_out = "not-a-metric"),
    "should be one of"
  )
  expect_error(
    random_pair_distance_stress(m, n, range_scale = "yes"),
    "range_scale must be TRUE or FALSE"
  )
  expect_error(
    random_pair_distance_stress(m, n, is_transposed = c(FALSE, TRUE)),
    "is_transposed must be TRUE or FALSE"
  )
})
