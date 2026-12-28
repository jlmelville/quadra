# Exhaustive reference for the two nearest other rows in these fixtures.
two_neighbors <- function(x, squared = TRUE) {
  d <- unname(as.matrix(stats::dist(x)))
  diag(d) <- Inf
  idx <- t(apply(d, 1, function(row) order(row)[1:2]))
  distances <- vapply(
    1:2,
    function(j) {
      d[cbind(seq_len(nrow(x)), idx[, j])]
    },
    numeric(nrow(x))
  )
  list(idx = idx, dist = if (squared) distances^2 else distances)
}

has_kdtree <- "kdtree_knn" %in% getNamespaceExports("rnndescent")

test_that("automatic search preserves graph units and excludes self by ID", {
  x <- rbind(matrix(0, 5, 2), c(3, 4), c(3, -4), c(0, 10))
  k <- c(3, 1)
  for (fun in list(
    nn_preservation,
    mutual_neighbor_correlation,
    local_radius_correlation
  )) {
    expect_identical(formals(fun)$nn_method_in, "auto")
    expect_identical(formals(fun)$nn_method_out, "auto")
    set.seed(42)
    before <- .Random.seed
    result <- fun(x, x, k, ret_extra = TRUE)
    if (!has_kdtree) {
      set.seed(42)
      previous <- fun(
        x,
        x,
        k,
        nn_method_in = "nnd",
        nn_method_out = "brute",
        ret_extra = TRUE
      )
      expect_identical(result, previous)
      next
    }

    expect_identical(.Random.seed, before)
    expect_identical(result$nn_in, result$nn_out)
    expect_identical(result$nn_in$idx[2, ], c(1L, 3L, 4L))
    expect_identical(result$nn_in$idx[5, ], 1:3)
    expect_false(any(result$nn_in$idx == seq_len(nrow(x))))
    distance <- if (identical(fun, local_radius_correlation)) 5 else 25
    expect_equal(result$nn_in$dist[6, ], rep(distance, 3))
    if (identical(fun, nn_preservation)) {
      expect_equal(result$nnp, c(nnp3 = 1, nnp1 = 1))
    }
  }
})

# Compare returned graphs as well as scores. Different graphs can give
# identical mean overlap.
overlap_graphs <- function(x, y, ...) {
  nn_preservation(x, y, k = 2, ret_extra = TRUE, ...)
}

test_that("selecting auto from a named vector uses the defaults", {
  methods <- c(input = "auto", output = "auto")
  set.seed(42)
  expected <- overlap_graphs(m, n)
  set.seed(42)
  result <- overlap_graphs(
    m,
    n,
    nn_method_in = methods["input"],
    nn_method_out = methods["output"]
  )
  expect_identical(result, expected)
})

test_that("automatic search chooses each side independently", {
  wide <- cbind(m, n)
  set.seed(207)
  mixed <- overlap_graphs(wide, n)
  set.seed(207)
  expect_identical(
    mixed,
    overlap_graphs(wide, mixed$nn_out, nn_method_in = "nnd")
  )

  other <- overlap_graphs(m, n, metric_out = "manhattan")
  expect_identical(
    other,
    overlap_graphs(
      other$nn_in,
      n,
      metric_out = "manhattan",
      nn_method_out = "brute"
    )
  )
  if (has_kdtree) {
    expect_equal(mixed$nn_out, two_neighbors(n), tolerance = 1e-14)
    expect_equal(other$nn_in, two_neighbors(m), tolerance = 1e-14)
  }
})

test_that("automatic search honors orientation, numeric columns and units", {
  x <- data.frame(m, label = letters[seq_len(nrow(m))])
  set.seed(37)
  fit <- overlap_graphs(x, n, metric_in = "euclidean")
  set.seed(37)
  transposed <- overlap_graphs(
    t(m),
    t(n),
    metric_in = "euclidean",
    is_transposed = TRUE
  )
  expect_identical(fit, transposed)
  if (has_kdtree) {
    expect_equal(
      fit$nn_in,
      two_neighbors(m, squared = FALSE),
      tolerance = 1e-14
    )
    expect_equal(fit$nn_out, two_neighbors(n), tolerance = 1e-14)
  }
})

test_that("backend controls retain the previous method on their own side", {
  args <- list(n_iters = 1)
  set.seed(43)
  fit <- overlap_graphs(m, n, nn_args_in = args)
  set.seed(43)
  expect_identical(
    fit,
    overlap_graphs(m, n, nn_method_in = "nnd", nn_args_in = args)
  )
  if (has_kdtree) {
    expect_equal(fit$nn_out, two_neighbors(n), tolerance = 1e-14)
  }

  args <- list(use_alt_metric = FALSE)
  expect_identical(
    overlap_graphs(fit$nn_in, n, nn_args_out = args),
    overlap_graphs(fit$nn_in, n, nn_method_out = "brute", nn_args_out = args)
  )
  expect_error(
    overlap_graphs(m, n, nn_args_out = list(n_iters = 1)),
    "nn_args_out"
  )
})
