test_that("neighbor preservation", {
  named <- function(x, name) {
    names(x) <- name
    x
  }

  # fmt: skip
  n <- matrix(
    c(
      -0.3673, -1.595,
       1.2870,  0.5113,
       0.7557, -0.2293,
       1.5190, -0.4499,
       0.4918,  1.0850,
       1.7160, -2.0440,
      -0.1086,  2.2280,
      -0.04816, 0.4036,
       0.2425, -0.2668,
      -1.7340,  0.3950
    ),
    byrow = TRUE,
    nrow = 10
  )

  # fmt: skip
  m <- matrix(
    c(
       1.5060,  0.05989,  0.3542,
       0.8419, -1.14600, -0.2262,
       1.0310,  1.45700,  0.5978,
       0.4838, -0.005043, 1.7710,
      -0.3932, -0.01158,  1.4700,
      -0.5604, -0.31320, -0.5020,
       2.6240,  1.50900, -0.4661,
       0.1407, -1.11100,  0.1571,
       0.3512, -1.10300, -0.5345,
      -0.4729,  1.45300,  1.0870
    ),
    byrow = TRUE,
    nrow = 10
  )

  expect_equal(
    nn_preservation(
      m,
      n,
      k = 2,
      nn_method_in = "brute",
      nn_method_out = "brute"
    ),
    named(0.15, "nnp2")
  )
  expect_equal(
    nn_preservation(
      m,
      n,
      k = 2,
      nn_method_in = "brute",
      nn_method_out = "brute",
      n_threads = 2
    ),
    named(0.15, "nnp2")
  )

  cached_nn <-
    nn_preservation(
      m,
      n,
      k = 2,
      nn_method_in = "brute",
      nn_method_out = "brute",
      ret_extra = TRUE
    )
  expect_false(any(cached_nn$nn_in$idx == row(cached_nn$nn_in$idx)))
  expect_false(any(cached_nn$nn_out$idx == row(cached_nn$nn_out$idx)))
  expect_equal(ncol(cached_nn$nn_in$idx), 2)
  expect_equal(ncol(cached_nn$nn_out$idx), 2)
  expect_equal(
    nn_preservation(
      cached_nn$nn_in,
      cached_nn$nn_out,
      k = 2,
      nn_method_in = "brute",
      nn_method_out = "brute"
    ),
    named(0.15, "nnp2")
  )

  expect_equal(
    nn_preservation(
      m,
      n,
      k = c(2, 5),
      nn_method_in = "brute",
      nn_method_out = "brute"
    ),
    named(c(0.15, 0.5), c("nnp2", "nnp5"))
  )

  expect_equal(
    nn_preservation(
      t(m),
      t(n),
      k = c(2, 5),
      nn_method_in = "brute",
      nn_method_out = "brute",
      is_transposed = TRUE
    ),
    named(c(0.15, 0.5), c("nnp2", "nnp5"))
  )

  expect_equal(
    nn_preservation(
      as.data.frame(m),
      as.data.frame(n),
      k = 2,
      nn_method_in = "brute",
      nn_method_out = "brute"
    ),
    named(0.15, "nnp2")
  )
})

test_that("generated nearest-neighbor graphs exclude self-neighbors", {
  x <- matrix(c(0, 1, 3, 10), ncol = 1)

  brute_res <- nn_preservation(
    x,
    x,
    k = 2,
    nn_method_in = "brute",
    nn_method_out = "brute",
    ret_extra = TRUE
  )
  expect_false(any(brute_res$nn_in$idx == row(brute_res$nn_in$idx)))
  expect_false(any(brute_res$nn_out$idx == row(brute_res$nn_out$idx)))
  expect_equal(ncol(brute_res$nn_in$idx), 2)
  expect_equal(ncol(brute_res$nn_out$idx), 2)

  set.seed(1337)
  nnd_res <- nn_preservation(
    m,
    n,
    k = 2,
    nn_method_in = "nnd",
    nn_method_out = "nnd",
    ret_extra = TRUE
  )
  expect_false(any(nnd_res$nn_in$idx == row(nnd_res$nn_in$idx)))
  expect_false(any(nnd_res$nn_out$idx == row(nnd_res$nn_out$idx)))
  expect_equal(ncol(nnd_res$nn_in$idx), 2)
  expect_equal(ncol(nnd_res$nn_out$idx), 2)
})

test_that("nearest-neighbor metrics report progress only when requested", {
  graph <- list(
    idx = matrix(c(2, 1, 4, 3), ncol = 1),
    dist = matrix(c(1, 1, 2, 2), ncol = 1)
  )
  metrics <- list(
    nn_preservation = nn_preservation,
    local_radius_correlation = local_radius_correlation,
    mutual_neighbor_correlation = mutual_neighbor_correlation
  )
  expected <- c(
    "Getting neighbor graph for Xin",
    "Getting neighbor graph for Xout"
  )

  for (metric_name in names(metrics)) {
    metric <- metrics[[metric_name]]
    expect_equal(
      testthat::capture_messages(metric(graph, graph, k = 1, verbose = FALSE)),
      character(),
      info = metric_name
    )

    messages <- testthat::capture_messages(
      metric(graph, graph, k = 1, verbose = TRUE)
    )
    progress_text <- sub(
      "^.*(?=Getting neighbor graph)",
      "",
      trimws(messages),
      perl = TRUE
    )
    expect_equal(progress_text, expected, info = metric_name)
  }
})

test_that("sparse raw inputs remain sparse through graph preparation", {
  # Allocation safety requires checking the private preparation boundary:
  # graph results alone cannot reveal an intermediate dense conversion.
  prepared <- prepare_input_matrix(sparse_m, allow_sparse = TRUE)

  expect_identical(prepared, sparse_m)
  expect_true(methods::is(prepared, "sparseMatrix"))
})

test_that("sparse raw inputs support graph-search routes", {
  for (nn_method in c("auto", "brute", "nnd")) {
    set.seed(20260810)
    result <- nn_preservation(
      sparse_m,
      sparse_m,
      k = 2,
      nn_method_in = nn_method,
      nn_method_out = nn_method,
      ret_extra = TRUE
    )

    expect_equal(result$nnp, c(nnp2 = 1), info = nn_method)
    for (graph in list(result$nn_in, result$nn_out)) {
      expect_equal(dim(graph$idx), c(nrow(sparse_m), 2L), info = nn_method)
      expect_false(any(graph$idx == row(graph$idx)), info = nn_method)
    }
  }
})

test_that("nearest-neighbor metrics reject unusable raw matrices", {
  character_matrix <- matrix("x", nrow = 3, ncol = 1)
  empty_matrix <- matrix(numeric(), nrow = 0, ncol = 1)

  expect_error(
    nn_preservation(character_matrix, character_matrix, k = 1),
    "must be numeric"
  )
  expect_error(
    nn_preservation(empty_matrix, empty_matrix, k = 1),
    "at least one row and one column"
  )
})

test_that("cached self-excluded graphs reproduce raw-data values", {
  raw_res <- nn_preservation(
    m,
    n,
    k = c(2, 5),
    nn_method_in = "brute",
    nn_method_out = "brute",
    ret_extra = TRUE
  )

  expect_equal(
    nn_preservation(raw_res$nn_in, raw_res$nn_out, k = c(2, 5)),
    raw_res$nnp
  )
})

test_that("local radius correlation is one for preserved local scales", {
  x <- matrix(c(0, 1, 4, 10, 20), ncol = 1)

  expect_equal(
    local_radius_correlation(
      x,
      x,
      k = c(1, 2),
      nn_method_in = "brute",
      nn_method_out = "brute",
      method = "pearson"
    ),
    c(lrc1 = 1, lrc2 = 1)
  )

  cached <- local_radius_correlation(
    x,
    x * 2,
    k = 2,
    nn_method_in = "brute",
    nn_method_out = "brute",
    ret_extra = TRUE
  )

  expect_equal(cached$lrc, c(lrc2 = 1))
  expect_equal(
    local_radius_correlation(cached$nn_in, cached$nn_out, k = 2),
    cached$lrc
  )
  radii <- c(4, 3, 4, 9, 16)
  expect_equal(cached$scale_in, cbind(lrc2 = radii))
  expect_equal(cached$scale_out, cbind(lrc2 = 2 * radii))
})

test_that("local radius means use Euclidean distances unless a graph supplies them", {
  x <- cbind(c(0, 1, 4, 10, 20))
  y <- cbind(c(0, 2, 8, 11, 18))
  means <- function(input, output, ...) {
    local_radius_correlation(
      input,
      output,
      k = 2,
      statistic = "mean",
      nn_method_in = "brute",
      ret_extra = TRUE,
      ...
    )
  }

  raw <- means(x, y)
  din <- c(2.5, 2, 3.5, 7.5, 13)
  dout <- c(5, 4, 4.5, 5, 8.5)
  expect_equal(raw$scale_in, cbind(lrc2 = din))
  expect_equal(raw$scale_out, cbind(lrc2 = dout))
  expect_equal(raw$lrc, c(lrc2 = stats::cor(din, dout, method = "spearman")))

  squared <- means(x, y, metric_in = "sqeuclidean", metric_out = "sqeuclidean")
  expect_equal(squared$nn_in$dist, raw$nn_in$dist^2)
  expect_equal(squared$nn_out$dist, raw$nn_out$dist^2)
  expect_equal(squared$lrc, c(lrc2 = 0.7))

  cached <- means(
    squared$nn_in,
    squared$nn_out,
    metric_in = "euclidean",
    metric_out = "euclidean"
  )
  expect_identical(cached, squared)
  mixed <- means(squared$nn_in, y)
  expect_identical(mixed$scale_in, squared$scale_in)
  expect_identical(mixed$scale_out, raw$scale_out)
})

test_that("local radius correlation supports graph distances and statistics", {
  # fmt: skip
  idx <- matrix(
    c(
      2, 3,
      1, 3,
      2, 4,
      3, 2
    ),
    nrow = 4,
    byrow = TRUE
  )
  # fmt: skip
  dist_in <- matrix(
    c(
      1, 4,
      1, 2,
      2, 5,
      3, 8
    ),
    nrow = 4,
    byrow = TRUE
  )
  # fmt: skip
  dist_out <- matrix(
    c(
      2, 2,
      1, 3,
      4, 4,
      2, 6
    ),
    nrow = 4,
    byrow = TRUE
  )
  graph_in <- list(idx = idx, dist = dist_in)
  graph_out <- list(idx = idx, dist = dist_out)

  expect_equal(
    local_radius_correlation(
      graph_in,
      graph_out,
      k = 1,
      method = "pearson"
    ),
    c(lrc1 = unname(stats::cor(dist_in[, 1], dist_out[, 1])))
  )
  expect_equal(
    local_radius_correlation(
      graph_in,
      graph_out,
      k = 2,
      statistic = "mean",
      method = "pearson"
    ),
    c(
      lrc2 = unname(
        stats::cor(rowMeans(dist_in), rowMeans(dist_out))
      )
    )
  )
  expect_equal(
    local_radius_correlation(
      graph_in,
      graph_out,
      k = 1,
      method = "pearson",
      log = TRUE
    ),
    c(lrc1 = unname(stats::cor(log(dist_in[, 1]), log(dist_out[, 1]))))
  )
})

test_that("local radius correlation validates graph distances", {
  # fmt: skip
  idx <- matrix(
    c(
      2, 3,
      1, 3,
      1, 2
    ),
    nrow = 3,
    byrow = TRUE
  )
  graph <- list(idx = idx, dist = matrix(1, nrow = 3, ncol = 2))

  expect_error(
    local_radius_correlation(list(idx = idx), graph, k = 1),
    "dist"
  )
  expect_error(
    local_radius_correlation(
      list(idx = idx, dist = matrix(NA_real_, nrow = 3, ncol = 2)),
      graph,
      k = 1
    ),
    "finite distances"
  )
  expect_error(
    local_radius_correlation(
      list(idx = idx, dist = matrix(Inf, nrow = 3, ncol = 2)),
      graph,
      k = 1
    ),
    "finite distances"
  )
  expect_error(
    local_radius_correlation(
      list(idx = idx, dist = matrix("x", nrow = 3, ncol = 2)),
      graph,
      k = 1
    ),
    "numeric matrix"
  )
  expect_error(
    local_radius_correlation(
      list(idx = idx, dist = matrix(-1, nrow = 3, ncol = 2)),
      graph,
      k = 1
    ),
    "non-negative distances"
  )
  unsorted_dist <- matrix(c(2, 1, 1, 2, 1, 2), nrow = 3, byrow = TRUE)
  expect_error(
    local_radius_correlation(
      list(idx = idx, dist = unsorted_dist),
      graph,
      k = 2
    ),
    "non-decreasing"
  )
  expect_error(
    local_radius_correlation(
      list(idx = idx, dist = matrix(1, nrow = 2, ncol = 3)),
      graph,
      k = 1
    ),
    "matching dimensions"
  )
  expect_error(
    local_radius_correlation(graph, graph, k = 1, log = NA),
    "log must be TRUE or FALSE"
  )
  expect_error(
    local_radius_correlation(graph, graph, k = 1, ret_extra = NA),
    "ret_extra must be TRUE or FALSE"
  )
})

test_that("local radius correlation handles constant and zero radii", {
  # fmt: skip
  idx <- matrix(
    c(
      2, 3,
      1, 3,
      1, 2
    ),
    nrow = 3,
    byrow = TRUE
  )
  constant_graph <- list(idx = idx, dist = matrix(1, nrow = 3, ncol = 2))

  expect_equal(
    local_radius_correlation(constant_graph, constant_graph, k = 1),
    c(lrc1 = NA_real_)
  )

  x <- matrix(c(0, 0, 2, 5), ncol = 1)
  expect_equal(
    local_radius_correlation(
      x,
      x,
      k = 1,
      nn_method_in = "brute",
      nn_method_out = "brute"
    ),
    c(lrc1 = 1)
  )
  expect_error(
    local_radius_correlation(
      x,
      x,
      k = 1,
      log = TRUE,
      nn_method_in = "brute",
      nn_method_out = "brute"
    ),
    "positive"
  )
})

test_that("mutual neighbor correlation matches hand-computed counts", {
  # fmt: skip
  idx_in <- matrix(
    c(
      2, 3,
      1, 3,
      1, 4,
      3, 5,
      4, 2
    ),
    nrow = 5,
    byrow = TRUE
  )
  # fmt: skip
  idx_out <- matrix(
    c(
      2, 3,
      1, 3,
      2, 5,
      5, 1,
      4, 3
    ),
    nrow = 5,
    byrow = TRUE
  )
  graph_in <- list(idx = idx_in)
  graph_out <- list(idx = idx_out)

  res <- mutual_neighbor_correlation(
    graph_in,
    graph_out,
    k = c(1, 2),
    ret_extra = TRUE
  )

  s_in <- matrix(c(1, 1, 0, 0, 0, 2, 1, 2, 2, 1), nrow = 5)
  s_out <- matrix(c(1, 1, 0, 1, 1, 1, 2, 2, 1, 2), nrow = 5)
  colnames(s_in) <- c("mnc1", "mnc2")
  colnames(s_out) <- c("mnc1", "mnc2")

  expect_equal(res$mutual_neighbor_in, s_in)
  expect_equal(res$mutual_neighbor_out, s_out)
  expect_equal(
    res$mnc,
    c(
      mnc1 = unname(stats::cor(s_in[, 1], s_out[, 1])),
      mnc2 = unname(stats::cor(s_in[, 2], s_out[, 2]))
    )
  )
})

test_that("mutual neighbor correlation supports cached graphs and methods", {
  raw_res <- mutual_neighbor_correlation(
    m,
    n,
    k = c(2, 5),
    nn_method_in = "brute",
    nn_method_out = "brute",
    ret_extra = TRUE
  )

  expect_named(raw_res$mnc, c("mnc2", "mnc5"))
  expect_equal(
    mutual_neighbor_correlation(raw_res$nn_in, raw_res$nn_out, k = c(2, 5)),
    raw_res$mnc
  )

  expect_equal(
    mutual_neighbor_correlation(
      raw_res$nn_in,
      raw_res$nn_in,
      k = 2,
      method = "spearman"
    ),
    c(mnc2 = 1)
  )
})

test_that("mutual neighbor correlation handles constant count vectors", {
  # fmt: skip
  idx <- matrix(
    c(
      2, 3,
      1, 3,
      1, 2
    ),
    nrow = 3,
    byrow = TRUE
  )
  graph <- list(idx = idx)

  expect_equal(
    mutual_neighbor_correlation(graph, graph, k = 2),
    c(mnc2 = NA_real_)
  )
})

test_that("mutual neighbor correlation validates inputs", {
  # fmt: skip
  idx <- matrix(
    c(
      2, 3,
      1, 3,
      1, 2
    ),
    nrow = 3,
    byrow = TRUE
  )
  graph <- list(idx = idx)

  expect_error(
    mutual_neighbor_correlation(graph, graph, k = 0),
    "k must contain positive integers"
  )
  expect_error(
    mutual_neighbor_correlation(graph, graph, k = 1, method = "kendall"),
    "should be one of"
  )
  expect_error(
    mutual_neighbor_correlation(graph, graph, k = 1, ret_extra = NA),
    "ret_extra must be TRUE or FALSE"
  )
  expect_error(
    mutual_neighbor_correlation(
      graph,
      list(idx = matrix(c(2, 1), nrow = 2, byrow = TRUE)),
      k = 1
    ),
    "same number of rows"
  )
})

test_that("nearest-neighbor metrics reject graphs with different row counts", {
  graph3 <- list(
    idx = matrix(c(2, 1, 2), ncol = 1),
    dist = matrix(1, nrow = 3, ncol = 1)
  )
  graph4 <- list(
    idx = matrix(c(2, 1, 4, 3), ncol = 1),
    dist = matrix(1, nrow = 4, ncol = 1)
  )

  expect_error(
    nn_preservation(graph3, graph4, k = 1),
    "same number of rows"
  )
  expect_error(
    local_radius_correlation(graph3, graph4, k = 1),
    "same number of rows"
  )
})

test_that("old self-inclusive cached graphs are stripped with a warning", {
  old_graph <- rnndescent::brute_force_knn(m, k = 3, metric = "sqeuclidean")
  stripped_graph <- list(
    idx = old_graph$idx[, -1, drop = FALSE],
    dist = old_graph$dist[, -1, drop = FALSE]
  )

  expect_warning(
    res <- nn_preservation(old_graph, stripped_graph, k = 2, ret_extra = TRUE),
    "contains self-neighbors"
  )
  expect_equal(res$nnp, c(nnp2 = 1))
  expect_equal(res$nn_in$idx, stripped_graph$idx)
  expect_equal(res$nn_in$dist, stripped_graph$dist)
})

test_that("package-owned controls are rejected in nearest-neighbor arguments", {
  x <- matrix(c(0, 1, 3, 10), ncol = 1)
  base_args <- list(
    Xin = x,
    Xout = x,
    k = 1,
    nn_method_in = "brute",
    nn_method_out = "brute"
  )

  for (argument in c("nn_args_in", "nn_args_out")) {
    for (control in c(
      "X",
      "data",
      "k",
      "metric",
      "nn_method",
      "n_threads",
      "verbose",
      "obs"
    )) {
      call_args <- c(
        base_args,
        setNames(list(setNames(list(NULL), control)), argument)
      )
      expect_error(
        do.call(nn_preservation, call_args),
        paste0(argument, ".*'", control, "'")
      )
    }
  }
})

test_that("nearest-neighbor argument lists require unique nonempty names", {
  x <- matrix(c(0, 1, 3, 10), ncol = 1)
  base_args <- list(
    Xin = x,
    Xout = x,
    k = 1,
    nn_method_in = "brute",
    nn_method_out = "brute"
  )
  invalid_args <- list(
    list(1),
    structure(list(1), names = ""),
    list(use_alt_metric = FALSE, TRUE),
    structure(list(1), names = NA_character_),
    structure(
      list(FALSE, TRUE),
      names = c("use_alt_metric", "use_alt_metric")
    ),
    FALSE
  )

  for (argument in c("nn_args_in", "nn_args_out")) {
    for (value in invalid_args) {
      call_args <- c(base_args, setNames(list(value), argument))
      expect_error(do.call(nn_preservation, call_args), argument)
    }
  }

  expect_equal(do.call(nn_preservation, base_args), c(nnp1 = 1))
})

test_that("nearest-neighbor backend arguments pass through to the selected route", {
  x <- matrix(c(0, 1, 3, 10, 15, 21), ncol = 1)

  brute <- nn_preservation(
    x,
    x,
    k = 1,
    nn_method_in = "brute",
    nn_method_out = "brute",
    nn_args_in = list(use_alt_metric = FALSE),
    ret_extra = TRUE
  )
  expect_equal(ncol(brute$nn_in$idx), 1)

  set.seed(20260810)
  nnd <- nn_preservation(
    x,
    x,
    k = 1,
    nn_method_in = "nnd",
    nn_method_out = "brute",
    nn_args_in = list(n_iters = 1),
    ret_extra = TRUE
  )
  expect_equal(ncol(nnd$nn_in$idx), 1)

  wrong_backend_error <- tryCatch(
    nn_preservation(
      data.frame(label = letters[1:6]),
      x,
      k = 1,
      nn_method_in = "brute",
      nn_method_out = "brute",
      nn_args_out = list(n_iters = 1)
    ),
    error = identity
  )
  expect_s3_class(wrong_backend_error, "error")
  expect_match(
    conditionMessage(wrong_backend_error),
    "nn_args_out",
    fixed = TRUE
  )
})

test_that("invalid nearest-neighbor methods retain selector diagnostics", {
  x <- matrix(c(0, 1, 3, 10), ncol = 1)
  base_args <- list(
    Xin = x,
    Xout = x,
    k = 1,
    nn_method_in = "brute",
    nn_method_out = "brute"
  )

  for (method_argument in c("nn_method_in", "nn_method_out")) {
    call_args <- base_args
    call_args[[method_argument]] <- "unknown"
    method_error <- tryCatch(
      do.call(nn_preservation, call_args),
      error = identity
    )

    expect_s3_class(method_error, "error")
    expect_match(conditionMessage(method_error), "unknown method 'unknown'")
    expect_false(grepl("nn_args_", conditionMessage(method_error)))
  }
})

test_that("cached graphs validate then ignore nearest-neighbor arguments", {
  idx <- matrix(c(2, 1, 4, 3), ncol = 1)
  graph <- list(idx = idx)

  expect_error(
    nn_preservation(graph, graph, k = 1, nn_args_in = list(1)),
    "nn_args_in"
  )
  expect_error(
    nn_preservation(graph, graph, k = 1, nn_args_out = list(k = 1)),
    "nn_args_out.*'k'"
  )
  expect_equal(
    nn_preservation(
      graph,
      graph,
      k = 1,
      nn_args_in = list(n_iters = 0),
      nn_args_out = list(use_alt_metric = FALSE)
    ),
    c(nnp1 = 1)
  )
})

test_that("all nearest-neighbor graph metrics share argument-list validation", {
  idx <- matrix(c(2, 1, 4, 3), ncol = 1)
  graph <- list(idx = idx)
  distance_graph <- list(idx = idx, dist = matrix(1, nrow = 4, ncol = 1))

  expect_error(
    local_radius_correlation(
      distance_graph,
      distance_graph,
      k = 1,
      nn_args_out = list(metric = "cosine")
    ),
    "nn_args_out.*'metric'"
  )
  expect_error(
    mutual_neighbor_correlation(graph, graph, k = 1, nn_args_in = list(1)),
    "nn_args_in"
  )
})

test_that("nearest-neighbor metrics validate scalar logical controls", {
  x <- matrix(c(0, 1, 3, 10), ncol = 1)

  expect_error(
    nn_preservation(x, x, k = 1, is_transposed = NA),
    "is_transposed must be TRUE or FALSE"
  )
  expect_error(
    nn_preservation(x, x, k = 1, verbose = c(TRUE, FALSE)),
    "verbose must be TRUE or FALSE"
  )
  expect_error(
    nn_preservation(x, x, k = 1, ret_extra = 1),
    "ret_extra must be TRUE or FALSE"
  )
  expect_error(
    local_radius_correlation(x, x, k = 1, log = 1),
    "log must be TRUE or FALSE"
  )
  expect_error(
    local_radius_correlation(x, x, k = 1, verbose = NA),
    "verbose must be TRUE or FALSE"
  )
  expect_error(
    mutual_neighbor_correlation(x, x, k = 1, is_transposed = "no"),
    "is_transposed must be TRUE or FALSE"
  )
})

test_that("idx-only nearest-neighbor graphs are accepted", {
  named <- function(x, name) {
    names(x) <- name
    x
  }

  # fmt: skip
  idx <- matrix(
    c(
      2, 3,
      1, 3,
      1, 2
    ),
    nrow = 3,
    byrow = TRUE
  )
  graph <- list(idx = idx)

  expect_equal(nn_preservation(graph, graph, k = 1), named(1, "nnp1"))
})

test_that("nearest-neighbor preservation returns per-row values", {
  # fmt: skip
  idx <- matrix(
    c(
      3, 2, 4,
      3, 4, 1,
      1, 2, 4,
      3, 1, 2
    ),
    nrow = 4,
    byrow = TRUE
  )
  # fmt: skip
  ref_idx <- matrix(
    c(
      2, 3, 4,
      1, 3, 4,
      4, 1, 2,
      3, 2, 1
    ),
    nrow = 4,
    byrow = TRUE
  )

  res <- nn_preservation(
    list(idx = ref_idx),
    list(idx = idx),
    k = c(2, 1),
    ret_extra = TRUE
  )

  expect_equal(res$nnp, c(nnp2 = 0.625, nnp1 = 0.25))
  expect_equal(res$nnpv$nnp2, c(1, 0.5, 0.5, 0.5))
  expect_equal(res$nnpv$nnp1, c(0, 0, 0, 1))
})

test_that("nearest-neighbor preservation rejects duplicate indices", {
  # fmt: skip
  idx <- matrix(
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
  ref_idx <- matrix(
    c(
      3, 4, 2,
      3, 4, 1,
      2, 4, 1,
      2, 3, 1
    ),
    nrow = 4,
    byrow = TRUE
  )

  expect_error(
    nn_preservation(list(idx = idx), list(idx = ref_idx), k = 2),
    "duplicate indices"
  )
})

test_that("nearest-neighbor inputs are validated", {
  # fmt: skip
  idx <- matrix(
    c(
      2, 3,
      1, 3,
      1, 2
    ),
    nrow = 3,
    byrow = TRUE
  )
  graph <- list(idx = idx)

  expect_error(
    nn_preservation(graph, graph, k = 0),
    "k must contain positive integers"
  )
  expect_error(
    nn_preservation(graph, graph, k = 1.5),
    "k must contain positive integers"
  )
  expect_error(
    nn_preservation(graph, graph, k = c(1, 1)),
    "k must contain unique values"
  )
  expect_error(
    nn_preservation(graph, graph, k = 3),
    "non-self observations"
  )
  expect_error(
    nn_preservation(m[1:3, , drop = FALSE], n[1:3, , drop = FALSE], k = 3),
    "non-self observations"
  )
  expect_error(
    nn_preservation(list(idx = 1), graph, k = 1),
    "nearest-neighbor graph"
  )
  expect_error(
    nn_preservation(
      list(idx = matrix(as.character(idx), nrow = nrow(idx))),
      graph,
      k = 1
    ),
    "idx must be a numeric matrix"
  )
  expect_error(
    nn_preservation(list(idx = idx, dist = as.vector(idx)), graph, k = 1),
    "dist must be a matrix"
  )
  bad_idx <- idx[, 1, drop = FALSE]
  bad_idx[1, 1] <- NA_real_
  expect_error(
    nn_preservation(list(idx = bad_idx), graph, k = 1),
    "finite integer indices"
  )
  bad_idx <- idx[, 1, drop = FALSE]
  bad_idx[1, 1] <- 4
  expect_error(
    nn_preservation(list(idx = bad_idx), graph, k = 1),
    "between 1 and the number of graph rows"
  )
  short_idx <- matrix(c(2, 1, 4, 3), ncol = 1)
  expect_error(
    nn_preservation(list(idx = short_idx), list(idx = short_idx), k = 2),
    "at least 2 non-self neighbors"
  )
  self_only_graph <- list(idx = matrix(1:3, ncol = 1))
  expect_warning(
    expect_error(
      nn_preservation(self_only_graph, graph, k = 1),
      "at least 1 non-self neighbors"
    ),
    "contains self-neighbors"
  )
  expect_error(
    nn_preservation(
      list(idx = idx, dist = idx[1, , drop = FALSE]),
      graph,
      k = 1
    ),
    "matching dimensions"
  )
})

test_that("search width is independent of smaller scoring cutoffs", {
  set.seed(345)
  x <- matrix(rnorm(1000), 500, 2)
  set.seed(451)
  wide <- nn_preservation(
    x,
    x,
    k = c(1, 30),
    nn_method_in = "nnd",
    ret_extra = TRUE
  )
  set.seed(451)
  narrow <- nn_preservation(x, x, k = 1, nn_method_in = "nnd", ret_extra = TRUE)
  expect_identical(narrow$nnp, wide$nnp[1])
  expect_identical(narrow$nn_in$idx, wide$nn_in$idx[, 1, drop = FALSE])
  expect_gt(narrow$nnp, 0.95)
  for (fun in list(
    nn_preservation,
    local_radius_correlation,
    mutual_neighbor_correlation
  )) {
    set.seed(451)
    res <- fun(
      x,
      x,
      k = 1,
      nn_method_in = "nnd",
      min_search_k = 1,
      ret_extra = TRUE
    )
    set.seed(451)
    ref <- rnndescent::nnd_knn(x, k = 2, metric = "sqeuclidean")
    expected <- ifelse(
      ref$idx[, 1] == seq_len(nrow(x)),
      ref$idx[, 2],
      ref$idx[, 1]
    )
    expect_equal(as.vector(res$nn_in$idx), expected)
    expect_error(fun(x, x, min_search_k = 0), "min_search_k")
    set.seed(451)
    reversed <- fun(
      wide$nn_in,
      x,
      k = 1,
      nn_method_out = "nnd",
      ret_extra = TRUE
    )
    expect_identical(reversed$nn_out$idx, narrow$nn_in$idx)
  }
  set.seed(451)
  fit <- local_procrustes(x, x, k = 1, nn_method_in = "nnd", ret_extra = TRUE)
  expect_equal(fit$nn_in$idx, narrow$nn_in$idx)
})

test_that("explicit initial graphs keep their search width", {
  x <- matrix(seq_len(48))
  init <- rnndescent::brute_force_knn(x, k = 3, metric = "sqeuclidean")
  for (seed_graph in list(init, init$idx)) {
    args <- list(init = seed_graph, n_iters = 0)
    res <- nn_preservation(x, x, k = 2, nn_args_in = args, ret_extra = TRUE)
    expect_equal(res$nn_in$idx, res$nn_out$idx)
  }
})

test_that("overlap preserves mixed graph storage and ordered cutoffs", {
  x <- list(idx = rbind(c(2L, 3L), c(3L, 4L), c(4L, 1L), c(1L, 2L)))
  y <- list(idx = rbind(c(2, 4), c(4, 3), c(4, 1), c(2, 3)))
  result <- nn_preservation(x, y, k = c(2, 1), ret_extra = TRUE)
  expect_identical(result$nn_in, x)
  expect_identical(result$nn_out, y)
  expect_identical(result$nnpv$nnp2, c(0.5, 1, 1, 0.5))
  expect_identical(result$nnpv$nnp1, c(1, 0, 1, 0))
  expect_identical(
    nn_preservation(y, x, k = c(2, 1), n_threads = 2),
    result$nnp
  )
})

test_that("self-free graphs keep metadata and validate beyond the scored prefix", {
  idx <- rbind(c(2L, 3L), c(3L, 1L), c(1L, 2L))
  graph <- list(
    idx = idx,
    dist = matrix(rep(1:2, each = 3), 3),
    metric = "euclidean"
  )
  colnames(graph$idx) <- colnames(graph$dist) <- c("first", "second")
  for (k in 1:2) {
    res <- prepare_supplied_nn_graph(graph, k, require_dist = TRUE)
    expect_identical(res$idx, idx[, seq_len(k), drop = FALSE])
    expect_identical(res$dist, unname(graph$dist[, seq_len(k), drop = FALSE]))
    expect_identical(res$metric, graph$metric)
  }
  graph$dist[2, 2] <- 0
  expect_error(
    prepare_supplied_nn_graph(graph, 1, require_dist = TRUE),
    "non-decreasing"
  )
  graph$idx[2, 2] <- 3
  expect_error(prepare_supplied_nn_graph(graph, 1), "duplicate")
})

test_that("graph checks include every column and preserve diagnostic order", {
  idx <- rbind(c(2L, 3L, 4L), c(3L, 4L, 1L), c(4L, 1L, 2L), c(1L, 2L, 3L))
  reference <- list(idx = idx)
  score <- function(graph) nn_preservation(reference, graph, k = 1)
  for (type in c("integer", "double")) {
    storage.mode(idx) <- type
    graph <- list(idx = idx)
    graph$idx[4, 3] <- 4L
    expect_warning(
      result <- nn_preservation(reference, graph, k = 1, ret_extra = TRUE),
      "Xout contains self-neighbors"
    )
    expect_identical(result$nn_out$idx, idx[, 1, drop = FALSE])

    # Each new error takes priority over the earlier rows' errors.
    graph$idx[1, 3] <- idx[1, 1]
    expect_error(score(graph), "Xout idx must not contain duplicate")
    graph$idx[2, 3] <- 0L
    expect_error(score(graph), "Xout idx values must be between")
    graph$idx[3, 3] <- NA_integer_
    expect_error(score(graph), "Xout idx must contain finite integer indices")
  }
  graph <- reference
  for (value in c(1.5, Inf, NaN)) {
    graph$idx[4, 3] <- value
    expect_error(score(graph), "Xout idx must contain finite integer indices")
  }
  graph$idx[4, 3] <- 1e100
  expect_error(score(graph), "Xout idx values must be between")
})
