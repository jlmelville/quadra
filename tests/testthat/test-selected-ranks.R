test_that("selected ranks and saved references match full profiles", {
  x <- as.matrix(iris[, 1:4])
  rownames(x) <- paste0("flower", seq_len(nrow(x)))
  maps <- list(
    petals = x[, 3:4],
    projected = prcomp(x)$x[, 1:2],
    width = x[, 2, drop = FALSE],
    input = x
  )
  k <- c(15, 1, 5)
  rows <- 130:11
  full <- exact_rank_profiles(x, maps, k, mrre = TRUE, query_rows = rows)
  expected <- lapply(full, function(p) {
    p[c("continuity", "curve", "mrre_input", "retained")]
  })
  ref <- rank_neighbors(x, 20, rows, n_threads = 2)
  expect_identical(ref$query_rows, rows)
  expect_identical(ref$n_obs, nrow(x))
  expect_identical(ref, rank_neighbors(x, 20, rows))
  expect_identical(
    selected_rank_profiles(ref, maps, k, mrre = TRUE, n_threads = 3),
    expected
  )
  expect_identical(
    selected_rank_profiles(x, maps, k, mrre = TRUE, query_rows = rows),
    expected
  )
  expect_identical(
    selected_rank_profiles(ref, maps[1], k)[[1]],
    expected[[1]][c("continuity", "curve", "retained")]
  )
})

test_that("printing saved ranks summarizes the queries without listing indices", {
  one <- rank_neighbors(cbind(1:7), k = 1, query_rows = 4)
  expect_match(
    capture.output(print(one)),
    "1 of 7 observations queried, max k = 1$"
  )

  ref <- rank_neighbors(cbind(1:1000), k = c(15, 2), query_rows = 500:1)
  output <- capture.output(result <- withVisible(print(ref)))
  expect_length(output, 1L)
  expect_match(output, "500 of 1000 observations queried, max k = 15$")
  expect_false(result$visible)
  expect_identical(result$value, ref)
})

test_that("equal distances and zero-distance duplicates honor global row order", {
  # Distinct squared distances from the first point round to the same
  # Euclidean distance. The earlier row must win the tie.
  i <- seq_len(257)
  x <- cbind(i %% 7, i %% 11)
  y <- cbind(c(0, 1, 1, 4:257), c(0, 2^-26, rep(0, 255)))
  expect_identical(rank_neighbors(y, 1, 1)$neighbors[1, 1], 2L)
  maps <- list(rounded = y, tied = x[rev(i), ], collapsed = matrix(0, 257, 2))
  for (rows in list(1L, 64:1, rev(i))) {
    k <- c(1, 5, 65)
    expected <- exact_rank_profiles(x, maps, k, TRUE, rows)
    actual <- selected_rank_profiles(x, maps, k, TRUE, rows, n_threads = 2)
    for (m in names(maps)) {
      expect_identical(actual[[m]], expected[[m]][names(actual[[m]])])
    }
  }
})

test_that("supplied graphs select neighbors in the given order", {
  x <- cbind(c(0, 1, 3, 7, 10, 12, 15))
  rownames(x) <- letters[1:7]
  idx <- rank_neighbors(x, 3)$neighbors
  maps <- list(as.data.frame(x))
  rows <- c(7L, 3L)
  expected <- selected_rank_profiles(x, maps, 2, TRUE, rows)
  graph <- list(idx = cbind(seq_len(7), idx))
  expect_warning(
    ref <- rank_neighbors(graph, 3, rows),
    "self-neighbors"
  )
  expect_identical(selected_rank_profiles(ref, maps, 2, TRUE), expected)
  changed <- selected_rank_profiles(
    list(idx = idx[, c(3, 2, 1)]),
    maps,
    2,
    TRUE,
    rows
  )
  expect_identical(as.vector(changed[[1]]$retained), c(1L, 1L))
  expect_true(all(changed[[1]]$continuity < 1))
  expect_true(all(changed[[1]]$mrre_input > 0))
})

test_that("selected profiles validate query, reference and thread controls", {
  x <- cbind(1:9)
  ref <- rank_neighbors(x, 2, c(5, 1))
  expect_error(rank_neighbors(x, 5), "half")
  expect_error(rank_neighbors(x, 2, c(2, 2)), "unique")
  expect_error(rank_neighbors(x, 1, n_threads = 1.5), "n_threads")
  expect_error(rank_neighbors(list(idx = matrix(1, 9, 2)), 2), "duplicate")
  expect_error(selected_rank_profiles(ref, list(x), 3), "too few")
  expect_error(
    selected_rank_profiles(ref, list(x), 1, query_rows = 2),
    "query_rows"
  )
  expect_error(
    selected_rank_profiles(ref, list(x), 1, n_threads = -1),
    "n_threads"
  )
  expect_error(selected_rank_profiles(ref, list(x[-1, ]), 1), "same rows")
  expect_error(selected_rank_profiles(ref, list(x), 1, mrre = NA), "mrre")
  ref$neighbors[1, 1] <- 5L
  expect_error(selected_rank_profiles(ref, list(x), 1), "non-self")
})

test_that("overflow on an unselected point fails even in parallel", {
  x <- cbind(1:300, 0)
  bad <- x
  bad[300, 1] <- 1e200
  expect_error(
    rank_neighbors(bad, 1, 1:256, n_threads = 2),
    "Nonfinite computed"
  )
  ref <- rank_neighbors(x, 1, 1:256)
  expect_error(
    selected_rank_profiles(ref, list(bad), 1, n_threads = 2),
    "Nonfinite computed"
  )
})

test_that("wide neighborhoods preserve the full ranking on a query subset", {
  i <- seq_len(1601)
  x <- cbind(i %% 23, i)
  maps <- list(cbind(i %% 37))
  rows <- c(1000, 1, 1500, 3, 5, 200, 11, 12)
  k <- c(769, 1)
  full <- exact_rank_profiles(x, maps, k, TRUE, rows)[[1]]
  selected <- selected_rank_profiles(x, maps, k, TRUE, rows, n_threads = 2)[[1]]
  expect_identical(selected, full[names(selected)])
})
