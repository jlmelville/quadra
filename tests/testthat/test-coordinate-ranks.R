test_that("row-wise coordinate ranks reproduce dense profiles and their tie order", {
  # Repeated coordinates and tied distances exercise both kinds of ties.
  x <- cbind(c(0, 1, -1, 2, 0, 3, 4), c(0, 0, 0, 1, 0, 2, 1)) + 1e12
  rownames(x) <- letters[seq_len(nrow(x))]
  y <- cbind(as.integer(c(2, 0, 1, 3, 2, 1, 4)))
  ks <- c(3, 1)
  for (rows in list(seq_len(nrow(x)), c(5, 3, 1, 2, 4, 7, 6))) {
    input <- x[rows, , drop = FALSE]
    maps <- list(projected = y[rows, , drop = FALSE], identity = input)
    result <- exact_rank_profiles(input, maps, ks)
    expect_identical(names(result), names(maps))
    for (m in names(maps)) {
      din <- as.matrix(dist(input))
      dout <- as.matrix(dist(maps[[m]]))
      expected <- c(
        pointwise_rank_preservation(din, dout, ks),
        pointwise_rnx(din, dout, ks)
      )
      counts <- vapply(
        ks,
        function(k) {
          vapply(
            seq_len(nrow(input)),
            function(i) {
              others <- seq_len(nrow(input))[-i]
              a <- head(others[order(din[i, others], others)], k)
              b <- head(others[order(dout[i, others], others)], k)
              sum(a %in% b)
            },
            integer(1)
          )
        },
        integer(nrow(input))
      )
      dimnames(counts) <- list(rownames(input), paste0("k", ks))
      expect_identical(result[[m]]$retained, counts)
      expect_equal(result[[m]][names(expected)], expected)
    }
  }
})

test_that("coordinate profiles use all dimensions and reject incompatible inputs", {
  x <- as.matrix(iris[1:12, 1:4])
  result <- exact_rank_profiles(x, list(iris[1:12, ]), 3)[[1]]
  expect_equal(as.numeric(result$auc), rep(1, nrow(x)))
  expect_error(exact_rank_profiles(x, list(), 1), "nonempty list")
  expect_error(exact_rank_profiles(x, list(x[-1, ]), 1), "same rows")
  expect_error(exact_rank_profiles(x, list(x), 6), "less than half")
  expect_error(exact_rank_profiles(x, list(x * Inf), 1), "finite")
  expect_error(exact_rank_profiles(x, list(x * 1e200), 1), "Nonfinite computed")
})

test_that("directional MRRE matches a direct calculation with first ties", {
  x <- cbind(c(0, 0, 1, 3, 4, 6, 9, 10, 8))
  rownames(x) <- letters[seq_len(nrow(x))]
  y <- cbind(c(0, 1, 0, 6, 3, 8, 9, 10, 4))
  ks <- c(4, 1, 3)
  maps <- list(moved = y, identity = x)
  profiles <- exact_rank_profiles(x, maps, ks, mrre = TRUE)
  baseline <- exact_rank_profiles(x, maps, ks)
  din <- as.matrix(dist(x))
  dout <- as.matrix(dist(y))

  direct <- function(a, b, k) {
    r <- seq_len(k)
    divisor <- sum((nrow(a) - 2 * r) / r)
    vapply(
      seq_len(nrow(a)),
      function(i) {
        ra <- rank(a[i, -i], ties.method = "first")
        rb <- rank(b[i, -i], ties.method = "first")
        sum(abs(rb[order(ra)[r]] - r) / r) / divisor
      },
      numeric(1)
    )
  }
  for (m in names(maps)) {
    expect_identical(profiles[[m]][names(baseline[[m]])], baseline[[m]])
    for (field in c("mrre_input", "mrre_output")) {
      expect_identical(
        dimnames(profiles[[m]][[field]]),
        dimnames(baseline[[m]]$continuity)
      )
    }
  }
  for (j in seq_along(ks)) {
    expect_equal(
      unname(profiles$moved$mrre_input[, j]),
      direct(din, dout, ks[j])
    )
    expect_equal(
      unname(profiles$moved$mrre_output[, j]),
      direct(dout, din, ks[j])
    )
  }
  expect_true(all(profiles$identity$mrre_input == 0))
  expect_true(all(profiles$identity$mrre_output == 0))
  expect_error(exact_rank_profiles(x, maps, ks, mrre = NA), "TRUE or FALSE")
})

test_that("MRRE uses reverse-order normalization without clipping", {
  x <- cbind(0:8)
  maps <- list(reversed = cbind(c(0, 8:1)), moved = cbind(c(0, 8:6, 1, 5:2)))
  p <- exact_rank_profiles(x, maps, 4, mrre = TRUE)
  expect_equal(p$reversed$mrre_input[[1]], 1)
  expect_equal(p$reversed$mrre_output[[1]], 1)
  expect_gt(p$moved$mrre_input[1, 1], 1)
})

test_that("selected queries reproduce full-pool profiles in requested order", {
  x <- cbind(c(0, 0, 1, 3, 4, 6, 9, 10, 8))
  rownames(x) <- letters[seq_len(nrow(x))]
  maps <- list(
    permuted = x[c(6, 2, 3, 5, 7, 1, 8, 4, 9), , drop = FALSE],
    identity = x
  )
  for (mrre in c(FALSE, TRUE)) {
    full <- exact_rank_profiles(x, maps, c(4, 1), mrre)
    for (rows in list(9L, c(7L, 2L, 1L))) {
      spot <- exact_rank_profiles(x, maps, c(4, 1), mrre, query_rows = rows)
      expected <- lapply(full, function(p) {
        lapply(p, function(score) {
          if (is.matrix(score)) score[rows, , drop = FALSE] else score[rows]
        })
      })
      expect_identical(spot, expected)
    }
  }
})

test_that("edges give the directed union once with full ranks and distances", {
  x <- cbind(0:6)
  y <- cbind(c(0, 3, 1, 5, 2, 4, 6))
  p <- exact_rank_profiles(x, list(y), c(3, 1), query_rows = 1, edges = TRUE)
  expect_identical(
    p[[1]]$edges,
    data.frame(
      query = rep(1L, 4),
      neighbor = 2:5,
      rank_in = 1:4,
      rank_out = c(3L, 1L, 5L, 2L),
      distance_in = as.double(1:4),
      distance_out = c(3, 1, 5, 2)
    )
  )
  expect_error(exact_rank_profiles(x, list(y), 1, edges = NA), "edges")
})

test_that("edges reconstruct each query's rank scores across cutoffs and ties", {
  x <- cbind(c(0, 0, 1, -1, 2, 2, 3), c(0, 0, 0, 0, 1, 1, 2))
  rownames(x) <- letters[1:7]
  maps <- list(moved = cbind(c(0, 2, 4, 3, 1, 0, 0)), same = x)
  rows <- c(6L, 1L, 4L)
  ks <- c(2, 3, 1)
  n <- nrow(x)
  din <- as.matrix(dist(x))
  plain <- exact_rank_profiles(x, maps, ks, mrre = TRUE, query_rows = rows)
  result <- exact_rank_profiles(
    x,
    maps,
    ks,
    mrre = TRUE,
    query_rows = rows,
    edges = TRUE
  )
  for (m in names(maps)) {
    p <- result[[m]]
    expect_null(plain[[m]]$edges)
    expect_identical(p[names(plain[[m]])], plain[[m]])
    e <- p$edges
    expect_identical(unique(e$query), rows)
    dout <- as.matrix(dist(maps[[m]]))
    ij <- cbind(e$query, e$neighbor)
    expect_equal(e$distance_in, din[ij])
    expect_equal(e$distance_out, dout[ij])
    for (i in seq_along(rows)) {
      part <- e[e$query == rows[i], ]
      others <- seq_len(n)[-rows[i]]
      ri <- rank(din[rows[i], others], ties.method = "first")
      ro <- rank(dout[rows[i], others], ties.method = "first")
      keep <- ri <= max(ks) | ro <= max(ks)
      expect_identical(part$neighbor, others[keep])
      expect_identical(part$rank_in, unname(ri[keep]))
      expect_identical(part$rank_out, unname(ro[keep]))

      a <- part$rank_in
      b <- part$rank_out
      for (j in seq_along(ks)) {
        k <- ks[j]
        retained <- sum(a <= k & b <= k)
        scale <- k * (2 * n - 3 * k - 1)
        lost <- sum(b[a <= k & b > k] - k)
        gained <- sum(a[b <= k & a > k] - k)
        expect_equal(p$retained[i, j], retained)
        expect_equal(p$curve[i, j], ((n - 1) * retained / k - k) / (n - 1 - k))
        expect_equal(p$continuity[i, j], 1 - 2 * lost / scale)
        expect_equal(p$trustworthiness[i, j], 1 - 2 * gained / scale)
        r <- seq_len(k)
        divisor <- sum((n - 2 * r) / r)
        err <- abs(a - b)
        expect_equal(p$mrre_input[i, j], sum((err / a)[a <= k]) / divisor)
        expect_equal(p$mrre_output[i, j], sum((err / b)[b <= k]) / divisor)
      }
    }
  }
})

test_that("query rows must be unique positions within the reference", {
  x <- cbind(1:9)
  for (rows in list(
    0,
    -1,
    1.5,
    NA_integer_,
    integer(),
    10,
    c(1, 1),
    TRUE,
    "1",
    cbind(1, 2)
  )) {
    expect_error(
      exact_rank_profiles(x, list(x), 1, query_rows = rows),
      "query_rows"
    )
  }
})
