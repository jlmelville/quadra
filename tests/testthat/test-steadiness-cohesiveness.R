test_that("SNC computes reciprocal mean shared-neighbor similarities between groups", {
  sim <- rbind(c(0, .4, .3), c(.4, 0, .7), c(.3, .7, 0))
  sizes <- c(2, 1)
  result <- snc_group_distances(sim, c(1L, 1L, 2L), outer(sizes, sizes))
  expect_equal(unname(result[1, 2]), 1 / (.5 + .1))
  expect_equal(unname(result[2, 1]), 1 / (.5 + .1))
})

test_that("merging and splitting groups penalize opposite directions", {
  skip_if_not_installed("dbscan")
  skip_if_not_installed("Matrix")
  set.seed(450)
  clouds <- replicate(3, matrix(rnorm(160, sd = .45), 80, 2), simplify = FALSE)
  layout <- function(centers) {
    do.call(rbind, Map(function(z, v) sweep(z, 2, v, "+"), clouds, centers))
  }
  separate <- layout(list(c(-4, 0), c(4, 0), c(0, 7)))
  merged <- layout(list(c(-.1, 0), c(.1, 0), c(0, 7)))
  set.seed(451)
  merge <- steadiness_cohesiveness(separate, merged, ret_extra = TRUE)
  set.seed(451)
  expect_identical(steadiness_cohesiveness(separate, merged), merge$scores)
  expect_lt(merge$scores["steadiness"], merge$scores["cohesiveness"])
  set.seed(451)
  split <- steadiness_cohesiveness(merged, separate)
  expect_lt(split["cohesiveness"], split["steadiness"])
  expect_identical(nrow(merge$pointwise), nrow(separate))
  expect_true(all(is.finite(as.matrix(merge$pointwise))))
  expect_true(all(steadiness_cohesiveness(separate, separate) == 1))
  expect_error(
    steadiness_cohesiveness(separate, merged, k = 1),
    "increase k|Increase k"
  )
})

test_that("coverage distinguishes a missed point from a skipped direction", {
  skip_if_not_installed("dbscan")
  skip_if_not_installed("Matrix")
  x <- as.matrix(iris[, -5])
  same <- steadiness_cohesiveness(x, x, ret_extra = TRUE)
  expect_true(all(is.na(same$coverage)))
  set.seed(451)
  result <- steadiness_cohesiveness(x, x[, 1:2], n_iter = 1, ret_extra = TRUE)
  expect_identical(names(result$coverage), names(result$pointwise))
  for (key in names(result$coverage)) {
    count <- result$coverage[[key]]
    expect_type(count, "integer")
    expect_setequal(count, 0:1)
    expect_true(all(result$pointwise[[key]][count == 0] == 1))
  }
})

test_that("walk membership counts every group and partner losses average repeated events", {
  # Only row 1 can start a walk. It always reaches rows 2:4, each a singleton
  # in the opposite space. Row 4 has no loss and row 5 is never visited.
  from <- list(
    neighbors = matrix(2:4, 5, 3, byrow = TRUE),
    probability = matrix(c(1, 0, 0, 0, 0), 5, 3),
    similarity = matrix(0, 5, 5)
  )
  from$similarity[1, 2:3] <- from$similarity[2:3, 1] <- 1
  from$similarity[2, 3] <- from$similarity[3, 2] <- 0.5
  to <- list(similarity = matrix(0, 5, 5))
  to$similarity[1, 3] <- to$similarity[3, 1] <- 1
  result <- snc_direction(from, to, 10 - 1 / 1.1, 2L, TRUE)
  # Pairs (1, 2) and (2, 3) contribute 1 and 11/12, respectively.
  expect_equal(result$score, 1 - 23 / 24)
  expect_equal(result$loss, c(12 / 23, 1, 11 / 23, 0, 0))
  expect_identical(result$coverage, c(2L, 2L, 2L, 2L, 0L))
})
