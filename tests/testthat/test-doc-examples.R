test_that("metric examples run and the Iris scores match the README", {
  iris_x <- as.matrix(iris[, -5])
  iris_pca2 <- stats::prcomp(iris_x, rank. = 2, scale. = FALSE, retx = TRUE)$x

  set.seed(42)
  expect_length(
    random_triplet_accuracy(iris_x, iris_pca2, n_triplets = 1),
    1
  )
  expect_length(
    random_pair_distance_correlation(iris_x, iris_pca2, n_pairs = 20),
    1
  )
  expect_length(
    random_pair_distance_correlation(
      iris_x,
      iris_pca2,
      n_pairs = 20,
      method = "spearman"
    ),
    1
  )
  expect_length(
    random_pair_distance_emd(iris_x, iris_pca2, n_pairs = 20),
    1
  )
  expect_length(
    random_pair_distance_stress(iris_x, iris_pca2, n_pairs = 20),
    1
  )

  nnp <- nn_preservation(
    iris_x,
    iris_pca2,
    k = c(5, 15),
    nn_method_in = "brute",
    nn_method_out = "brute"
  )
  expect_equal(round(nnp, 2), c(nnp5 = 0.64, nnp15 = 0.80))

  mnc <- mutual_neighbor_correlation(
    iris_x,
    iris_pca2,
    k = c(5, 15),
    nn_method_in = "brute",
    nn_method_out = "brute"
  )
  expect_named(mnc, c("mnc5", "mnc15"))

  din <- as.matrix(stats::dist(iris_x))
  dout <- as.matrix(stats::dist(iris_pca2))
  expect_length(nbr_pres(din, dout, k = 5), nrow(iris_x))
  expect_length(rnx_auc(din, dout), 1)
  expect_named(rnx_curve(din, dout, k = c(5, 15)), c("rnx5", "rnx15"))
  expect_named(
    trustworthiness(din, dout, k = c(5, 15)),
    c("trustworthiness5", "trustworthiness15")
  )
})

test_that("the README compares both PCA maps on the same Iris samples", {
  iris_x <- as.matrix(iris[, -5])
  iris_pca <- stats::prcomp(iris_x, rank. = 2)$x
  iris_scaled <- stats::prcomp(iris_x, scale. = TRUE, rank. = 2)$x
  set.seed(42)
  triplets <- sample_triplets(nrow(iris_x), n_triplets = 10)
  pairs <- sample_pairs(nrow(iris_x), n_pairs = 1000)

  score_map <- function(map) {
    c(
      nn_preservation(iris_x, map, k = 5, nn_method_in = "brute"),
      triplet = random_triplet_accuracy(iris_x, map, triplets = triplets),
      stress = random_pair_distance_stress(iris_x, map, pairs = pairs)
    )
  }
  scores <- rbind(
    pca = score_map(iris_pca),
    scaled_pca = score_map(iris_scaled)
  )

  expect_gt(scores["pca", "nnp5"], scores["scaled_pca", "nnp5"])
  expect_gt(scores["pca", "triplet"], scores["scaled_pca", "triplet"])
  expect_lt(scores["pca", "stress"], scores["scaled_pca", "stress"])
})
