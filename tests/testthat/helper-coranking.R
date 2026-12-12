# Small, independent R references for testing the streamed rank calculations.
# Entry (i, j) counts neighbors ranked i in the input and j in the map,
# excluding self (Lee and Verleysen, 2009).
coranking_matrix <- function(din, dout) {
  validate_distance_matrix_pair(din, dout)
  n <- nrow(din)
  crm <- matrix(0, nrow = n - 1L, ncol = n - 1L)
  for (i in seq_len(nrow(din))) {
    rin <- rank(din[i, -i], ties.method = "first")
    rout <- rank(dout[i, -i], ties.method = "first")
    for (j in seq_along(rin)) {
      crm[rin[j], rout[j]] <- crm[rin[j], rout[j]] + 1
    }
  }
  crm
}

# Weight each neighborhood size by 1/k (Lee et al., 2015).
rnx_auc_crm <- function(crm) {
  n_ranks <- nrow(crm)
  if (n_ranks < 2L) {
    return(NA_real_)
  }
  k <- seq_len(n_ranks - 1L)
  top_left <- diag(cumulative_top_left_sums(crm))[k]
  qnx <- top_left / (k * (n_ranks + 1L))
  rnx <- ((qnx * n_ranks) - k) / (n_ranks - k)
  sum(rnx / k) / sum(1 / k)
}

cumulative_top_left_sums <- function(crm) {
  sums <- crm + 0
  nr <- nrow(sums)
  nc <- ncol(sums)

  if (nc > 1L) {
    for (j in 2:nc) {
      sums[, j] <- sums[, j] + sums[, j - 1L]
    }
  }
  if (nr > 1L) {
    for (i in 2:nr) {
      sums[i, ] <- sums[i, ] + sums[i - 1L, ]
    }
  }
  sums
}

# Subtract chance agreement and rescale to a maximum of one.
rnx_crm <- function(crm, k) {
  n_ranks <- nrow(crm)
  ((qnx_crm(crm, k) * n_ranks) - k) / (n_ranks - k)
}

# The upper left k by k block counts shared neighbors.
qnx_crm <- function(crm, k) {
  n_obs <- nrow(crm) + 1L
  sum(crm[1:k, 1:k]) / (k * n_obs)
}

distance2_matrix <- function(X) {
  X <- as.matrix(X)
  D2 <- rowSums(X * X)
  D2 <- D2 + sweep(-2 * X %*% t(X), 2, -t(D2))
  D2[D2 < 0] <- 0
  D2
}

distance_matrix <- function(X) {
  sqrt(distance2_matrix(X))
}
