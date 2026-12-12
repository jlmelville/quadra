# Neighborhood Retrieval Metrics

#' Neighborhood Preservation Between Distance Matrices
#'
#' Returns the overlap between the `k`-neighborhoods defined by two distance
#' matrices, separately for each observation.
#'
#' Diagonal entries are excluded; off-diagonal entries must be finite. Ties at
#' the `k`th distance are included, with each score capped at 1.
#' A collapsed output can therefore score 1. Inspect output-distance magnitudes
#' or coordinate spread alongside neighborhood scores when distances are tied.
#'
#' @section Scaling:
#' Supply two dense `N` by `N` distance matrices. For large datasets, use
#' [nn_preservation()] or [nbr_pres_knn()] to score overlap from neighbor
#' lists. The graph functions use the stored order to resolve boundary ties.
#' @param din Reference distance matrix.
#' @param dout Distance matrix to compare with `din`.
#' @param k Neighborhood size.
#' @return Per-observation neighborhood overlap in `[0, 1]`.
#' @references Chen and Buja (2009) count the neighbors shared by two
#' neighborhoods and divide by the neighborhood size.
#' \doi{10.1198/jasa.2009.0111}
#' @seealso [pointwise_rank_preservation()] for rank penalties per observation.
#' @export
nbr_pres <- function(din, dout, k) {
  validate_distance_matrix_pair(din, dout)
  k <- validate_positive_integer(k, "k")
  max_k <- ncol(din) - 1L
  if (k > max_k) {
    stop(
      "k cannot be larger than the number of non-self observations",
      call. = FALSE
    )
  }
  preservations <- vector(mode = "numeric", length = nrow(din))
  for (i in seq_len(nrow(din))) {
    di <- din[i, ]
    dj <- dout[i, ]
    di[i] <- Inf
    dj[i] <- Inf
    preservations[i] <- neighbor_preservation_for_row(di, dj, k)
  }
  preservations
}


#' Neighborhood Preservation Between Nearest Neighbor Matrices
#'
#' Returns the overlap between reference and comparison nearest-neighbor
#' matrices, separately for each observation.
#'
#' Rows contain distinct one-based indices in nearest-first order. Self-indices
#' are removed, so self-inclusive matrices need at least `k + 1` columns.
#' Supplied order resolves ties.
#'
#' @section Scaling:
#' With `k` stored neighbors per observation, each input uses `N * k` indices.
#' Reuse these lists across comparisons to avoid rebuilding neighbor graphs.
#' @param kin Reference nearest-neighbor index matrix, with observations in rows
#'   and neighbors in nearest-first order.
#' @param kout Nearest-neighbor index matrix to compare with `kin`.
#' @param k Neighborhood size.
#' @param n_threads Maximum number of threads to use. `0` or `1` runs
#'   serially.
#' @return Per-observation neighborhood overlap in `[0, 1]`.
#' @inherit nbr_pres references
#' @seealso [nn_preservation()] for computing the graphs from coordinates.
#' @export
nbr_pres_knn <- function(kin, kout, k = ncol(kin), n_threads = 0) {
  if (!methods::is(kin, "matrix")) {
    stop("kin must be a matrix", call. = FALSE)
  }
  if (!methods::is(kout, "matrix")) {
    stop("kout must be a matrix", call. = FALSE)
  }
  if (nrow(kin) != nrow(kout)) {
    stop("kin and kout must have the same number of rows", call. = FALSE)
  }
  k <- validate_positive_integer(k, "k")
  n_threads <- validate_n_threads(n_threads)
  kin <- prepare_supplied_nn_graph(
    list(idx = kin),
    k = k,
    name = "kin",
    warn_self = FALSE
  )$idx
  kout <- prepare_supplied_nn_graph(
    list(idx = kout),
    k = k,
    name = "kout",
    warn_self = FALSE
  )$idx
  counts <- neighbor_overlap_counts(kin, kout, k, n_threads)
  counts[, 1] * (1 / k)
}

#' Trustworthiness and Continuity Between Distance Matrices
#'
#' `trustworthiness()` penalizes observations that appear among the `k` nearest
#' neighbors in `dout` but have input-space rank greater than `k` in `din`.
#' `continuity()` applies the dual penalty to input-space neighbors that are no
#' longer among the `k` nearest neighbors in `dout`.
#'
#' Diagonal entries are excluded; off-diagonal entries must be finite. Unlike
#' [nbr_pres()], the penalty reflects how far a misplaced neighbor falls beyond
#' `k`.
#'
#' @section Scaling:
#' Supply two dense `N` by `N` distance matrices. At 5,000 observations
#' their double entries use about 381.5 MiB together, before working storage.
#' For Euclidean coordinates, [exact_rank_profiles()] ranks one query at a
#' time. Set `query_rows` to score a sample against all other observations.
#' @param din Reference distance matrix.
#' @param dout Distance matrix to compare with `din`.
#' @param k One or more unique neighborhood sizes, each less than half the
#'   number of observations.
#' @return For scalar `k`, an unnamed rank-preservation score. For multiple
#'   values, a named numeric vector with items `trustworthiness<k>` or
#'   `continuity<k>`. A value of 1 indicates no penalty.
#' @references
#' Venna, J., & Kaski, S. (2001). Neighborhood preservation in nonlinear
#' projection methods: An experimental study. In *Artificial Neural Networks -
#' ICANN 2001* (pp. 485-491). \doi{10.1007/3-540-44668-0_68}
#' @examples
#' iris_pca <- stats::prcomp(iris[, -5], rank. = 2, scale = FALSE, retx = TRUE)$x
#' din <- as.matrix(stats::dist(iris[, -5]))
#' dout <- as.matrix(stats::dist(iris_pca))
#' trustworthiness(din, dout, k = 15)
#' continuity(din, dout, k = 15)
#' trustworthiness(din, dout, k = c(5, 15, 30))
#' @export
trustworthiness <- function(din, dout, k) {
  validate_distance_matrix_pair(din, dout)
  k <- validate_rank_penalty_k(k, nrow(din))
  scores <- trustworthiness_exact_multi(din, dout, k)
  if (length(k) == 1L) {
    return(scores[[1L]])
  }
  stats::setNames(scores, paste0("trustworthiness", k))
}

#' @rdname trustworthiness
#' @export
continuity <- function(din, dout, k) {
  validate_distance_matrix_pair(din, dout)
  k <- validate_rank_penalty_k(k, nrow(din))
  scores <- continuity_exact_multi(din, dout, k)
  if (length(k) == 1L) {
    return(scores[[1L]])
  }
  stats::setNames(scores, paste0("continuity", k))
}

#' RNX Curve
#'
#' Returns exact rank-based neighborhood agreement at selected neighborhood
#' sizes. A value of 1 is perfect, 0 is the random-neighborhood baseline, and
#' values may be negative. Diagonal entries are excluded; off-diagonal entries
#' must be finite. Ties follow column order. The curve diagnoses scale-specific
#' preservation; it does not establish a universally preferred embedding.
#'
#' @inheritSection trustworthiness Scaling
#' @param din Reference distance matrix.
#' @param dout Distance matrix to compare with `din`.
#' @param k Optional unique neighborhood sizes from 1 through `n - 2`, where
#'   `n` is the number of observations. By default, return all of them.
#' @return A named numeric vector. Items are named `rnx<k>`.
#' @seealso [rnx_auc()] for a weighted summary of the complete curve.
#' @references
#' Lee, Renard, Bernard, Dupont and Verleysen (2013) define the RNX curve
#' by adjusting neighborhood overlap for chance.
#' \doi{10.1016/j.neucom.2012.12.036}
#' @examples
#' iris_pca <- stats::prcomp(iris[, -5], rank. = 2, scale = FALSE, retx = TRUE)$x
#' din <- as.matrix(stats::dist(iris[, -5]))
#' dout <- as.matrix(stats::dist(iris_pca))
#' rnx_curve(din, dout, k = c(5, 15, 30))
#' @export
rnx_curve <- function(din, dout, k = NULL) {
  validate_distance_matrix_pair(din, dout)
  n_obs <- nrow(din)
  if (n_obs < 3L) {
    stop("RNX curve requires at least three observations", call. = FALSE)
  }
  if (is.null(k)) {
    k <- seq_len(n_obs - 2L)
  } else {
    k <- validate_rnx_k(k, n_obs)
  }
  stats::setNames(rnx_curve_direct(din, dout, k), paste0("rnx", k))
}

#' Area Under the RNX Curve
#'
#' Summarizes rank-based neighborhood agreement across neighborhood sizes,
#' weighting smaller neighborhoods more heavily. A value of 1 is perfect, 0 is
#' the random-neighborhood baseline, and values may be negative. Diagonal
#' entries are excluded; off-diagonal entries must be finite. Ties follow column
#' order.
#'
#' @inheritSection trustworthiness Scaling
#' @param din Reference distance matrix.
#' @param dout Distance matrix to compare with `din`.
#' @return Area under the RNX curve.
#' @seealso [rnx_curve()] for agreement at individual neighborhood sizes.
#' @references
#' Lee et al. (2013) define the RNX curve. \doi{10.1016/j.neucom.2012.12.036}
#'
#' Lee, Peluffo-Ordóñez and Verleysen (2015) summarize the curve across
#' neighborhood sizes with weights proportional to `1 / k`.
#' \doi{10.1016/j.neucom.2014.12.095}
#' @export
rnx_auc <- function(din, dout) {
  validate_distance_matrix_pair(din, dout)
  if (nrow(din) < 3L) {
    stop("RNX AUC requires at least three observations", call. = FALSE)
  }
  rnx_auc_direct(din, dout)
}

# Indexes of the k-largest numbers.
#
# Given a vector of numbers, return the indexes of the k-largest
# values.
#
# @param x Vector of numbers.
# @param k Top k results to return
# @return Vector of the indexes of the \code{k} largest values in \code{x}.
k_largest_ind <- function(x, k) {
  which(x >= sort(x, decreasing = TRUE)[k])
}

# Indexes of the k-smallest numbers in a vector.
#
# Given a vector of numbers, return the indexes of the k-smallest
# values.
#
# @param x Vector of numbers.
# @param k Top k results to return
# @return Vector of the indexes of the \code{k} smallest values in \code{x}.
k_smallest_ind <- function(x, k) {
  k_largest_ind(-x, k)
}

# Indexes of the shared neighbors between two distance vectors
#
# Return the indexes of shared k-closest neighbors in two lists of distances.
#
# @param di list of distances
# @param dj list of distances
# @param k The size of the shared neighborhood
# @return Vector of the indexes of the elements which are among both the
# \code{k}-smallest values of \code{di} and the \code{k}-smallest
# values of \code{dj}. If there aren't exactly k values (i.e. because of ties),
# more than k results will be returned.
shared_neighbor_indices <- function(di, dj, k) {
  nindi <- k_smallest_ind(di, k)
  nindj <- k_smallest_ind(dj, k)

  Reduce(intersect, list(nindi, nindj))
}

# Neighborhood Preservation
#
# For the K nearest neighbors in one set of distances, returns the number of
# those neighbors which are also K nearest neighbors in another list,
# normalized with respect to K.
#
# The neighborhood preservation can vary between 0 (no neighbors in common)
# and 1 (perfect preservation). With self-neighbors excluded, random performance
# gives an approximate value of K / (N - 1), where N is the number of distances.
#
# @param di Vector of distances.
# @param dj Vector of distances.
# @param k Size of the neighborhood to consider.
# @return The number of shared neighbors in the equivalent neighbor lists of
# \code{di} and \code{dj}.
neighbor_preservation_for_row <- function(di, dj, k) {
  base::min(k, length(shared_neighbor_indices(di, dj, k))) / k
}

validate_distance_matrix_pair <- function(din, dout) {
  if (!is.matrix(din) || !is.numeric(din)) {
    stop("din must be a numeric matrix", call. = FALSE)
  }
  if (!is.matrix(dout) || !is.numeric(dout)) {
    stop("dout must be a numeric matrix", call. = FALSE)
  }
  if (!all(dim(din) == dim(dout))) {
    stop("din and dout must have the same dimensions", call. = FALSE)
  }
  if (nrow(din) != ncol(din)) {
    stop("din and dout must be square distance matrices", call. = FALSE)
  }
  validate_finite_off_diagonal(din, "din")
  validate_finite_off_diagonal(dout, "dout")
  invisible(TRUE)
}

validate_finite_off_diagonal <- function(x, name) {
  for (i in seq_len(nrow(x))) {
    if (any(!is.finite(x[i, -i]))) {
      stop(
        paste0("`", name, "` must contain only finite off-diagonal distances"),
        call. = FALSE
      )
    }
  }
  invisible(TRUE)
}

validate_rank_penalty_k <- function(k, n_obs) {
  if (length(k) == 1L) {
    k <- validate_positive_integer(k, "k")
  } else {
    k <- validate_positive_integer_vector(k, "k")
  }
  if (n_obs < 3L) {
    stop(
      "trustworthiness and continuity require at least three observations",
      call. = FALSE
    )
  }
  if (any((2 * k) >= n_obs)) {
    stop(
      "k must be less than half the number of observations",
      call. = FALSE
    )
  }
  k
}

validate_rnx_k <- function(k, n_obs) {
  k <- validate_positive_integer_vector(k, "k")
  if (any(k >= (n_obs - 1L))) {
    stop(
      "k must be less than the number of non-self observations",
      call. = FALSE
    )
  }
  k
}


#' Pointwise Trustworthiness and Continuity
#'
#' Locate false neighbors and missing neighbors for each observation.
#' Trustworthiness penalizes neighbors that are close in the embedding but
#' ranked beyond `k` in the reference. Continuity penalizes reference
#' neighbors that fall beyond `k` in the embedding.
#'
#' @inheritSection trustworthiness Scaling
#' @inheritParams trustworthiness
#' @details Like [trustworthiness()] and [continuity()], this function uses
#'   exact distance matrices, excludes the diagonal, and breaks ties by column
#'   order. Ranking is shared between the two measures.
#' @return A list with matrices `trustworthiness` and `continuity`. Rows
#'   follow the input observations and retain the row names of `din`, if
#'   present. Columns are named `k<value>` in requested order. Column means
#'   reproduce the corresponding aggregate scores up to numerical precision.
#' @inherit trustworthiness references
#' @seealso [trustworthiness()], [continuity()]
#' @examples
#' x <- as.matrix(iris[, -5])
#' y <- prcomp(x, rank. = 2)$x
#' pointwise <- pointwise_rank_preservation(
#'   as.matrix(dist(x)), as.matrix(dist(y)), k = c(5, 15)
#' )
#' head(pointwise$trustworthiness)
#' @export
pointwise_rank_preservation <- function(din, dout, k) {
  validate_distance_matrix_pair(din, dout)
  k <- validate_rank_penalty_k(k, nrow(din))
  scores <- pointwise_rank_preservation_exact(din, dout, k)
  score_dimnames <- list(rownames(din), paste0("k", k))
  dimnames(scores$trustworthiness) <- score_dimnames
  dimnames(scores$continuity) <- score_dimnames
  scores
}

#' Pointwise RNX Agreement Across Neighborhood Sizes
#'
#' For each observation, compare which neighbors are shared by the reference
#' and the embedding across neighborhood sizes.
#'
#' @inheritSection trustworthiness Scaling
#' @inheritParams rnx_curve
#' @param k Optional unique neighborhood sizes from 1 through `n - 2`, where
#'   `n` is the number of observations. Supply these sizes to return curve
#'   columns alongside the per-observation AUC. The default returns AUC only.
#' @details RNX adjusts nearest-neighbor overlap for chance. Its value at a
#'   single `k` is an affine transformation of overlap for that observation.
#'   The AUC averages RNX over every `k` from 1 through `n - 2`, weighting
#'   each value by `1 / k`, regardless of the curve sizes requested.
#'
#'   Distances use the same exact ranking and column-order tie convention as
#'   [rnx_curve()]. Diagonal entries are excluded. A value of 1 means perfect
#'   agreement, 0 is the random-neighborhood baseline, and values can be
#'   negative.
#' @return A list with `auc`, a numeric vector in observation order, and
#'   `curve`, a matrix with one row per observation and columns `rnx<k>`
#'   in requested order, or `NULL` when `k` is omitted. Both retain the
#'   reference row names if present. The mean of `auc` equals [rnx_auc()].
#'   The column means of `curve` equal [rnx_curve()] at the requested sizes,
#'   up to numerical precision.
#' @inherit rnx_auc references
#' @seealso [pointwise_rank_preservation()], [rnx_curve()], [rnx_auc()]
#' @examples
#' din <- as.matrix(dist(iris[, -5]))
#' dout <- as.matrix(dist(prcomp(iris[, -5], rank. = 2)$x))
#' scores <- pointwise_rnx(din, dout, k = c(5, 15, 40))
#' head(scores$auc)
#' colMeans(scores$curve)
#' @export
pointwise_rnx <- function(din, dout, k = NULL) {
  validate_distance_matrix_pair(din, dout)
  n_obs <- nrow(din)
  if (n_obs < 3L) {
    stop("Pointwise RNX requires at least three observations", call. = FALSE)
  }
  k <- if (is.null(k)) integer() else validate_rnx_k(k, n_obs)
  result <- pointwise_rnx_exact(din, dout, k)
  auc <- stats::setNames(result$auc, rownames(din))
  curve <- NULL
  if (length(k)) {
    curve <- result$curve
    dimnames(curve) <- list(rownames(din), paste0("rnx", k))
  }
  list(auc = auc, curve = curve)
}
