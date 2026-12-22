#' Score Input Neighbors at Selected Neighborhood Sizes
#'
#' For each query, find where its closest input neighbors rank in each
#' embedding. Use `rank_neighbors()` to save these neighbors when comparing
#' embeddings across calls.
#'
#' @param Xin Dense reference coordinates with observations in rows, or a
#'   nearest-neighbor graph in [nn_preservation()] format. For
#'   `selected_rank_profiles()` you can also supply a `rank_neighbors()` result.
#' @inheritParams exact_rank_profiles
#' @param k Unique positive neighborhood sizes less than half the number
#'   of observations. A saved reference must contain at least `max(k)`
#'   neighbors per query.
#' @param mrre Include the mean relative rank error for input neighbors?
#' @param query_rows Unique one-based positions of the observations to score.
#'   Defaults to all rows. When reusing a `rank_neighbors()` result, leave
#'   this as `NULL` to use the queries saved with it.
#' @param n_threads Number of threads for processing queries. Both zero
#'   (the default) and one use a single thread.
#'
#' @details With coordinates, the results match the corresponding fields of
#' [exact_rank_profiles()]. Each query competes against all other rows, with
#' Euclidean distance ties broken by row order. Keep all rows in every map
#' even when scoring only a few queries.
#'
#' For a graph, supply one row per observation in nearest-first order. After
#' removing self-neighbors, Quadra treats column positions as input ranks.
#' Only the embedding ranks are computed from coordinates. Missed neighbors or
#' a different tie order can change the scores, even for identical maps.
#'
#' Preparing neighbors from coordinates scans the full input once per
#' query and keeps only the first `max(k)` neighbors. For repeated comparisons,
#' prepare once at the largest size you need. The saved indices use
#' `max(k)` integers per query. Two-dimensional maps can use a
#' counted kd-tree to find several ranks in one traversal. Other maps use
#' distance scans. Use [exact_rank_profiles()] for trustworthiness, MRRE
#' for output neighbors or RNX AUC across all scales.
#'
#' @return `rank_neighbors()` returns a list of class `quadra_rank_neighbors`
#'   containing `neighbors` (one row of ordered, non-self indices per query),
#'   `query_rows` and the full observation count `n_obs`. Printing the result
#'   shows how many observations you queried and the largest `k` you can
#'   score without repeating the search. Use `ref$neighbors` to see the
#'   indices for a saved reference `ref`.
#'
#'   `selected_rank_profiles()` returns one list per embedding, preserving
#'   names and order. Each contains matrices of `continuity`, RNX (`curve`),
#'   shared neighbor counts (`retained`) and, when requested, `mrre_input`.
#'   Rows follow the queries and columns follow `k`. Higher continuity and
#'   RNX indicate better agreement. Lower MRRE indicates smaller rank changes.
#' @examples
#' x <- as.matrix(iris[, 1:4])
#' y <- prcomp(x)$x[, 1:2]
#' ref <- rank_neighbors(x, k = 15, query_rows = seq(1, nrow(x), by = 3))
#' ref
#' scores <- selected_rank_profiles(ref, list(PCA = y), k = c(5, 15))
#' colMeans(scores$PCA$continuity)
#' # Reuse the same queries and neighbors for another map
#' other <- selected_rank_profiles(ref, list(petals = x[, 3:4]), k = 5)
#' colMeans(other$petals$continuity)
#' @export
selected_rank_profiles <- function(
  Xin,
  embeddings,
  k,
  mrre = FALSE,
  query_rows = NULL,
  n_threads = 0
) {
  mrre <- validate_scalar_logical(mrre, "mrre")
  n_threads <- validate_n_threads(n_threads)
  saved <- inherits(Xin, "quadra_rank_neighbors")
  if (saved) {
    if (!is.null(query_rows)) {
      stop("Set query_rows when calling rank_neighbors()", call. = FALSE)
    }
    n <- Xin$n_obs
  } else {
    n <- NROW(if (is_rank_graph(Xin)) Xin$idx else Xin)
  }
  k <- validate_rank_penalty_k(k, n)
  # Reject incompatible maps before a potentially expensive reference search.
  embeddings <- prepare_rank_embeddings(embeddings, n)
  ref <- if (saved) Xin else rank_neighbors(Xin, k, query_rows, n_threads)
  if (max(k) > ncol(ref$neighbors)) {
    stop("The saved reference has too few neighbors for k", call. = FALSE)
  }
  result <- lapply(
    embeddings,
    selected_rank_profile,
    neighbors = ref$neighbors,
    query_rows = ref$query_rows,
    k = k,
    mrre = mrre,
    n_threads = n_threads
  )
  name_rank_profiles(result, rownames(ref$neighbors), k)
}

#' @rdname selected_rank_profiles
#' @export
rank_neighbors <- function(Xin, k, query_rows = NULL, n_threads = 0) {
  n_threads <- validate_n_threads(n_threads)
  graph <- is_rank_graph(Xin)
  if (graph) {
    x <- Xin$idx
  } else {
    x <- prepare_input_matrix(Xin, name = "Xin", require_finite = TRUE)
  }
  n <- nrow(x)
  width <- max(validate_rank_penalty_k(k, n))
  rows <- validate_query_rows(query_rows, n)
  if (graph) {
    idx <- prepare_supplied_nn_graph(Xin, width, name = "Xin")$idx
    neighbors <- idx[rows, , drop = FALSE]
    storage.mode(neighbors) <- "integer"
  } else {
    neighbors <- rank_neighbor_indices(x, width, rows, n_threads)
  }
  rownames(neighbors) <- rownames(x)[rows]
  structure(
    list(neighbors = neighbors, query_rows = rows, n_obs = n),
    class = "quadra_rank_neighbors"
  )
}

#' @export
print.quadra_rank_neighbors <- function(x, ...) {
  cat(sprintf(
    "<quadra_rank_neighbors> %d of %d observations queried, max k = %d\n",
    nrow(x$neighbors),
    x$n_obs,
    ncol(x$neighbors)
  ))
  invisible(x)
}

is_rank_graph <- function(x) {
  if (!is.list(x) || is.data.frame(x)) {
    return(FALSE)
  }
  if (!is.matrix(x$idx)) {
    stop("Xin must contain a neighbor index matrix 'idx'", call. = FALSE)
  }
  TRUE
}
