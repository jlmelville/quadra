#' Exact Rank Profiles from Euclidean Coordinates
#'
#' Compare several embeddings against the same candidate neighbors. For each
#' query, compute its reference ranks once, score every embedding, then
#' release the ranks before moving to the next query.
#'
#' @param Xin Dense reference coordinates with observations in rows.
#' @param embeddings A nonempty list of dense coordinate matrices or data
#'   frames with the same observations in the same order as `Xin`. Pass
#'   `list(y)` for a single embedding. Nonnumeric data-frame columns are
#'   ignored. All coordinate values must be finite.
#' @param k Unique neighborhood sizes, each positive and less than half the
#'   number of observations. This range supports both rank penalties.
#' @param mrre Logical. Include mean relative rank errors (MRRE) for input
#'   neighbors and output neighbors? Defaults to `FALSE`.
#' @param query_rows Optional vector of unique, one-based row positions in
#'   `Xin` to score, in the requested order. The default (`NULL`) scores all
#'   rows. Each query still ranks all other observations, including rows
#'   outside the selection.
#' @param edges Include individual neighbor ranks and distances in each
#'   embedding's result?
#' @details Each row's candidate pool contains all other observations.
#'   Tied Euclidean distances follow observation order, as with
#'   [pointwise_rank_preservation()] and [pointwise_rnx()] on matrices from
#'   [stats::dist()]. RNX AUC uses every size from one through `n - 2`.
#'
#' For MRRE, select the first `k` neighbors in one space. For each of these
#' neighbors, divide the absolute change in rank by its rank in the selecting
#' space. Sum and divide by `sum((n - 2 * r) / r)` over ranks 1 through `k`.
#' Identical rankings give zero and reversed rankings give one. For large
#' neighborhoods, other permutations can exceed one under this normalization.
#' @section Which neighbors moved?:
#' With `edges = TRUE`, follow each directed edge from a query to a neighbor
#' among the first `max(k)` in either space. Each edge appears once, even if
#' you ask for several sizes. Both ranks use the full candidate pool.
#'
#' At size `k`, a lost neighbor has `rank_in <= k` and `rank_out > k`.
#' It contributes `rank_out - k` to the continuity penalty. A new neighbor
#' has `rank_out <= k` and `rank_in > k`. It contributes `rank_in - k` to
#' the trustworthiness penalty. Retained neighbors can change rank without
#' incurring either penalty.
#' @section Scaling:
#' Keep all `N` rows of the coordinates. Each of `q` selected queries computes
#' and sorts `N - 1` distances per space. Scoring all rows requires quadratic
#' distance work, and wide inputs make each distance more expensive. Temporary
#' rank workspace grows linearly with `N`. Output size grows with the number
#' of queries, requested neighborhood sizes, and embeddings.
#' Each optional edge table has between `q * max(k)` and `2 * q * max(k)` rows.
#'
#' For a large-data audit, sample `query_rows` and reuse them for every
#' embedding. Each score is exact for its query against the full pool. The
#' column means summarize the sampled queries. Slicing `Xin` and the embeddings
#' before the call changes the candidate pool and can change the scores.
#' @seealso [selected_rank_profiles()] for faster scoring when only input
#'   neighbors and selected neighborhood sizes matter.
#' @references Venna and Kaski (2001) give the rank penalties for
#' trustworthiness and continuity. \doi{10.1007/3-540-44668-0_68}
#'
#' Colange, Vuillon, Lespinats and Dutykh (2022) use the penalties on
#' individual directed edges to interpret embeddings in MING.
#' \doi{10.1177/14738716221079589}
#'
#' Lee et al. (2013) define RNX. Lee, Peluffo-Ordóñez and Verleysen (2015)
#' summarize the curve with weights proportional to `1 / k`.
#' \doi{10.1016/j.neucom.2012.12.036} and \doi{10.1016/j.neucom.2014.12.095}
#'
#' Lee and Verleysen (2008) give the two mean relative rank errors in
#' equations 5 and 6. Quadra reports the errors directly, with zero for
#' agreement. <https://proceedings.mlr.press/v4/lee08a.html>
#' [ZADU 0.5.4](https://github.com/hj-n/zadu/tree/v0.5.4) instead reports
#' one minus the normalized error.
#' @return A list in embedding order, retaining the names of `embeddings`.
#'   Each entry contains pointwise `trustworthiness` and `continuity`
#'   matrices, the RNX `auc` vector, and the RNX `curve` matrix at the
#'   requested sizes. The integer matrix `retained` counts neighbors shared
#'   by the reference and embedding among the first `k` other observations.
#'   Divide a column by its `k` to get the unadjusted fraction retained.
#'   Rows retain the selected reference row names. Column
#'   means summarize the selected queries. With `mrre = TRUE`, each
#'   entry also contains `mrre_input` and `mrre_output` matrices at the
#'   requested sizes. Smaller errors indicate better rank preservation.
#'
#'   With `edges = TRUE`, each entry includes an `edges` data frame in query
#'   order, then increasing neighbor index. The columns `query` and `neighbor`
#'   are one-based row positions in the original data. The remaining columns
#'   give the neighbor's ranks (`rank_in`, `rank_out`) and unscaled Euclidean
#'   distances (`distance_in`, `distance_out`) from the query in each space.
#' @examples
#' x <- as.matrix(iris[, -5])
#' y <- prcomp(x)$x[, 1:2]
#' profile <- exact_rank_profiles(x, list(PCA = y), k = c(5, 15), mrre = TRUE)
#' colMeans(profile$PCA$mrre_input)
#' set.seed(42)
#' queries <- sample.int(nrow(x), 30)
#' spot <- exact_rank_profiles(x, list(PCA = y), k = 5, query_rows = queries)
#' colMeans(spot$PCA$curve) # 30 queries, 149 candidates per query
#' # Where did each flower's closest neighbor end up?
#' p <- exact_rank_profiles(x, list(PCA = y), k = 5, query_rows = 1:5, edges = TRUE)
#' e <- p$PCA$edges
#' e[e$rank_in == 1, ]
#' @export
exact_rank_profiles <- function(
  Xin,
  embeddings,
  k,
  mrre = FALSE,
  query_rows = NULL,
  edges = FALSE
) {
  Xin <- prepare_input_matrix(Xin, name = "Xin", require_finite = TRUE)
  embeddings <- prepare_rank_embeddings(embeddings, nrow(Xin))
  mrre <- validate_scalar_logical(mrre, "mrre")
  edges <- validate_scalar_logical(edges, "edges")
  k <- validate_rank_penalty_k(k, nrow(Xin))
  query_rows <- validate_query_rows(query_rows, nrow(Xin))
  result <- coordinate_rank_profiles(
    Xin,
    embeddings,
    k,
    mrre,
    query_rows,
    edges
  )
  names(result) <- names(embeddings)
  name_rank_profiles(result, rownames(Xin)[query_rows], k)
}

prepare_rank_embeddings <- function(embeddings, n) {
  if (
    !is.list(embeddings) || is.data.frame(embeddings) || !length(embeddings)
  ) {
    stop(
      "embeddings must be a nonempty list of coordinate matrices",
      call. = FALSE
    )
  }
  lapply(embeddings, function(x) {
    x <- prepare_input_matrix(x, name = "embedding", require_finite = TRUE)
    if (nrow(x) != n) {
      stop(
        "Each embedding must have the same rows as the reference",
        call. = FALSE
      )
    }
    x
  })
}

name_rank_profiles <- function(result, rows, k) {
  lapply(result, function(profile) {
    for (field in setdiff(names(profile), c("curve", "auc", "edges"))) {
      dimnames(profile[[field]]) <- list(rows, paste0("k", k))
    }
    dimnames(profile$curve) <- list(rows, paste0("rnx", k))
    if (!is.null(profile$auc)) {
      names(profile$auc) <- rows
    }
    profile
  })
}
