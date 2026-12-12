#' Same-Label Precision at k
#'
#' What fraction of the first `k` neighbors share the query's label?
#' This measure is also called neighborhood hit. Each query contributes
#' equally to the mean. A query with a unique label scores zero at every
#' cutoff because none of its neighbors can match.
#'
#' @param nn A nearest neighbor graph with one row per observation.
#'   Supply a list with an `idx` matrix of distinct one-based indices in
#'   nearest-first order, as returned in `nn_out` by [nn_preservation()].
#'   Quadra removes self-indices with a warning and uses the stored order
#'   to break ties. Distances are optional and do not affect the score.
#' @inheritParams roc_auc
#' @param k One or more distinct positive integers. Each row must have at
#'   least `max(k)` neighbors after removing the query itself.
#' @param ret_extra Whether to return each query's precision as well as
#'   the mean.
#' @return A named vector of mean precisions in the requested order of `k`.
#'   With `ret_extra = TRUE`, returns a list containing that vector in
#'   `precision`, a matrix `query_precision` with a row per query and a column
#'   per cutoff, and the corresponding row positions in `query_rows`.
#' @examples
#' x <- as.matrix(iris[, 1:4])
#' y <- prcomp(x)$x[, 1:2]
#' fit <- nn_preservation(x, y, nn_method_in = "brute", ret_extra = TRUE)
#' label_precision(fit$nn_out, iris$Species, k = c(1, 5, 15))
#' @seealso [pr_auc()] for precision and recall across the full ranking.
#' @export
label_precision <- function(
  nn,
  labels,
  k = 15,
  query_rows = NULL,
  ret_extra = FALSE
) {
  k <- validate_positive_integer_vector(k, "k")
  ret_extra <- validate_scalar_logical(ret_extra, "ret_extra")
  idx <- prepare_supplied_nn_graph(nn, max(k), name = "nn")$idx
  validate_label_vector(labels, nrow(idx), "nn")
  rows <- validate_query_rows(query_rows, nrow(idx))
  codes <- match(labels, unique(labels))
  query_codes <- codes[rows]
  hits <- integer(length(rows))
  precision <- stats::setNames(numeric(length(k)), paste0("precision", k))
  if (ret_extra) {
    query_precision <- matrix(
      0,
      length(rows),
      length(k),
      dimnames = list(NULL, names(precision))
    )
  }

  # Count matches once through the largest cutoff, keeping the caller's order.
  columns <- match(seq_len(max(k)), k, nomatch = 0L)
  for (j in seq_along(columns)) {
    hits <- hits + (codes[idx[rows, j]] == query_codes)
    column <- columns[j]
    if (column > 0L) {
      values <- hits / j
      precision[column] <- mean(values)
      if (ret_extra) query_precision[, column] <- values
    }
  }
  if (!ret_extra) {
    return(precision)
  }
  list(
    precision = precision,
    query_precision = query_precision,
    query_rows = rows
  )
}
