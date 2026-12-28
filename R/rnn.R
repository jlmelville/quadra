#' Nearest Neighbor Preservation
#'
#' What fraction of each observation's `k` nearest neighbors in the input
#' are still among its `k` nearest neighbors in the embedding? The score
#' averages this fraction over observations.
#'
#' @section Choosing a neighbor search:
#' With `"auto"`, Quadra chooses a search separately for `Xin` and `Xout`.
#' For dense data with two or three features and Euclidean or squared
#' Euclidean distances, it uses the exact k-d tree if the installed
#' rnndescent exports `kdtree_knn()`. Otherwise it uses approximate
#' neighbor descent for `Xin` and brute force for `Xout`.
#'
#' The tree uses one thread, works in double precision and draws no
#' random numbers. It orders neighbors by Euclidean distance, breaking ties
#' by observation index, then squares the returned distances if requested.
#' The other searches use single precision and can select different
#' neighbors near a tie. To use the previous search methods, set
#' `nn_method_in = "nnd"` and `nn_method_out = "brute"`.
#'
#' With `"auto"`, a nonempty `nn_args_in` selects [rnndescent::nnd_knn()]
#' for the input and a nonempty `nn_args_out` selects
#' [rnndescent::brute_force_knn()] for the output. For example,
#' `nn_args_in = list(n_iters = 5)` only affects the input search.
#'
#' Each `nn_args_*` value must have unique, nonempty, nonmissing names and cannot
#' contain `X`, `data`, `k`, `metric`, `nn_method`, `n_threads`, `verbose`,
#' `min_search_k` or `obs`. Other arguments must be accepted by the selected
#' method. Supplied graphs bypass the search.
#'
#' @section Scaling:
#' Brute force compares all pairs. Approximate search works with a graph
#' whose width affects how easily the search finds close neighbors. A very
#' narrow search can miss nearly all of them. Increasing the largest `k`
#' beyond `min_search_k` also widens the search and can change the scores
#' at smaller sizes.
#'
#' For large datasets, check a sample of queries against all candidates
#' with brute force. The [MNIST example](https://jlmelville.github.io/quadra/articles/mnist-pca-umap.html#spot-check-the-pixel-neighbor-search)
#' shows how to check recall. Parallel neighbor descent can return different
#' graphs even with the same seed and thread count. To compare several
#' embeddings, save the input graph with `ret_extra = TRUE` and reuse it for
#' each fit. The returned graph stores `max(k)` indices per observation and
#' the same number of distances when available.
#'
#' @section Nearest Neighbor Graph Format:
#'
#' Rather than provide the observations to `Xin` and `Xout`, pre-computed
#' nearest neighbor graphs can be provided. The format of the graph must be a
#' list containing:
#'
#' * `idx` a matrix with one row per observation and distinct valid one-based
#' indices in nearest-first order. All columns are checked before self-indices
#' are removed and the first `k` non-self neighbors are retained.
#' * `dist` (optional) a matrix with the same dimensions as `idx`, containing the
#' equivalent distances. This information is not actually used by the
#' preservation function but is included in the output of the nearest neighbor
#' calculation. So if you provide your own nearest neighbor data, this matrix
#' does not need to be present.
#'
#' Supplied graphs use the first `k` retained indices exactly as ordered.
#' Quadra excludes each observation by index. Other observations at the
#' same coordinates remain eligible.
#'
#' @section Cosine and correlation distances:
#' For a nonzero row `x`, the cosine distance from `x` to `2 * x` is zero.
#' For a nonconstant row `x`, the correlation distance from `x` to `x + 1`
#' is zero. Rounding can give either pair a small positive distance.
#' A genuine difference can be just as small, so check the original
#' coordinates before treating a small distance as zero.
#'
#' @section Raw Input Handling:
#'
#' Nonnumeric data-frame columns are ignored. Supported sparse matrices are
#' passed to `rnndescent` without densification.
#'
#' @param Xin the input data (usually high-dimensional), a matrix or data frame
#'   with one observation per row, or if `is_transposed = TRUE`, one observation
#'   per column. Alternatively, it can be a pre-computed nearest neighbor
#'   graph. In the latter case, `nn_method_in`, `metric_in` and `nn_args_in` are
#'   ignored.
#' @param Xout the output data (usually lower dimensional than `Xin`), a matrix
#'   or data frame with one observation per row, or if `is_transposed = TRUE`,
#'   one observation per column. Alternatively, it can be a pre-computed nearest
#'   neighbor graph. In the latter case, `nn_method_out`, `metric_out` and
#'   `nn_args_out` are ignored.
#' @param k the number of nearest neighbors to score. Can be a numeric vector,
#'   in which case the preservation is calculated for each value separately.
#'   Values must be unique positive integers no larger than the number of
#'   non-self observations.
#' @param min_search_k Minimum number of neighbors to request for an
#'   approximate search, before adding one for self. The search uses the
#'   larger of this value and `max(k)`, up to the number of other rows.
#'   Set to `1` to let `k` alone determine the width. Exact searches,
#'   supplied graphs and searches initialized with a graph ignore this setting.
#' @param nn_method_in Neighbor search for `Xin`. Use `"auto"` (the default),
#'   `"brute"` for brute force or `"nnd"` for approximate neighbor descent.
#'   See 'Choosing a neighbor search'.
#' @param metric_in the distance calculation to apply to `Xin`. One of
#'   `"euclidean"`, `"sqeuclidean"` (squared Euclidean), `"cosine"`, `"manhattan"`,
#'   `"correlation"` (1 minus the Pearson correlation), or `"hamming"`. Euclidean
#'   and squared Euclidean have the same exact neighbor ordering, but an
#'   approximate search can still differ because of approximation or ties.
#' @param nn_method_out Neighbor search for `Xout`. The choices are `"auto"`
#'   (the default), `"brute"` and `"nnd"`. See 'Choosing a neighbor search'.
#' @param metric_out the distance metric to apply to `Xout`. See `metric_in` for
#'   details.
#' @param is_transposed Set to `TRUE` if observations are in columns.
#'   Supplied graphs always have one row per observation.
#' @param n_threads the maximum number of threads to use. `0` or `1` runs
#'   serially.
#' @param verbose if `TRUE`, log information about the calculation to the
#'   console.
#' @param ret_extra if `TRUE`, additionally return the nearest neighbor graphs
#'   for `Xin` and `Xout`.
#' @param nn_args_in Named list of extra search arguments for `Xin`.
#'   See 'Choosing a neighbor search'.
#' @param nn_args_out Named list of extra search arguments for `Xout`.
#'   See 'Choosing a neighbor search'.
#' @return the mean value of the intersection of the neighborhoods per
#'   observation scaled between `0` (no neighbors in common) to `1` (all
#'   neighbors in common). For unrelated output neighborhoods, the expected
#'   preservation is approximately `k / (n - 1)`, where n is the number of
#'   observations. If `k` is a vector, then the return value is a vector of the
#'   preservations for each `k` in the order they were passed. If
#'   `ret_extra = TRUE`, then a list is returned containing:
#'
#'   * `nn_in`: the nearest neighbor graph for `Xin`. See the
#'   'Nearest Neighbor Graph Format' section for details.
#'   * `nn_out`: the nearest neighbor graph for `Xout`. See the
#'   'Nearest Neighbor Graph Format' section for details.
#'   * `nnp`: the vector of nearest neighbor preservation values.
#'   * `nnpv`: a list of vectors where each vector contains the individual
#'   neighbor preservation per observation. Items are named `nnp<k>`, where
#'   `<k>` refers to the values provided in the `k` parameter.
#'
#' @seealso The [rnndescent](https://github.com/jlmelville/rnndescent) package
#'   and the [rnndescent::brute_force_knn()] and [rnndescent::nnd_knn()]
#'   functions.
#' @references Chen and Buja (2009) measure overlap by the fraction of
#' neighbors retained. \doi{10.1198/jasa.2009.0111}
#'
#' For the approximate search used to find those neighbors, see
#' Dong, W., Moses, C., & Li, K. (2011, March).
#' Efficient k-nearest neighbor graph construction for generic similarity measures.
#' In *Proceedings of the 20th international conference on World Wide Web*
#' (pp. 577-586).
#' ACM.
#' <https://doi.org/10.1145/1963405.1963487>.
#' @examples
#' iris_pca <- stats::prcomp(iris[, -5], rank. = 2, scale = FALSE, retx = TRUE)$x
#' # Compare a map with itself. Keep the scoring depth fixed and vary
#' # how many neighbors the approximate search has to work with.
#' set.seed(345)
#' x <- matrix(rnorm(4000), 2000, 2)
#' set.seed(451)
#' nn_preservation(x, x, k = 1, nn_method_in = "nnd", min_search_k = 1)
#' set.seed(451)
#' nn_preservation(x, x, k = 1, nn_method_in = "nnd")
#'
#' # Use brute force for the four Iris measurements and auto for the map.
#' res <- nn_preservation(
#'   iris[, -5], iris_pca, k = c(15, 30), nn_method_in = "brute",
#'   ret_extra = TRUE
#' )
#' plot(iris_pca, col = rainbow(16)[1 + round(res$nnpv$nnp15 * 15)], pch = 19)
#' nn_preservation(res$nn_in, iris_pca, k = c(2, 5, 10))
#' @export
nn_preservation <- function(
  Xin,
  Xout,
  k = 15,
  nn_method_in = "auto",
  metric_in = "sqeuclidean",
  nn_method_out = "auto",
  metric_out = "sqeuclidean",
  is_transposed = FALSE,
  n_threads = 0,
  verbose = FALSE,
  ret_extra = FALSE,
  nn_args_in = list(),
  nn_args_out = list(),
  min_search_k = 30L
) {
  k <- validate_positive_integer_vector(k, "k")
  n_threads <- validate_n_threads(n_threads)
  ret_extra <- validate_scalar_logical(ret_extra, "ret_extra")
  graphs <- resolve_nn_pair(
    Xin,
    Xout,
    max(k),
    nn_method_in,
    metric_in,
    nn_method_out,
    metric_out,
    is_transposed,
    n_threads,
    verbose,
    nn_args_in,
    nn_args_out,
    min_search_k,
    require_dist = FALSE
  )
  nn_in <- graphs$nn_in
  nn_out <- graphs$nn_out

  overlap_counts <- neighbor_overlap_counts(
    nn_out$idx,
    nn_in$idx,
    k,
    n_threads
  )
  nnp_by_row <- sweep(overlap_counts, 2L, k, `/`)
  nnps <- colMeans(nnp_by_row)
  names(nnps) <- paste0("nnp", k)

  if (ret_extra) {
    nnpvs <- list()
    for (i in seq_along(k)) {
      nnpvs[[paste0("nnp", as.character(k[i]))]] <- nnp_by_row[, i]
    }
    res <- list(
      nn_in = nn_in,
      nn_out = nn_out,
      nnp = nnps,
      nnpv = nnpvs
    )
  } else {
    res <- nnps
  }
  res
}

#' Local Radius Correlation
#'
#' Compares the local scale around each observation in the input data and
#' embedding. For coordinates, the default is Spearman's correlation between
#' Euclidean distances to the `k`th nearest non-self neighbor in each space.
#'
#' This is a local scale diagnostic, not a density estimator. A high value means
#' observations with small or large local radii in the input data tend to have
#' small or large local radii in the output embedding. It complements
#' [nn_preservation()], which measures whether neighbor identities are
#' preserved.
#'
#' To use the default distances from quadra 0.5.0 with coordinates, set
#' `metric_in = "sqeuclidean"` and `metric_out = "sqeuclidean"`. Squaring can
#' change Pearson correlation and the ranking of mean distances. It preserves
#' the ranks of individual radii when neighbors and ties stay the same.
#'
#' If either local-radius vector is constant, the correlation is undefined and
#' the corresponding result is `NA_real_`. If `log = TRUE`, all selected local
#' radius values must be positive, so duplicate points that produce zero local
#' radii should be handled before requesting a log-scale comparison.
#'
#' With cosine or correlation distance, rounding can make some zero radii
#' positive and produce a correlation even when all radii should be zero.
#' Use `ret_extra = TRUE` to inspect `scale_in` and `scale_out`.
#'
#' @section Reusing neighbor graphs:
#' A supplied graph must contain matching `idx` and `dist` matrices in
#' nearest-first order. Quadra uses the stored distances as supplied.
#' It ignores `metric_in` for a graph supplied as `Xin` and `metric_out` for
#' a graph supplied as `Xout`. Either argument can still be coordinates.
#'
#' [nn_preservation()] and [mutual_neighbor_correlation()] store squared
#' Euclidean distances by default. To reuse their graphs with ordinary
#' distances, request `metric_in = "euclidean"` and `metric_out = "euclidean"`
#' when building the graphs. With `statistic = "mean"`, quadra averages the
#' stored distances, so a graph of squared distances gives a mean of squares.
#'
#' Generated graphs exclude self-neighbors. Quadra removes self-neighbors
#' from supplied graphs with a warning.
#'
#' @param Xin the input data (usually high-dimensional), a matrix or data frame
#'   with one observation per row, or if `is_transposed = TRUE`, one observation
#'   per column. Alternatively, it can be a pre-computed nearest neighbor graph
#'   with `idx` and `dist` matrix elements. If `Xin` is a data frame,
#'   nonnumeric columns are ignored.
#' @param Xout the output data (usually lower dimensional than `Xin`), a matrix
#'   or data frame with one observation per row, or if `is_transposed = TRUE`,
#'   one observation per column. Alternatively, it can be a pre-computed nearest
#'   neighbor graph with `idx` and `dist` matrix elements. If `Xout` is a data
#'   frame, nonnumeric columns are ignored.
#' @param k the number of nearest neighbors to use. Can be a numeric vector, in
#'   which case the local radius correlation is calculated for each value
#'   separately.
#' @param statistic the local scale statistic. `"radius"` uses the distance to
#'   the `k`th nearest neighbor. `"mean"` uses the mean distance to the first
#'   `k` nearest neighbors.
#' @param method correlation method, either `"spearman"` or `"pearson"`.
#' @param log if `TRUE`, log the radii or mean distances before calculating
#'   the correlation.
#' @inheritSection nn_preservation Raw Input Handling
#' @inheritSection nn_preservation Choosing a neighbor search
#' @inheritSection nn_preservation Scaling
#' @inheritSection nn_preservation Cosine and correlation distances
#' @inheritParams nn_preservation
#' @return A named numeric vector of local radius correlations, one value for
#'   each `k`. Items are named `lrc<k>`, where `<k>` refers to the values
#'   provided in the `k` parameter. If `ret_extra = TRUE`, then a list is
#'   returned containing:
#'
#'   * `nn_in`: the nearest neighbor graph for `Xin`.
#'   * `nn_out`: the nearest neighbor graph for `Xout`.
#'   * `lrc`: the vector of local radius correlations.
#'   * `scale_in` and `scale_out`: matrices of the radii or mean distances
#'     used in the correlation, one column per `k`, logged if `log = TRUE`.
#'
#' @references Narayan, Berger and Cho (2021) compare local radii to assess
#' density preservation in den-SNE and densMAP. Quadra uses the distance
#' to the kth neighbor or the mean of the first k neighbor distances.
#' \doi{10.1038/s41587-020-00801-7}
#' @seealso [nn_preservation()] for neighbor-identity preservation and
#'   [trustworthiness()] for exact rank-penalty neighborhood preservation on
#'   distance matrices.
#' @examples
#' iris_pca <- stats::prcomp(iris[, -5], rank. = 2, scale = FALSE, retx = TRUE)$x
#' local_radius_correlation(
#'   iris[, -5],
#'   iris_pca,
#'   k = 15,
#'   nn_method_in = "brute"
#' )
#'
#' cached <- local_radius_correlation(
#'   iris[, -5],
#'   iris_pca,
#'   k = c(15, 30),
#'   nn_method_in = "brute",
#'   ret_extra = TRUE
#' )
#' local_radius_correlation(cached$nn_in, cached$nn_out, k = c(15, 30))
#' @export
local_radius_correlation <- function(
  Xin,
  Xout,
  k = 15,
  statistic = c("radius", "mean"),
  method = c("spearman", "pearson"),
  log = FALSE,
  nn_method_in = "auto",
  metric_in = "euclidean",
  nn_method_out = "auto",
  metric_out = "euclidean",
  is_transposed = FALSE,
  n_threads = 0,
  verbose = FALSE,
  ret_extra = FALSE,
  nn_args_in = list(),
  nn_args_out = list(),
  min_search_k = 30L
) {
  k <- validate_positive_integer_vector(k, "k")
  n_threads <- validate_n_threads(n_threads)
  statistic <- match.arg(statistic)
  method <- match.arg(method)
  log <- validate_scalar_logical(log, "log")
  ret_extra <- validate_scalar_logical(ret_extra, "ret_extra")
  graphs <- resolve_nn_pair(
    Xin,
    Xout,
    max(k),
    nn_method_in,
    metric_in,
    nn_method_out,
    metric_out,
    is_transposed,
    n_threads,
    verbose,
    nn_args_in,
    nn_args_out,
    min_search_k,
    require_dist = TRUE
  )
  nn_in <- graphs$nn_in
  nn_out <- graphs$nn_out

  scale_in <- local_radius_values(nn_in, k, statistic)
  scale_out <- local_radius_values(nn_out, k, statistic)
  colnames(scale_in) <- paste0("lrc", k)
  colnames(scale_out) <- paste0("lrc", k)

  if (log) {
    if (any(scale_in <= 0) || any(scale_out <= 0)) {
      stop(
        "local radius values must be positive when log = TRUE",
        call. = FALSE
      )
    }
    scale_in <- base::log(scale_in)
    scale_out <- base::log(scale_out)
  }

  lrc <- vapply(
    seq_along(k),
    function(i) local_scale_correlation(scale_in[, i], scale_out[, i], method),
    numeric(1)
  )
  names(lrc) <- paste0("lrc", k)

  if (ret_extra) {
    list(
      nn_in = nn_in,
      nn_out = nn_out,
      lrc = lrc,
      scale_in = scale_in,
      scale_out = scale_out
    )
  } else {
    lrc
  }
}

#' Mutual Neighbor Correlation
#'
#' Compares the mutual-neighbor count pattern in the input data and output
#' embedding. For each observation, its mutual-neighbor count is the number of
#' its first `k` nearest non-self neighbors that also include the observation
#' among their first `k` nearest non-self neighbors.
#'
#' This is a local graph diagnostic, not a replacement for nearest-neighbor
#' preservation. A high value means observations with many or few mutual-neighbor
#' relationships in the input graph tend to have many or few mutual-neighbor
#' relationships in the output graph. It complements [nn_preservation()], which
#' measures whether neighbor identities are preserved directly.
#'
#' `Xin` and `Xout` can be raw observation matrices or pre-computed nearest
#' neighbor graphs. Unlike [local_radius_correlation()], supplied
#' nearest-neighbor graphs only need an `idx` matrix because this metric uses
#' neighbor identities, not distances. Graphs calculated by this function are
#' self-excluded. Older cached self-inclusive graphs are detected and stripped
#' with a warning.
#'
#' Supplied graphs follow [nn_preservation()] ordering and self-neighbor rules;
#' supported sparse inputs pass through to `rnndescent`. Exact Euclidean and
#' squared-Euclidean searches are order equivalent, subject to ties and
#' approximation.
#'
#' If either mutual-neighbor count vector is constant, the correlation is
#' undefined and the corresponding result is `NA_real_`.
#'
#' @param k the number of nearest neighbors to use. Can be a numeric vector, in
#'   which case the mutual neighbor correlation is calculated for each value
#'   separately.
#' @param method correlation method, either `"pearson"` or `"spearman"`.
#' @inheritSection nn_preservation Choosing a neighbor search
#' @inheritSection nn_preservation Scaling
#' @inheritSection nn_preservation Cosine and correlation distances
#' @inheritParams nn_preservation
#' @return A named numeric vector of mutual neighbor correlations, one value for
#'   each `k`. Items are named `mnc<k>`, where `<k>` refers to the values
#'   provided in the `k` parameter. If `ret_extra = TRUE`, then a list is
#'   returned containing:
#'
#'   * `nn_in`: the nearest neighbor graph for `Xin`.
#'   * `nn_out`: the nearest neighbor graph for `Xout`.
#'   * `mnc`: the vector of mutual neighbor correlations.
#'   * `mutual_neighbor_in`: a matrix of input mutual-neighbor counts, one
#'   column per `k`.
#'   * `mutual_neighbor_out`: a matrix of output mutual-neighbor counts, one
#'   column per `k`.
#'
#' @references The `soccur` measure in
#' [drnb](https://github.com/jlmelville/drnb) counts each point's reciprocal
#' neighbors and correlates the two sets of counts.
#' @seealso [nn_preservation()] for neighbor-identity preservation and
#'   [local_radius_correlation()] for local scale preservation.
#' @examples
#' iris_pca <- stats::prcomp(iris[, -5], rank. = 2, scale = FALSE, retx = TRUE)$x
#' mutual_neighbor_correlation(
#'   iris[, -5],
#'   iris_pca,
#'   k = 15,
#'   nn_method_in = "brute"
#' )
#'
#' cached <- mutual_neighbor_correlation(
#'   iris[, -5],
#'   iris_pca,
#'   k = c(15, 30),
#'   nn_method_in = "brute",
#'   ret_extra = TRUE
#' )
#' mutual_neighbor_correlation(cached$nn_in, cached$nn_out, k = c(15, 30))
#' @export
mutual_neighbor_correlation <- function(
  Xin,
  Xout,
  k = 15,
  method = c("pearson", "spearman"),
  nn_method_in = "auto",
  metric_in = "sqeuclidean",
  nn_method_out = "auto",
  metric_out = "sqeuclidean",
  is_transposed = FALSE,
  n_threads = 0,
  verbose = FALSE,
  ret_extra = FALSE,
  nn_args_in = list(),
  nn_args_out = list(),
  min_search_k = 30L
) {
  k <- validate_positive_integer_vector(k, "k")
  n_threads <- validate_n_threads(n_threads)
  method <- match.arg(method)
  ret_extra <- validate_scalar_logical(ret_extra, "ret_extra")
  graphs <- resolve_nn_pair(
    Xin,
    Xout,
    max(k),
    nn_method_in,
    metric_in,
    nn_method_out,
    metric_out,
    is_transposed,
    n_threads,
    verbose,
    nn_args_in,
    nn_args_out,
    min_search_k,
    require_dist = FALSE
  )
  nn_in <- graphs$nn_in
  nn_out <- graphs$nn_out

  mutual_neighbor_in <- mutual_neighbor_values(nn_in, k)
  mutual_neighbor_out <- mutual_neighbor_values(nn_out, k)
  colnames(mutual_neighbor_in) <- paste0("mnc", k)
  colnames(mutual_neighbor_out) <- paste0("mnc", k)

  mnc <- vapply(
    seq_along(k),
    function(i) {
      local_scale_correlation(
        mutual_neighbor_in[, i],
        mutual_neighbor_out[, i],
        method
      )
    },
    numeric(1)
  )
  names(mnc) <- paste0("mnc", k)

  if (ret_extra) {
    list(
      nn_in = nn_in,
      nn_out = nn_out,
      mnc = mnc,
      mutual_neighbor_in = mutual_neighbor_in,
      mutual_neighbor_out = mutual_neighbor_out
    )
  } else {
    mnc
  }
}

local_radius_values <- function(nn_graph, k, statistic) {
  dist <- nn_graph$dist
  vapply(
    k,
    function(ki) {
      if (statistic == "radius") {
        dist[, ki]
      } else {
        rowMeans(dist[, seq_len(ki), drop = FALSE])
      }
    },
    numeric(nrow(dist))
  )
}

mutual_neighbor_values <- function(nn_graph, k) {
  idx <- nn_graph$idx
  vapply(
    k,
    function(ki) mutual_neighbor_counts_cpp(idx, ki),
    integer(nrow(idx))
  )
}

local_scale_correlation <- function(x, y, method) {
  if (length(unique(x)) < 2L || length(unique(y)) < 2L) {
    return(NA_real_)
  }
  unname(stats::cor(x = x, y = y, method = method))
}

get_nn_provider <- function(nn_method) {
  switch(
    nn_method,
    brute = rnndescent::brute_force_knn,
    nnd = rnndescent::nnd_knn,
    stop("unknown method '", nn_method, "'")
  )
}

validate_nn_backend_args <- function(nn_args, nn_method, name) {
  nn_provider <- get_nn_provider(nn_method)
  provider_args <- c(
    list(
      data = quote(data),
      k = quote(k),
      metric = quote(metric),
      n_threads = quote(n_threads),
      verbose = quote(verbose),
      obs = quote(obs)
    ),
    nn_args
  )
  tryCatch(
    match.call(
      definition = nn_provider,
      call = as.call(c(list(quote(nn_provider)), provider_args)),
      expand.dots = FALSE
    ),
    error = function(error) {
      stop(
        name,
        " contains a control not accepted by nn_method '",
        nn_method,
        "': ",
        conditionMessage(error),
        call. = FALSE
      )
    }
  )
  invisible(nn_args)
}

prepare_nn_search <- function(x, method, args, fallback, name) {
  if (is.list(x) && !is.data.frame(x)) {
    return(NULL)
  }
  auto <- identical(unname(method), "auto")
  if (auto) {
    method <- fallback
  }
  # Validate both sides before searching. Backend options select the
  # previous default on that side, so none are lost to the tree.
  validate_nn_backend_args(args, method, name)
  list(method = method, try_kdtree = auto && !length(args))
}

compute_nn_graph <-
  function(
    X,
    k,
    nn_method,
    metric,
    n_threads,
    verbose,
    obs,
    nn_args,
    min_search_k,
    try_kdtree
  ) {
    n_obs <- if (obs == "C") ncol(X) else nrow(X)
    n_features <- if (obs == "C") nrow(X) else ncol(X)
    check_k_for_n_obs(k, n_obs)
    if (
      try_kdtree &&
        is.matrix(X) &&
        n_features %in% 2:3 &&
        metric %in% c("euclidean", "sqeuclidean") &&
        "kdtree_knn" %in% getNamespaceExports("rnndescent")
    ) {
      kdtree_knn <- getExportedValue("rnndescent", "kdtree_knn")
      graph <- kdtree_knn(X, k, exclude_self = TRUE, obs = obs)
      if (metric == "sqeuclidean") {
        graph$dist <- graph$dist^2
      }
      return(graph)
    }

    init <- nn_args[["init"]]
    if (nn_method == "nnd" && (is.null(init) || is.character(init))) {
      k <- min(n_obs - 1L, max(k, min_search_k))
    }
    nnfun <- get_nn_provider(nn_method)
    do.call(
      nnfun,
      c(
        list(
          data = X,
          k = k + 1L,
          metric = metric,
          n_threads = n_threads,
          verbose = verbose,
          obs = obs
        ),
        nn_args
      )
    )
  }

resolve_nn_pair <- function(
  Xin,
  Xout,
  k,
  nn_method_in,
  metric_in,
  nn_method_out,
  metric_out,
  is_transposed,
  n_threads,
  verbose,
  nn_args_in,
  nn_args_out,
  min_search_k,
  require_dist
) {
  is_transposed <- validate_scalar_logical(is_transposed, "is_transposed")
  verbose <- validate_scalar_logical(verbose, "verbose")
  min_search_k <- validate_positive_integer(min_search_k, "min_search_k")
  nn_args_in <- validate_nn_args(nn_args_in, "nn_args_in")
  nn_args_out <- validate_nn_args(nn_args_out, "nn_args_out")
  input <- prepare_nn_search(Xin, nn_method_in, nn_args_in, "nnd", "nn_args_in")
  output <- prepare_nn_search(
    Xout,
    nn_method_out,
    nn_args_out,
    "brute",
    "nn_args_out"
  )

  resolve <- function(x, search, metric, args, name) {
    report_progress("Getting neighbor graph for ", name, verbose = verbose)
    resolve_nn_graph(
      x,
      k,
      search$method,
      metric,
      is_transposed,
      n_threads,
      verbose,
      args,
      min_search_k,
      name,
      require_dist,
      try_kdtree = search$try_kdtree
    )
  }
  nn_in <- resolve(Xin, input, metric_in, nn_args_in, "Xin")
  nn_out <- resolve(Xout, output, metric_out, nn_args_out, "Xout")
  if (nrow(nn_in$idx) != nrow(nn_out$idx)) {
    stop(
      "Xin and Xout neighbor graphs must have the same number of rows",
      call. = FALSE
    )
  }
  list(nn_in = nn_in, nn_out = nn_out)
}

resolve_nn_graph <-
  function(
    X,
    k = 15,
    nn_method,
    metric,
    is_transposed,
    n_threads,
    verbose,
    nn_args,
    min_search_k,
    name = "Nearest-neighbor graph",
    require_dist = FALSE,
    try_kdtree = FALSE
  ) {
    if (is.list(X) && !is.data.frame(X)) {
      prepare_supplied_nn_graph(
        X,
        k = k,
        name = name,
        require_dist = require_dist,
        warn_self = TRUE
      )
    } else {
      X <- prepare_input_matrix(X, name = name, allow_sparse = TRUE)
      nn_graph <- compute_nn_graph(
        X = X,
        k = k,
        nn_method = nn_method,
        metric = metric,
        n_threads = n_threads,
        verbose = verbose,
        obs = if (is_transposed) "C" else "R",
        nn_args = nn_args,
        min_search_k = min_search_k,
        try_kdtree = try_kdtree
      )
      if (metric %in% c("correlation", "cosine")) {
        nn_graph <- fix_angular_graph(nn_graph, X, is_transposed)
      }
      prepare_supplied_nn_graph(
        nn_graph,
        k = k,
        name = name,
        require_dist = require_dist,
        warn_self = FALSE
      )
    }
  }

# rnndescent 0.3.0 computes graph distances in single precision.
# Only adjust computed values. Supplied graphs retain strict validation.
fix_angular_graph <- function(graph, x, is_transposed) {
  d <- graph$dist
  if (any(!is.finite(d))) {
    stop("Nonfinite computed distance", call. = FALSE)
  }
  d[d < 0] <- 0
  d[d > 2] <- 2

  # A dot product and a cached norm can round differently. Use totals
  # to rule out unequal observations, then compare coordinates in batches.
  sparse <- methods::is(x, "sparseMatrix")
  if (is_transposed) {
    totals <- if (sparse) Matrix::colSums else colSums
    observations <- function(i) x[, i, drop = FALSE]
  } else {
    totals <- if (sparse) Matrix::rowSums else rowSums
    observations <- function(i) x[i, , drop = FALSE]
  }
  sums <- totals(x)
  possible_duplicates <- anyDuplicated(sums) > 0L
  rows <- seq_len(nrow(d))
  reorder <- logical(nrow(d))
  for (j in seq_len(ncol(d))) {
    other <- graph$idx[, j]
    d[other == rows, j] <- 0
    if (possible_duplicates) {
      check <- which(d[, j] > 0 & sums == sums[other])
      if (length(check)) {
        different <- observations(check) != observations(other[check])
        d[check[totals(different) == 0], j] <- 0
      }
    }
    if (j > 1L) {
      reorder <- reorder | (d[, j] == 0 & d[, j - 1L] > 0)
    }
  }

  # A newly zero distance can precede a slightly more distant neighbor.
  for (i in which(reorder)) {
    ord <- order(d[i, ])
    d[i, ] <- d[i, ord]
    graph$idx[i, ] <- graph$idx[i, ord]
  }
  graph$dist <- d
  graph
}

check_nn_graph_width <- function(width, k, name) {
  if (width < k) {
    stop(
      name,
      " does not contain at least ",
      k,
      " non-self neighbors in every row",
      call. = FALSE
    )
  }
}

validate_nn_graph <- function(graph, name, k) {
  if (!is.list(graph) || is.null(graph$idx) || !is.matrix(graph$idx)) {
    stop(
      name,
      " must be a nearest-neighbor graph: a list with matrix element 'idx' ",
      "and optional matrix element 'dist' with matching dimensions",
      call. = FALSE
    )
  }
  if (!is.null(graph$dist)) {
    if (!is.matrix(graph$dist)) {
      stop(name, " dist must be a matrix", call. = FALSE)
    }
    if (!all(dim(graph$idx) == dim(graph$dist))) {
      stop(name, " idx and dist must have matching dimensions", call. = FALSE)
    }
  }
  idx <- graph$idx
  if (!is.numeric(idx)) {
    stop(name, " idx must be a numeric matrix", call. = FALSE)
  }
  if (nrow(idx) == 0L || ncol(idx) == 0L) {
    stop(name, " idx must have at least one row and one column", call. = FALSE)
  }
  check_k_for_n_obs(k, nrow(idx))
  check_nn_graph_width(ncol(idx), k, name)
  check <- scan_neighbor_indices(idx)
  if (check$non_integer) {
    stop(name, " idx must contain finite integer indices", call. = FALSE)
  }
  if (check$out_of_range) {
    stop(
      name,
      " idx values must be between 1 and the number of graph rows",
      call. = FALSE
    )
  }
  if (check$duplicate) {
    stop(
      name,
      " idx must not contain duplicate indices within a row",
      call. = FALSE
    )
  }
  check$self
}

check_nn_graph_dist_values <- function(dist, name) {
  if (!is.numeric(dist)) {
    stop(name, " dist must be a numeric matrix", call. = FALSE)
  }
  if (anyNA(dist) || any(!is.finite(dist))) {
    stop(name, " dist must contain finite distances", call. = FALSE)
  }
  if (any(dist < 0)) {
    stop(name, " dist must contain non-negative distances", call. = FALSE)
  }
  for (j in seq_len(ncol(dist))[-1L]) {
    if (any(dist[, j] < dist[, j - 1L])) {
      stop(
        name,
        " dist must be non-decreasing within each row",
        call. = FALSE
      )
    }
  }
  invisible(dist)
}

check_k_for_n_obs <- function(k, n_obs) {
  if (k > n_obs - 1L) {
    stop(
      "k cannot be larger than the number of non-self observations",
      call. = FALSE
    )
  }
  invisible(k)
}

prepare_supplied_nn_graph <- function(
  graph,
  k,
  name = "Nearest-neighbor graph",
  require_dist = FALSE,
  warn_self = TRUE
) {
  self <- validate_nn_graph(graph, name, k)
  if (require_dist && is.null(graph$dist)) {
    stop(
      name,
      " must contain a 'dist' matrix for local radius correlation",
      call. = FALSE
    )
  }
  if (require_dist) {
    check_nn_graph_dist_values(graph$dist, name)
  }
  if (self && warn_self) {
    warning(
      name,
      " contains self-neighbors; stripping row self-indices. ",
      "Provide self-excluded graphs to avoid this warning.",
      call. = FALSE
    )
  }

  idx <- graph$idx
  dist <- graph$dist
  if (!self) {
    if (ncol(idx) > k) {
      idx <- idx[, seq_len(k), drop = FALSE]
      if (!is.null(dist)) dist <- dist[, seq_len(k), drop = FALSE]
    }
    graph$idx <- unname(idx)
    if (!is.null(dist)) {
      graph$dist <- unname(dist)
    }
    return(graph)
  }
  # At least one row loses its self-index, and no row can lose more than one.
  check_nn_graph_width(ncol(idx) - 1L, k, name)
  n <- nrow(idx)
  idx_out <- matrix(idx[NA_integer_], nrow = n, ncol = k)
  dist_out <- if (!is.null(dist)) {
    matrix(dist[NA_integer_], nrow = n, ncol = k)
  }

  for (i in seq_len(n)) {
    non_self <- which(idx[i, ] != i)
    keep <- non_self[seq_len(k)]
    idx_out[i, ] <- idx[i, keep]
    if (!is.null(dist)) {
      dist_out[i, ] <- dist[i, keep]
    }
  }

  graph$idx <- idx_out
  if (!is.null(dist)) {
    graph$dist <- dist_out
  }
  graph
}
