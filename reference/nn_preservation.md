# Nearest Neighbor Preservation

What fraction of each observation's `k` nearest neighbors in the input
are still among its `k` nearest neighbors in the embedding? The score
averages this fraction over observations.

## Usage

``` r
nn_preservation(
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
)
```

## Arguments

- Xin:

  the input data (usually high-dimensional), a matrix or data frame with
  one observation per row, or if `is_transposed = TRUE`, one observation
  per column. Alternatively, it can be a pre-computed nearest neighbor
  graph. In the latter case, `nn_method_in`, `metric_in` and
  `nn_args_in` are ignored.

- Xout:

  the output data (usually lower dimensional than `Xin`), a matrix or
  data frame with one observation per row, or if `is_transposed = TRUE`,
  one observation per column. Alternatively, it can be a pre-computed
  nearest neighbor graph. In the latter case, `nn_method_out`,
  `metric_out` and `nn_args_out` are ignored.

- k:

  the number of nearest neighbors to score. Can be a numeric vector, in
  which case the preservation is calculated for each value separately.
  Values must be unique positive integers no larger than the number of
  non-self observations.

- nn_method_in:

  Neighbor search for `Xin`. Use `"auto"` (the default), `"brute"` for
  brute force or `"nnd"` for approximate neighbor descent. See 'Choosing
  a neighbor search'.

- metric_in:

  the distance calculation to apply to `Xin`. One of `"euclidean"`,
  `"sqeuclidean"` (squared Euclidean), `"cosine"`, `"manhattan"`,
  `"correlation"` (1 minus the Pearson correlation), or `"hamming"`.
  Euclidean and squared Euclidean have the same exact neighbor ordering,
  but an approximate search can still differ because of approximation or
  ties.

- nn_method_out:

  Neighbor search for `Xout`. The choices are `"auto"` (the default),
  `"brute"` and `"nnd"`. See 'Choosing a neighbor search'.

- metric_out:

  the distance metric to apply to `Xout`. See `metric_in` for details.

- is_transposed:

  Set to `TRUE` if observations are in columns. Supplied graphs always
  have one row per observation.

- n_threads:

  the maximum number of threads to use. `0` or `1` runs serially.

- verbose:

  if `TRUE`, log information about the calculation to the console.

- ret_extra:

  if `TRUE`, additionally return the nearest neighbor graphs for `Xin`
  and `Xout`.

- nn_args_in:

  Named list of extra search arguments for `Xin`. See 'Choosing a
  neighbor search'.

- nn_args_out:

  Named list of extra search arguments for `Xout`. See 'Choosing a
  neighbor search'.

- min_search_k:

  Minimum number of neighbors to request for an approximate search,
  before adding one for self. The search uses the larger of this value
  and `max(k)`, up to the number of other rows. Set to `1` to let `k`
  alone determine the width. Exact searches, supplied graphs and
  searches initialized with a graph ignore this setting.

## Value

the mean value of the intersection of the neighborhoods per observation
scaled between `0` (no neighbors in common) to `1` (all neighbors in
common). For unrelated output neighborhoods, the expected preservation
is approximately `k / (n - 1)`, where n is the number of observations.
If `k` is a vector, then the return value is a vector of the
preservations for each `k` in the order they were passed. If
`ret_extra = TRUE`, then a list is returned containing:

- `nn_in`: the nearest neighbor graph for `Xin`. See the 'Nearest
  Neighbor Graph Format' section for details.

- `nn_out`: the nearest neighbor graph for `Xout`. See the 'Nearest
  Neighbor Graph Format' section for details.

- `nnp`: the vector of nearest neighbor preservation values.

- `nnpv`: a list of vectors where each vector contains the individual
  neighbor preservation per observation. Items are named `nnp<k>`, where
  `<k>` refers to the values provided in the `k` parameter.

## Choosing a neighbor search

With `"auto"`, Quadra chooses a search separately for `Xin` and `Xout`.
For dense data with two or three features and Euclidean or squared
Euclidean distances, it uses the exact k-d tree if the installed
rnndescent exports `kdtree_knn()`. Otherwise it uses approximate
neighbor descent for `Xin` and brute force for `Xout`.

The tree uses one thread, works in double precision and draws no random
numbers. It orders neighbors by Euclidean distance, breaking ties by
observation index, then squares the returned distances if requested. The
other searches use single precision and can select different neighbors
near a tie. To use the previous search methods, set
`nn_method_in = "nnd"` and `nn_method_out = "brute"`.

With `"auto"`, a nonempty `nn_args_in` selects
[`rnndescent::nnd_knn()`](https://jlmelville.github.io/rnndescent/reference/nnd_knn.html)
for the input and a nonempty `nn_args_out` selects
[`rnndescent::brute_force_knn()`](https://jlmelville.github.io/rnndescent/reference/brute_force_knn.html)
for the output. For example, `nn_args_in = list(n_iters = 5)` only
affects the input search.

Each `nn_args_*` value must have unique, nonempty, nonmissing names and
cannot contain `X`, `data`, `k`, `metric`, `nn_method`, `n_threads`,
`verbose`, `min_search_k` or `obs`. Other arguments must be accepted by
the selected method. Supplied graphs bypass the search.

## Scaling

Brute force compares all pairs. Approximate search works with a graph
whose width affects how easily the search finds close neighbors. A very
narrow search can miss nearly all of them. Increasing the largest `k`
beyond `min_search_k` also widens the search and can change the scores
at smaller sizes.

For large datasets, check a sample of queries against all candidates
with brute force. The [MNIST
example](https://jlmelville.github.io/quadra/articles/mnist-pca-umap.html#spot-check-the-pixel-neighbor-search)
shows how to check recall. Parallel neighbor descent can return
different graphs even with the same seed and thread count. To compare
several embeddings, save the input graph with `ret_extra = TRUE` and
reuse it for each fit. The returned graph stores `max(k)` indices per
observation and the same number of distances when available.

## Nearest Neighbor Graph Format

Rather than provide the observations to `Xin` and `Xout`, pre-computed
nearest neighbor graphs can be provided. The format of the graph must be
a list containing:

- `idx` a matrix with one row per observation and distinct valid
  one-based indices in nearest-first order. All columns are checked
  before self-indices are removed and the first `k` non-self neighbors
  are retained.

- `dist` (optional) a matrix with the same dimensions as `idx`,
  containing the equivalent distances. This information is not actually
  used by the preservation function but is included in the output of the
  nearest neighbor calculation. So if you provide your own nearest
  neighbor data, this matrix does not need to be present.

Supplied graphs use the first `k` retained indices exactly as ordered.
Quadra excludes each observation by index. Other observations at the
same coordinates remain eligible.

## Cosine and correlation distances

For a nonzero row `x`, the cosine distance from `x` to `2 * x` is zero.
For a nonconstant row `x`, the correlation distance from `x` to `x + 1`
is zero. Rounding can give either pair a small positive distance. A
genuine difference can be just as small, so check the original
coordinates before treating a small distance as zero.

## Raw Input Handling

Nonnumeric data-frame columns are ignored. Supported sparse matrices are
passed to `rnndescent` without densification.

## References

Chen and Buja (2009) measure overlap by the fraction of neighbors
retained.
[doi:10.1198/jasa.2009.0111](https://doi.org/10.1198/jasa.2009.0111)

For the approximate search used to find those neighbors, see Dong, W.,
Moses, C., & Li, K. (2011, March). Efficient k-nearest neighbor graph
construction for generic similarity measures. In *Proceedings of the
20th international conference on World Wide Web* (pp. 577-586). ACM.
<https://doi.org/10.1145/1963405.1963487>.

## See also

The [rnndescent](https://github.com/jlmelville/rnndescent) package and
the
[`rnndescent::brute_force_knn()`](https://jlmelville.github.io/rnndescent/reference/brute_force_knn.html)
and
[`rnndescent::nnd_knn()`](https://jlmelville.github.io/rnndescent/reference/nnd_knn.html)
functions.

## Examples

``` r
iris_pca <- stats::prcomp(iris[, -5], rank. = 2, scale = FALSE, retx = TRUE)$x
# Compare a map with itself. Keep the scoring depth fixed and vary
# how many neighbors the approximate search has to work with.
set.seed(345)
x <- matrix(rnorm(4000), 2000, 2)
set.seed(451)
nn_preservation(x, x, k = 1, nn_method_in = "nnd", min_search_k = 1)
#>  nnp1 
#> 0.004 
set.seed(451)
nn_preservation(x, x, k = 1, nn_method_in = "nnd")
#> nnp1 
#>    1 

# Use brute force for the four Iris measurements and auto for the map.
res <- nn_preservation(
  iris[, -5], iris_pca, k = c(15, 30), nn_method_in = "brute",
  ret_extra = TRUE
)
plot(iris_pca, col = rainbow(16)[1 + round(res$nnpv$nnp15 * 15)], pch = 19)

nn_preservation(res$nn_in, iris_pca, k = c(2, 5, 10))
#>      nnp2      nnp5     nnp10 
#> 0.4566667 0.6400000 0.7346667 
```
