# Local Radius Correlation

Compares the local scale around each observation in the input data and
embedding. For coordinates, the default is Spearman's correlation
between Euclidean distances to the `k`th nearest non-self neighbor in
each space.

## Usage

``` r
local_radius_correlation(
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
)
```

## Arguments

- Xin:

  the input data (usually high-dimensional), a matrix or data frame with
  one observation per row, or if `is_transposed = TRUE`, one observation
  per column. Alternatively, it can be a pre-computed nearest neighbor
  graph with `idx` and `dist` matrix elements. If `Xin` is a data frame,
  nonnumeric columns are ignored.

- Xout:

  the output data (usually lower dimensional than `Xin`), a matrix or
  data frame with one observation per row, or if `is_transposed = TRUE`,
  one observation per column. Alternatively, it can be a pre-computed
  nearest neighbor graph with `idx` and `dist` matrix elements. If
  `Xout` is a data frame, nonnumeric columns are ignored.

- k:

  the number of nearest neighbors to use. Can be a numeric vector, in
  which case the local radius correlation is calculated for each value
  separately.

- statistic:

  the local scale statistic. `"radius"` uses the distance to the `k`th
  nearest neighbor. `"mean"` uses the mean distance to the first `k`
  nearest neighbors.

- method:

  correlation method, either `"spearman"` or `"pearson"`.

- log:

  if `TRUE`, log the radii or mean distances before calculating the
  correlation.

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

A named numeric vector of local radius correlations, one value for each
`k`. Items are named `lrc<k>`, where `<k>` refers to the values provided
in the `k` parameter. If `ret_extra = TRUE`, then a list is returned
containing:

- `nn_in`: the nearest neighbor graph for `Xin`.

- `nn_out`: the nearest neighbor graph for `Xout`.

- `lrc`: the vector of local radius correlations.

- `scale_in` and `scale_out`: matrices of the radii or mean distances
  used in the correlation, one column per `k`, logged if `log = TRUE`.

## Details

This is a local scale diagnostic, not a density estimator. A high value
means observations with small or large local radii in the input data
tend to have small or large local radii in the output embedding. It
complements
[`nn_preservation()`](https://jlmelville.github.io/quadra/reference/nn_preservation.md),
which measures whether neighbor identities are preserved.

To use the default distances from quadra 0.5.0 with coordinates, set
`metric_in = "sqeuclidean"` and `metric_out = "sqeuclidean"`. Squaring
can change Pearson correlation and the ranking of mean distances. It
preserves the ranks of individual radii when neighbors and ties stay the
same.

If either local-radius vector is constant, the correlation is undefined
and the corresponding result is `NA_real_`. If `log = TRUE`, all
selected local radius values must be positive, so duplicate points that
produce zero local radii should be handled before requesting a log-scale
comparison.

With cosine or correlation distance, rounding can make some zero radii
positive and produce a correlation even when all radii should be zero.
Use `ret_extra = TRUE` to inspect `scale_in` and `scale_out`.

## Reusing neighbor graphs

A supplied graph must contain matching `idx` and `dist` matrices in
nearest-first order. Quadra uses the stored distances as supplied. It
ignores `metric_in` for a graph supplied as `Xin` and `metric_out` for a
graph supplied as `Xout`. Either argument can still be coordinates.

[`nn_preservation()`](https://jlmelville.github.io/quadra/reference/nn_preservation.md)
and
[`mutual_neighbor_correlation()`](https://jlmelville.github.io/quadra/reference/mutual_neighbor_correlation.md)
store squared Euclidean distances by default. To reuse their graphs with
ordinary distances, request `metric_in = "euclidean"` and
`metric_out = "euclidean"` when building the graphs. With
`statistic = "mean"`, quadra averages the stored distances, so a graph
of squared distances gives a mean of squares.

Generated graphs exclude self-neighbors. Quadra removes self-neighbors
from supplied graphs with a warning.

## Raw Input Handling

Nonnumeric data-frame columns are ignored. Supported sparse matrices are
passed to `rnndescent` without densification.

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

## Cosine and correlation distances

For a nonzero row `x`, the cosine distance from `x` to `2 * x` is zero.
For a nonconstant row `x`, the correlation distance from `x` to `x + 1`
is zero. Rounding can give either pair a small positive distance. A
genuine difference can be just as small, so check the original
coordinates before treating a small distance as zero.

## References

Narayan, Berger and Cho (2021) compare local radii to assess density
preservation in den-SNE and densMAP. Quadra uses the distance to the kth
neighbor or the mean of the first k neighbor distances.
[doi:10.1038/s41587-020-00801-7](https://doi.org/10.1038/s41587-020-00801-7)

## See also

[`nn_preservation()`](https://jlmelville.github.io/quadra/reference/nn_preservation.md)
for neighbor-identity preservation and
[`trustworthiness()`](https://jlmelville.github.io/quadra/reference/trustworthiness.md)
for exact rank-penalty neighborhood preservation on distance matrices.

## Examples

``` r
iris_pca <- stats::prcomp(iris[, -5], rank. = 2, scale = FALSE, retx = TRUE)$x
local_radius_correlation(
  iris[, -5],
  iris_pca,
  k = 15,
  nn_method_in = "brute"
)
#>     lrc15 
#> 0.8930213 

cached <- local_radius_correlation(
  iris[, -5],
  iris_pca,
  k = c(15, 30),
  nn_method_in = "brute",
  ret_extra = TRUE
)
local_radius_correlation(cached$nn_in, cached$nn_out, k = c(15, 30))
#>     lrc15     lrc30 
#> 0.8930213 0.9397574 
```
