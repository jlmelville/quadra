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
  nn_method_in = "nnd",
  metric_in = "euclidean",
  nn_method_out = "brute",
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

  the nearest neighbor method to calculate the neighbors of `Xin`. Can
  be one of `"brute"` (brute force calculation) or `"nnd"`, the nearest
  neighbor descent method of Dong and co-workers (2011).

- metric_in:

  the distance calculation to apply to `Xin`. One of `"euclidean"`,
  `"sqeuclidean"` (squared Euclidean), `"cosine"`, `"manhattan"`,
  `"correlation"` (1 minus the Pearson correlation), or `"hamming"`.
  Euclidean and squared Euclidean have the same exact neighbor ordering,
  but an approximate search can still differ because of approximation or
  ties.

- nn_method_out:

  the nearest neighbor method to calculate the neighbors of `Xout`. See
  `nn_method_in` for details.

- metric_out:

  the distance metric to apply to `Xout`. See `metric_in` for details.

- is_transposed:

  if `TRUE` then `Xin` and `Xout` are assumed to have been passed in
  transposed format, i.e. with one observation per column. Otherwise,
  `Xin` and `Xout` will be transposed. For large datasets, transposing
  can be slow, so if this function will be called multiple times with
  the same input data, it is more efficient to transpose the input data
  once outside of this function and set `is_transposed = TRUE`.

- n_threads:

  the maximum number of threads to use. `0` or `1` runs serially.

- verbose:

  if `TRUE`, log information about the calculation to the console.

- ret_extra:

  if `TRUE`, additionally return the nearest neighbor graphs for `Xin`
  and `Xout`.

- nn_args_in:

  named list of extra arguments for the selected nearest-neighbor method
  for `Xin`. See Details for naming and routing rules.

- nn_args_out:

  named list of extra arguments accepted by the selected
  nearest-neighbor method for `Xout`, with the same naming and ownership
  rules as `nn_args_in`.

- min_search_k:

  Minimum number of neighbors to request for an approximate search,
  before adding one for self. The search uses the larger of this value
  and `max(k)`, up to the number of other rows. Set to `1` to let `k`
  alone determine the width. Brute force, supplied graphs and searches
  initialized with a graph ignore this setting.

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

To use the defaults from quadra 0.5.0 and earlier with coordinates, set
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
