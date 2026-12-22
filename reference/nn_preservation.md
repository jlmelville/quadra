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
  nn_method_in = "nnd",
  metric_in = "sqeuclidean",
  nn_method_out = "brute",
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

## Details

By default, Quadra uses approximate nearest neighbor descent for `Xin`
and brute force for `Xout`. If the input search misses a neighbor, even
comparing the same coordinates with themselves can give a score below
one. For small datasets, use `nn_method_in = "brute"`.

For finer control of the nearest neighbor calculations, you can pass
extra arguments to those functions via the `nn_args_in` and
`nn_args_out` lists. See the documentation for the
[`rnndescent::brute_force_knn()`](https://jlmelville.github.io/rnndescent/reference/brute_force_knn.html)
and
[`rnndescent::nnd_knn()`](https://jlmelville.github.io/rnndescent/reference/nnd_knn.html)
functions for more details.

Each `nn_args_*` value must have unique, nonempty, nonmissing names and
cannot contain `X`, `data`, `k`, `metric`, `nn_method`, `n_threads`,
`verbose`, `min_search_k` or `obs`. Other arguments must be accepted by
the selected backend. Supplied graphs ignore them.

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

Supplied graphs use the first `k` retained indices exactly as ordered,
so tie handling comes from the graph provider or caller. Internally
calculated graphs request one extra candidate to allow for the
observation itself. Even a brute-force search can split a tie at the
neighborhood boundary if the computed distances differ through rounding.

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
nn_preservation(x, x, k = 1, min_search_k = 1)
#>  nnp1 
#> 0.004 
set.seed(451)
nn_preservation(x, x, k = 1)
#> nnp1 
#>    1 

# For Iris, brute force is inexpensive in both spaces.
res <- nn_preservation(
  iris[, -5], iris_pca, k = c(15, 30), nn_method_in = "brute",
  ret_extra = TRUE
)
plot(iris_pca, col = rainbow(16)[1 + round(res$nnpv$nnp15 * 15)], pch = 19)

nn_preservation(res$nn_in, iris_pca, k = c(2, 5, 10))
#>      nnp2      nnp5     nnp10 
#> 0.4566667 0.6400000 0.7346667 
```
