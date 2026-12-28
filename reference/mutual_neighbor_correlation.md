# Mutual Neighbor Correlation

Compares the mutual-neighbor count pattern in the input data and output
embedding. For each observation, its mutual-neighbor count is the number
of its first `k` nearest non-self neighbors that also include the
observation among their first `k` nearest non-self neighbors.

## Usage

``` r
mutual_neighbor_correlation(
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

  the number of nearest neighbors to use. Can be a numeric vector, in
  which case the mutual neighbor correlation is calculated for each
  value separately.

- method:

  correlation method, either `"pearson"` or `"spearman"`.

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

A named numeric vector of mutual neighbor correlations, one value for
each `k`. Items are named `mnc<k>`, where `<k>` refers to the values
provided in the `k` parameter. If `ret_extra = TRUE`, then a list is
returned containing:

- `nn_in`: the nearest neighbor graph for `Xin`.

- `nn_out`: the nearest neighbor graph for `Xout`.

- `mnc`: the vector of mutual neighbor correlations.

- `mutual_neighbor_in`: a matrix of input mutual-neighbor counts, one
  column per `k`.

- `mutual_neighbor_out`: a matrix of output mutual-neighbor counts, one
  column per `k`.

## Details

This is a local graph diagnostic, not a replacement for nearest-neighbor
preservation. A high value means observations with many or few
mutual-neighbor relationships in the input graph tend to have many or
few mutual-neighbor relationships in the output graph. It complements
[`nn_preservation()`](https://jlmelville.github.io/quadra/reference/nn_preservation.md),
which measures whether neighbor identities are preserved directly.

`Xin` and `Xout` can be raw observation matrices or pre-computed nearest
neighbor graphs. Unlike
[`local_radius_correlation()`](https://jlmelville.github.io/quadra/reference/local_radius_correlation.md),
supplied nearest-neighbor graphs only need an `idx` matrix because this
metric uses neighbor identities, not distances. Graphs calculated by
this function are self-excluded. Older cached self-inclusive graphs are
detected and stripped with a warning.

Supplied graphs follow
[`nn_preservation()`](https://jlmelville.github.io/quadra/reference/nn_preservation.md)
ordering and self-neighbor rules; supported sparse inputs pass through
to `rnndescent`. Exact Euclidean and squared-Euclidean searches are
order equivalent, subject to ties and approximation.

If either mutual-neighbor count vector is constant, the correlation is
undefined and the corresponding result is `NA_real_`.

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

The `soccur` measure in [drnb](https://github.com/jlmelville/drnb)
counts each point's reciprocal neighbors and correlates the two sets of
counts.

## See also

[`nn_preservation()`](https://jlmelville.github.io/quadra/reference/nn_preservation.md)
for neighbor-identity preservation and
[`local_radius_correlation()`](https://jlmelville.github.io/quadra/reference/local_radius_correlation.md)
for local scale preservation.

## Examples

``` r
iris_pca <- stats::prcomp(iris[, -5], rank. = 2, scale = FALSE, retx = TRUE)$x
mutual_neighbor_correlation(
  iris[, -5],
  iris_pca,
  k = 15,
  nn_method_in = "brute"
)
#>     mnc15 
#> 0.7653062 

cached <- mutual_neighbor_correlation(
  iris[, -5],
  iris_pca,
  k = c(15, 30),
  nn_method_in = "brute",
  ret_extra = TRUE
)
mutual_neighbor_correlation(cached$nn_in, cached$nn_out, k = c(15, 30))
#>     mnc15     mnc30 
#> 0.7680180 0.9102906 
```
