# Random Pair Distance Stress

Returns the root mean squared difference between matched sampled input
and output distances. By default, both spaces use squared Euclidean
distances and each distance vector is scaled separately to `[0, 1]`.

## Usage

``` r
random_pair_distance_stress(
  Xin,
  Xout,
  n_pairs = 1000,
  metric_in = "sqeuclidean",
  metric_out = "sqeuclidean",
  range_scale = TRUE,
  is_transposed = FALSE,
  n_threads = 0,
  pairs = NULL,
  ret_extra = FALSE
)
```

## Arguments

- Xin:

  Input data, with observations in rows by default. Data must be dense
  and finite; nonnumeric data-frame columns are ignored.

- Xout:

  Output data, with the same input conventions and number of
  observations as `Xin`.

- n_pairs:

  Number of pairs to sample.

- metric_in:

  Distance metric for `Xin`. One of `"euclidean"`, `"sqeuclidean"`
  (squared Euclidean), `"cosine"`, `"manhattan"`, `"correlation"` (1
  minus the Pearson correlation), or `"hamming"`.

- metric_out:

  Distance metric for `Xout`. See `metric_in` for details.

- range_scale:

  Whether to scale each distance vector to `[0, 1]` using its own
  minimum and maximum. Set to `FALSE` to keep the original scale.

- is_transposed:

  Whether observations are stored in columns rather than rows.

- n_threads:

  Maximum number of threads to use. `0` or `1` runs serially.

- pairs:

  Optional one-based matrix with one pair per row. The endpoints in each
  row must differ. If supplied, `n_pairs` is ignored.

- ret_extra:

  Whether to return the pairs and their raw distances.

## Value

The stress, or a list with `stress`, `pairs`, `distance_in`, and
`distance_out` when `ret_extra = TRUE`.

## Details

`Xin` and `metric_in` define the reference geometry. Supply `pairs` to
reuse exact comparisons, or reset the R seed and keep `n_threads` fixed.

With `range_scale = TRUE`, constant distance vectors scale to zero.
Inspect raw distances with `ret_extra = TRUE` when collapse or absolute
scale is a concern.

## Choosing distances

For ordinary Euclidean distances, set `metric_in = "euclidean"` and
`metric_out = "euclidean"`. These are the defaults in
[`random_pair_distance_band_profile()`](https://jlmelville.github.io/quadra/reference/random_pair_distance_band_profile.md).
Use the same `pairs` when comparing the two choices. Squaring changes
the relative sizes of distances and preserves their order in exact
arithmetic. Rounding can change ties.

## Numerical failures

A nonfinite computed distance causes an error, even with finite
coordinates. Finite distances alone do not guarantee accuracy at extreme
coordinate scales.

## Cosine and correlation distances

For a nonzero row `x`, the cosine distance from `x` to `2 * x` is zero.
For a nonconstant row `x`, the correlation distance from `x` to `x + 1`
is zero. Rounding can give either pair a small positive distance. A
genuine difference can be just as small, so check the original
coordinates before treating a small distance as zero.

## Scaling

For large datasets, use the full coordinates and set `n_pairs` to a
total sample size. Distance calculations and stored distances scale with
the number of sampled pairs. Reuse `pairs` across embeddings. Supplying
every unordered pair makes both the pair count and distance work
quadratic.

## References

The approximate stress calculation in
[drnb](https://github.com/jlmelville/drnb) inspired this measure. Quadra
samples pairs and takes a root mean square, scaling each set of
distances to its own range by default.

## See also

[`random_pair_distance_correlation()`](https://jlmelville.github.io/quadra/reference/random_pair_distance_correlation.md),
[`random_pair_distance_emd()`](https://jlmelville.github.io/quadra/reference/random_pair_distance_emd.md),
and
[`random_triplet_accuracy()`](https://jlmelville.github.io/quadra/reference/random_triplet_accuracy.md)
for other measures of global structure preservation.

## Examples

``` r
iris_x <- iris[, -5]
iris_pca2 <- stats::prcomp(iris_x, rank. = 2, scale = FALSE, retx = TRUE)$x
set.seed(42)
pairs <- sample_pairs(nrow(iris_x), n_pairs = 1000)
random_pair_distance_stress(iris_x, iris_pca2, pairs = pairs)
#> [1] 0.006389384
random_pair_distance_stress(
  iris_x, iris_pca2, pairs = pairs,
  metric_in = "euclidean", metric_out = "euclidean"
)
#> [1] 0.01612225
```
