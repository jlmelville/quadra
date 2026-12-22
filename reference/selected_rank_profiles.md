# Score Input Neighbors at Selected Neighborhood Sizes

For each query, find where its closest input neighbors rank in each
embedding. Use `rank_neighbors()` to save these neighbors when comparing
embeddings across calls.

## Usage

``` r
selected_rank_profiles(
  Xin,
  embeddings,
  k,
  mrre = FALSE,
  query_rows = NULL,
  n_threads = 0
)

rank_neighbors(Xin, k, query_rows = NULL, n_threads = 0)
```

## Arguments

- Xin:

  Dense reference coordinates with observations in rows, or a
  nearest-neighbor graph in
  [`nn_preservation()`](https://jlmelville.github.io/quadra/reference/nn_preservation.md)
  format. For `selected_rank_profiles()` you can also supply a
  `rank_neighbors()` result.

- embeddings:

  A nonempty list of dense coordinate matrices or data frames with the
  same observations in the same order as `Xin`. Pass `list(y)` for a
  single embedding. Nonnumeric data-frame columns are ignored. All
  coordinate values must be finite.

- k:

  Unique positive neighborhood sizes less than half the number of
  observations. A saved reference must contain at least `max(k)`
  neighbors per query.

- mrre:

  Include the mean relative rank error for input neighbors?

- query_rows:

  Unique one-based positions of the observations to score. Defaults to
  all rows. When reusing a `rank_neighbors()` result, leave this as
  `NULL` to use the queries saved with it.

- n_threads:

  Number of threads for processing queries. Both zero (the default) and
  one use a single thread.

## Value

`rank_neighbors()` returns a list of class `quadra_rank_neighbors`
containing `neighbors` (one row of ordered, non-self indices per query),
`query_rows` and the full observation count `n_obs`. Printing the result
shows how many observations you queried and the largest `k` you can
score without repeating the search. Use `ref$neighbors` to see the
indices for a saved reference `ref`.

`selected_rank_profiles()` returns one list per embedding, preserving
names and order. Each contains matrices of `continuity`, RNX (`curve`),
shared neighbor counts (`retained`) and, when requested, `mrre_input`.
Rows follow the queries and columns follow `k`. Higher continuity and
RNX indicate better agreement. Lower MRRE indicates smaller rank
changes.

## Details

With coordinates, the results match the corresponding fields of
[`exact_rank_profiles()`](https://jlmelville.github.io/quadra/reference/exact_rank_profiles.md).
Each query competes against all other rows, with Euclidean distance ties
broken by row order. Keep all rows in every map even when scoring only a
few queries.

For a graph, supply one row per observation in nearest-first order.
After removing self-neighbors, Quadra treats column positions as input
ranks. Only the embedding ranks are computed from coordinates. Missed
neighbors or a different tie order can change the scores, even for
identical maps.

Preparing neighbors from coordinates scans the full input once per query
and keeps only the first `max(k)` neighbors. For repeated comparisons,
prepare once at the largest size you need. The saved indices use
`max(k)` integers per query. Two-dimensional maps can use a counted
kd-tree to find several ranks in one traversal. Other maps use distance
scans. Use
[`exact_rank_profiles()`](https://jlmelville.github.io/quadra/reference/exact_rank_profiles.md)
for trustworthiness, MRRE for output neighbors or RNX AUC across all
scales.

## Examples

``` r
x <- as.matrix(iris[, 1:4])
y <- prcomp(x)$x[, 1:2]
ref <- rank_neighbors(x, k = 15, query_rows = seq(1, nrow(x), by = 3))
ref
#> <quadra_rank_neighbors> 50 of 150 observations queried, max k = 15
scores <- selected_rank_profiles(ref, list(PCA = y), k = c(5, 15))
colMeans(scores$PCA$continuity)
#>        k5       k15 
#> 0.9894930 0.9920525 
# Reuse the same queries and neighbors for another map
other <- selected_rank_profiles(ref, list(petals = x[, 3:4]), k = 5)
colMeans(other$petals$continuity)
#>        k5 
#> 0.9485352 
```
