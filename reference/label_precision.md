# Same-Label Precision at k

What fraction of the first `k` neighbors share the query's label? This
measure is also called neighborhood hit. Each query contributes equally
to the mean. A query with a unique label scores zero at every cutoff
because none of its neighbors can match.

## Usage

``` r
label_precision(nn, labels, k = 15, query_rows = NULL, ret_extra = FALSE)
```

## Arguments

- nn:

  A nearest neighbor graph with one row per observation. Supply a list
  with an `idx` matrix of distinct one-based indices in nearest-first
  order, as returned in `nn_out` by
  [`nn_preservation()`](https://jlmelville.github.io/quadra/reference/nn_preservation.md).
  Quadra removes self-indices with a warning and uses the stored order
  to break ties. Distances are optional and do not affect the score.

- labels:

  A label vector without missing values, with one label per row of the
  supplied data.

- k:

  One or more distinct positive integers. Each row must have at least
  `max(k)` neighbors after removing the query itself.

- query_rows:

  Unique one-based row positions to score, in the order requested. The
  default scores every row. Only the query itself is excluded from its
  candidate pool.

- ret_extra:

  Whether to return each query's precision as well as the mean.

## Value

A named vector of mean precisions in the requested order of `k`. With
`ret_extra = TRUE`, returns a list containing that vector in
`precision`, a matrix `query_precision` with a row per query and a
column per cutoff, and the corresponding row positions in `query_rows`.

## See also

[`pr_auc()`](https://jlmelville.github.io/quadra/reference/pr_auc.md)
for precision and recall across the full ranking.

## Examples

``` r
x <- as.matrix(iris[, 1:4])
y <- prcomp(x)$x[, 1:2]
fit <- nn_preservation(x, y, nn_method_in = "brute", ret_extra = TRUE)
label_precision(fit$nn_out, iris$Species, k = c(1, 5, 15))
#>  precision1  precision5 precision15 
#>   0.9600000   0.9506667   0.9240000 
```
