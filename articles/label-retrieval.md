# Label retrieval

If you inspect the five flowers closest to a query, how many belong to
its species? Use
[`label_precision()`](https://jlmelville.github.io/quadra/reference/label_precision.md)
for a fixed number of neighbors. To assess the whole ranking, use ROC
AUC or precision-recall (PR) AUC. I prefer PR AUC when matches are rare
and I care about the fraction of retrieved observations that match.

## Count matches among the first few neighbors

Compare the nearest neighbors of each Iris flower before and after
projecting the measurements onto two principal components. Save both
graphs so the overlap and label scores use the same neighbors, including
the same order for ties.

``` r

library(quadra)

iris_x <- as.matrix(iris[, -5])
pca_iris <- stats::prcomp(iris_x, retx = TRUE, rank. = 2)$x
dout <- as.matrix(stats::dist(pca_iris))
```

``` r

fit <- nn_preservation(
  iris_x,
  pca_iris,
  nn_method_in = "brute",
  ret_extra = TRUE
)
depth <- c(1, 5, 15)
rbind(
  measurements = label_precision(fit$nn_in, iris$Species, depth),
  PCA = label_precision(fit$nn_out, iris$Species, depth)
)
```

    ##              precision1 precision5 precision15
    ## measurements       0.96  0.9466667   0.9302222
    ## PCA                0.96  0.9506667   0.9240000

PCA used the four measurements on each flower. It didn’t use the species
labels. If you’re looking for other flowers of the same species, label
precision tells you how useful the map is for that purpose. Neighbor
overlap tells you how many of the original neighbors it kept. A flower
can lose a neighbor and gain another of the same species, leaving its
precision unchanged.

Each query has equal weight. If a flower were the only one of its
species, it would score zero at every cutoff.

## Assess the full ranking

[`roc_auc()`](https://jlmelville.github.io/quadra/reference/roc_auc.md)
and
[`pr_auc()`](https://jlmelville.github.io/quadra/reference/pr_auc.md)
treat each observation as a query, rank the remaining observations by
distance, and regard matching labels as relevant. These are supervised
retrieval summaries. Both functions require the [PRROC
package](https://cran.r-project.org/package=PRROC). [Venna and
colleagues](https://jmlr.org/papers/v11/venna10a.html) develop the
retrieval view of dimensionality-reduction evaluation.
[Bamber](https://doi.org/10.1016/0022-2496(75)90001-2) relates ROC area
to ranking probability. For each query, Quadra uses PRROC’s
[Davis–Goadrich PR area](https://doi.org/10.1145/1143844.1143874).

Perfect retrieval scores 1 for both measures. A random ranking has
expected ROC AUC 0.5. For precision, a useful reference is the fraction
of candidates with the query’s label. This gives the no-skill precision
line on a PR plot.

Is the area under that line the mean PR AUC of a random ranking? Try one
matching and one nonmatching candidate. Put the match first and the PR
AUC is 1. Put it last and the area is 0.25. The two rankings average
0.625, even though the match makes up half the candidates.

``` r

roc <- roc_auc(dout, iris$Species)
pr <- pr_auc(dout, iris$Species)

auc_summary <- rbind(
  ROC = c(overall = roc$av_auc, unlist(roc$label_av)),
  PR = c(overall = pr$av_auc, unlist(pr$label_av))
)
signif(auc_summary, 5)
```

    ##     overall  setosa versicolor virginica
    ## ROC 0.93036 0.99998    0.90212   0.88897
    ## PR  0.87649 0.99995    0.82188   0.80764

Every Iris class has 50 observations, so each query has 49 relevant
candidates among the other 149. Picking flowers at random would give a
precision of about 0.329 on average. Setosa is retrieved almost
perfectly in this PCA embedding. For versicolor and virginica,
same-label observations are less consistently ranked ahead of the other
classes.

## Inspecting Query-Level Results

By default, both AUC functions return `list(av_auc, label_av)`. `av_auc`
weights each defined query equally. `label_av` contains per-label means
in first-appearance order. Set `ret_extra = TRUE` to append the
row-aligned `query_auc` vector and its defined-query count.

``` r

roc_detail <- roc_auc(dout, iris$Species, ret_extra = TRUE)
head(round(roc_detail$query_auc, 3))
```

    ## [1] 1 1 1 1 1 1

``` r

roc_detail$n_defined
```

    ## [1] 150

All 150 Iris queries are defined. In other data, queries without both
relevant and irrelevant candidates are `NA_real_` and excluded from the
overall and per-label means. If no query is defined, the overall average
is `NA_real_`.

If all you have are the map coordinates, pass them to `coords`. You can
pick a few query flowers and still rank each against the other 149 by
Euclidean distance. Here each query has 49 flowers of its own species to
retrieve. A species with no defined query has mean `NA_real_` in
`label_av`.

``` r

rows <- c(1L, 51L, 101L)
selected <- roc_auc(
  coords = pca_iris,
  labels = iris$Species,
  query_rows = rows,
  ret_extra = TRUE
)
data.frame(row = selected$query_rows, ROC = selected$query_auc)
```

    ##   row       ROC
    ## 1   1 1.0000000
    ## 2  51 0.7512245
    ## 3 101 0.9763265

## Find which class pairs changed

Per-label AUC can tell you that retrieval got worse. Restrict the
candidates to two classes to see which labels became harder to tell
apart.

Start with four separated copies of a small grid. In one output, move
the grids in each column onto one another. In the other, do the same
within each row.

``` r

tile <- as.matrix(expand.grid(x = c(-0.125, 0, 0.125), y = c(-0.125, 0, 0.125)))
label <- rep(LETTERS[1:4], each = nrow(tile))
make_distances <- function(cx, cy) {
  xy <- do.call(
    rbind,
    lapply(seq_along(cx), function(i) {
      sweep(tile, 2, c(cx[i], cy[i]), "+")
    })
  )
  as.matrix(dist(xy))
}
din <- make_distances(c(0, 0, 4, 4), c(0, 4, 0, 4))
merge_columns <- make_distances(c(0, 0, 4, 4), c(0, 0, 0, 0))
merge_rows <- make_distances(c(0, 0, 0, 0), c(0, 4, 0, 4))

pr_by_label <- function(d) unlist(pr_auc(d, label)$label_av)
round(
  rbind(columns = pr_by_label(merge_columns), rows = pr_by_label(merge_rows)),
  3
)
```

    ##             A     B     C     D
    ## columns 0.403 0.403 0.403 0.403
    ## rows    0.403 0.403 0.403 0.403

Both outputs give the same PR AUC for each label. Now compare two-class
ROC AUC in the input and in each output, using the same query and
candidate IDs for each pair.

``` r

reference <- class_pair_auc(din, label, metrics = "roc")
data.frame(
  reference,
  column_merge_change = round(
    class_pair_auc(merge_columns, label, "roc")$roc - reference$roc,
    3
  ),
  row_merge_change = round(
    class_pair_auc(merge_rows, label, "roc")$roc - reference$roc,
    3
  )
)
```

    ##   label_a label_b roc n_defined_roc column_merge_change row_merge_change
    ## 1       A       B   1            18              -0.556            0.000
    ## 2       A       C   1            18               0.000           -0.556
    ## 3       A       D   1            18               0.000            0.000
    ## 4       B       C   1            18               0.000            0.000
    ## 5       B       D   1            18               0.000           -0.556
    ## 6       C       D   1            18              -0.556            0.000

ROC AUC falls only for the pairs that merged. Merging the columns
affects A–B and C–D. Merging the rows affects A–C and B–D.

## Which centroid is closer?

Take just the 5s and 9s. What fraction of these images are closer to
their own digit’s centroid than to the other one? A tie counts as half.
[`label_trustworthiness_continuity()`](https://jlmelville.github.io/quadra/reference/label_trustworthiness_continuity.md)
compares that fraction in the input and the embedding for each pair of
labels. Trustworthiness penalizes a drop. Continuity penalizes a rise,
since the map can also make the classes look *more* distinct than they
were. In PCA the 5s and 9s get easier to retrieve even as fewer images
lie closer to their own centroid. [Jeon and
colleagues](https://arxiv.org/abs/2308.00278) compare class-pair changes
using distance consistency, introduced by [Sips and
colleagues](https://doi.org/10.1111/j.1467-8659.2009.01467.x). Quadra
uses the unrescaled fraction. Jeon and colleagues provide their
[implementation](https://github.com/hj-n/ltnc). [MNIST
example](https://jlmelville.github.io/quadra/articles/mnist-pca-umap.html#compare-pairs-of-digits)

## Compare class angular spread

[`class_angular_distortion_index()`](https://jlmelville.github.io/quadra/reference/class_angular_distortion_index.md)
compares the angles between pairs of points from one class as seen from
points in another class. Its detailed results report each direction
separately, so you can see whether one class’s apparent spread changes
more than the other’s. Use the sampled triplet counts to check how much
evidence each direction has. [Gunaratne, Kobourov and Miller introduce
CADI](https://arxiv.org/abs/2605.00637). Quadra follows the
normalization in their [code](https://github.com/KaviruGunaratne/cadi).
Their sampler picks classes first. Quadra samples eligible triplets
uniformly, so class sizes affect the overall score. [MNIST
example](https://jlmelville.github.io/quadra/articles/mnist-pca-umap.html#compare-angular-spread-from-each-digit)

## Further Reading

Venna, J., Peltonen, J., Nybo, K., Aidos, H., & Kaski, S. (2010).
Information retrieval perspective to nonlinear dimensionality reduction
for data visualization. *Journal of Machine Learning Research*,
*11*(Feb), 451-490.
[http://www.jmlr.org/papers/v11/venna10a.html](http://www.jmlr.org/papers/v11/venna10a.md)

### Precision-Recall AUC and Receiver Operating Characteristic Area Under the Curve

Davis, J., & Goadrich, M. (2006, June). The relationship between
Precision-Recall and ROC curves. In *Proceedings of the 23rd
international conference on Machine learning* (pp. 233-240). ACM.
<http://pages.cs.wisc.edu/~jdavis/davisgoadrichcamera2.pdf>

Keilwagen, J., Grosse, I., & Grau, J. (2014). Area under
precision-recall curves for weighted and unweighted data. *PloS One*,
*9*(3), e92209. <https://dx.doi.org/10.1371/journal.pone.0092209>
