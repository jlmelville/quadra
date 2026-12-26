# Global preservation

Suppose you have a t-SNE and a UMAP of the same data. Which one does a
better job of preserving the global structure?

For the **ordering of distances across the whole map**, I’d use
**Spearman’s rank correlation**. Take a sample of pairs of observations.
Rank the pairs by distance in the input data and again on each map.
Spearman’s correlation measures how well the two rankings agree.

Use **Pearson correlation** if equal increases in input distance should
give equal increases on the map. To check whether the distances
themselves agree after a change of units, use [fitted-scale
stress](#stress-after-fitting-one-scale).

I’d use **random triplet accuracy** for a different question. Pick an
observation and two others at random. How often does the closer of the
two stay closer? Both distances start at the same point.

## When the scores disagree

Here are 80 points in four groups of 20. Map 1 moves B and C one unit to
the right. Map 2 moves just C one unit to the left. The numbers are the
distances between the group centers.

![Three rows of tick marks. From left to right the gaps between group
centers are 2, 4 and 3 in the input, 3, 4 and 2 on map 1, and 2, 3 and 4
on map 2.](global-preservation_files/figure-html/gaps-1.png)

In the input, the gap between A and B is smaller than the gap between C
and D. Map 1 reverses that order. But start from **any** point on map 1
and list the other 79 in order of increasing distance. The entire list
is unchanged.

Map 2 keeps the smaller gap on the left. Now B is closer to C than D is.
A triplet starting in C can detect that change.

Each map gets the same 100 random triplets per point. For Spearman’s
correlation we can use all 3,160 pairs of points.

|                  | Map 1 | Map 2 |
|:-----------------|------:|------:|
| Triplet accuracy | 1.000 | 0.967 |
| Spearman         | 0.951 | 0.976 |

**Triplets favor map 1. Spearman favors map 2.** Map 1 reverses the
order of AB and CD and also of AC and BD. Both reversals move distances
up and down the ranked list, but neither can show up in a triplet. Map 2
only swaps BC and CD, which have C in common.

How often does map 1 get the order right if we compare *any* two
distances? Kendall’s tau compares each distance with every other
distance, including AB with CD. On map 1, tau is 0.872. There are no
ties here, so `(1 + tau) / 2` gives the fraction of comparisons that
agree. That’s about 94%, even though map 1 gets every triplet right.

In a rerun of the [drnb comparison of UMATO and
t-SNE](https://jlmelville.github.io/drnb/articles/umato-eval.html) on
the 400 Olivetti face images, UMATO got 74% of all triplets right and
t-SNE got 73%. Spearman’s correlation slightly favored t-SNE. I wouldn’t
choose between those maps on the strength of a one-point lead that
depends on which question I ask.

If the relative sizes of two particular gaps matter, compare them
directly in the input and on each map.

## Comparing two maps

Let `x` be the original data and `tsne` and `umap` the two embeddings.
Draw the pairs once so both maps get the same comparisons.

``` r

library(quadra)

pair_score <- function(x, y, pairs) {
  random_pair_distance_correlation(
    x,
    y,
    pairs = pairs,
    method = "spearman"
  )
}
```

``` r

set.seed(42)
pairs <- sample_pairs(nrow(x), 2000)
c(
  tSNE = pair_score(x, tsne, pairs),
  UMAP = pair_score(x, umap, pairs)
)
```

The map with the higher correlation better preserves the distance
ranking. If the lead is small, try a fresh sample of pairs. If you’re
choosing between methods, check that the lead holds up over several runs
of t-SNE and UMAP too.

Reproduce the four-group example with the function above

``` r

set.seed(42)
group <- rep(1:4, each = 20)
centers <- c(0, 2, 6, 9)
noise <- runif(80, -0.2, 0.2)
toy_x <- cbind(centers[group] + noise)

map1 <- toy_x + c(0, 1, 1, 0)[group]
map2 <- toy_x + c(0, 0, -1, 0)[group]
all_pairs <- t(combn(nrow(toy_x), 2))
toy_triplets <- sample_triplets(
  nrow(toy_x),
  n_triplets = 100
)
score <- function(y) {
  acc <- random_triplet_accuracy(
    toy_x,
    y,
    triplets = toy_triplets
  )
  rho <- pair_score(
    toy_x,
    y,
    all_pairs
  )
  c(
    "Triplet accuracy" = acc,
    Spearman = rho
  )
}
scores <- cbind(
  "Map 1" = score(map1),
  "Map 2" = score(map2)
)
scores
```

## Random Triplet Accuracy

[Wang and colleagues](https://jmlr.org/papers/v22/20-1061.html) use
random triplet accuracy to compare embeddings. As with pairs, give the
maps the same sample. Here the sample size is per observation.

``` r

set.seed(42)
triplets <- sample_triplets(
  nrow(x),
  n_triplets = 5
)
accuracy <- function(y) {
  random_triplet_accuracy(
    x,
    y,
    triplets = triplets
  )
}
c(
  tSNE = accuracy(tsne),
  UMAP = accuracy(umap)
)
```

[`random_triplet_accuracy()`](https://jlmelville.github.io/quadra/reference/random_triplet_accuracy.md)
excludes ties in the input distances. If every input comparison is tied
the result is `NA_real_`. With `ret_extra = TRUE`, `agreement` gives the
result for each triplet, with `NA` for input ties. To repeat implicit
sampling, reset the R seed and keep `n_threads` fixed.

Check the scores for individual starting points

With `by_anchor = TRUE` you get the counts of sampled, defined and
correct comparisons for each starting point. Here’s an example with a
two-dimensional PCA of the iris data.

``` r

iris_x <- as.matrix(iris[, -5])
pca <- prcomp(iris_x, rank. = 2)$x
set.seed(43)
result <- random_triplet_accuracy(
  iris_x,
  pca,
  n_triplets = 64,
  by_anchor = TRUE
)
anchors <- result$by_anchor
knitr::kable(head(anchors))
```

| anchor | n_sampled | n_defined | n_agree | accuracy |
|-------:|----------:|----------:|--------:|---------:|
|      1 |        64 |        64 |      63 | 0.984375 |
|      2 |        64 |        64 |      63 | 0.984375 |
|      3 |        64 |        64 |      64 | 1.000000 |
|      4 |        64 |        64 |      64 | 1.000000 |
|      5 |        64 |        64 |      64 | 1.000000 |
|      6 |        64 |        64 |      63 | 0.984375 |

``` r

sum(anchors$n_agree) /
  sum(anchors$n_defined)
```

    ## [1] 0.9791515

For a map of these scores, sample more triplets per observation and
check whether the pattern holds with another sample. [MNIST
example](https://jlmelville.github.io/quadra/articles/mnist-pca-umap.html#check-distance-ordering-from-each-anchor)

## Random Pair Distance Correlation

The default for
[`random_pair_distance_correlation()`](https://jlmelville.github.io/quadra/reference/random_pair_distance_correlation.md)
is Pearson correlation. Stretching just the longest distances can lower
Pearson’s correlation while leaving Spearman’s at 1.

[Becht and colleagues](https://doi.org/10.1038/nbt.4314) compared
distances when evaluating UMAP. The sampled Spearman comparison draws on
[drnb](https://github.com/jlmelville/drnb).

`Xin` and `metric_in` define the reference geometry. Pair correlation,
EMD and stress use Euclidean distances in both spaces by default. To
reproduce the defaults in quadra 0.5.0 and earlier, set
`metric_in = "sqeuclidean"` and `metric_out = "sqeuclidean"`. Squaring
distances can change Pearson’s correlation. Spearman’s stays the same if
the ranks and ties are unchanged.

## Earth-Mover’s Distance

[`random_pair_distance_emd()`](https://jlmelville.github.io/quadra/reference/random_pair_distance_emd.md)
compares the empirical input and output distance distributions using
Earth Mover’s Distance (1D Wasserstein). [Heiser and
Lau](https://doi.org/10.1016/j.celrep.2020.107576) compared distance
distributions in their evaluation of single-cell embeddings. Quadra
estimates them from sampled pairs. Their
[implementation](https://github.com/KenLauLab/DR-structure-preservation)
is available.

EMD compares the sorted distances, so changing which pair has which
distance leaves EMD unchanged. By default, EMD and stress scale each
distance vector to `[0, 1]` using its own minimum and maximum. For both,
lower is better. Squaring the distances can still change both scores.

## Random Pair Distance Stress

[`random_pair_distance_stress()`](https://jlmelville.github.io/quadra/reference/random_pair_distance_stress.md)
compares the matched sampled distances with a root mean squared
difference, after scaling each distance vector to `[0, 1]` by default.
This sampled RMSE draws on [drnb](https://github.com/jlmelville/drnb),
though the scaling conventions differ.

RNX is sometimes described as spanning local and global scales, but it
measures rank-based neighborhood agreement rather than sampled global
distances. See the [local
preservation](https://jlmelville.github.io/quadra/articles/local-preservation.html#multi-scale-rnx-agreement)
guide for its AUC, scale-specific curve, and interpretation.

## Identical Scatterplots, Different Point Identities

Swap the positions of two observations and leave their row IDs fixed.
Both point clouds occupy the same positions, so the distribution over
all six unordered distances stays identical.

``` r

x <- cbind(c(0, 1, 4, 10))
y <- x[c(1, 4, 3, 2), , drop = FALSE]
pairs <- t(combn(nrow(x), 2))
metrics <- c(
  emd = random_pair_distance_emd(
    x,
    y,
    pairs = pairs,
    range_scale = FALSE
  ),
  stress = random_pair_distance_stress(
    x,
    y,
    pairs = pairs,
    range_scale = FALSE
  ),
  neighbor_overlap = mean(nbr_pres(
    as.matrix(dist(x)),
    as.matrix(dist(y)),
    k = 1
  ))
)
round(as.matrix(metrics), 3)
```

    ##                   [,1]
    ## emd              0.000
    ## stress           5.477
    ## neighbor_overlap 0.000

EMD is zero. Matched distances change, giving an RMSE of about 5.48, and
every observation loses its original nearest neighbor. With a random
subset of pairs, the two sets of distances may differ even though the
complete distributions agree.

## Stress After Fitting One Scale

Suppose the Euclidean distances from one point to three others change
from `1, 2, 3` to `2, 3, 4`. Spearman’s correlation is 1 because the
order is unchanged. Pearson’s is also 1 because the distances still
increase in equal steps. But can we recover the original distances by
multiplying the map distances by a single number?

[Smelser, Miller and Kobourov](https://arxiv.org/abs/2408.07724) fit one
multiplier to the output distances. [Takaeda’s
benchmark](https://github.com/toorpia/dr-fidelity-benchmark) fits it
separately for each input-distance band. Here `bands = 1` uses all three
pairs.

``` r

x <- cbind(0:3)
y <- cbind(c(0, 2, 3, 4))
pairs <- cbind(1L, 2:4)
rmse <- random_pair_distance_stress(
  x,
  y,
  pairs = pairs
)
profile <-
  random_pair_distance_band_profile(
    x,
    y,
    pairs = pairs,
    bands = 1
  )
c(
  range_scaled = rmse,
  fitted = profile$normalized_stress
)
```

    ## range_scaled       fitted 
    ##    0.0000000    0.1215661

Range scaling takes both sets of distances to `0, 0.5, 1`, giving zero
error. Halving the map distances fixes the first pair but sends the
third distance to 2 instead of 3. Even the best multiplier leaves a
fitted-scale stress of about 0.122. [Try the same comparison on short
distances](https://jlmelville.github.io/quadra/articles/distance-band-fidelity.md).

## Check Output Scale Alongside Scores

An embedding is collapsed when all observations map to the same point.
Its output distances are all zero, but range-scaled stress and EMD can
still report a perfect score of zero.

Scaling each distance vector to `[0, 1]` removes absolute scale
information and maps constant vectors to zero. If the sampled input
distances are also constant, the scaled input and output distances
match. This example compares three equidistant observations with a
collapsed embedding:

``` r

equidistant <- diag(3)
collapsed <- matrix(0, 3, 2)
collapse_pairs <- t(combn(3, 2))
s <- random_pair_distance_stress(
  equidistant,
  collapsed,
  pairs = collapse_pairs,
  ret_extra = TRUE
)
c(
  scaled_stress = s$stress,
  emd = random_pair_distance_emd(
    equidistant,
    collapsed,
    pairs = collapse_pairs
  )
)
```

    ## scaled_stress           emd 
    ##             0             0

``` r

data.frame(
  input_distance = s$distance_in,
  output_distance = s$distance_out
)
```

    ##   input_distance output_distance
    ## 1       1.414214               0
    ## 2       1.414214               0
    ## 3       1.414214               0

The raw distances in the detailed result expose the collapse: every
output distance is zero while the input distances are positive. Inspect
these magnitudes or coordinate spread alongside preservation scores. For
stress, use `range_scale = FALSE` when absolute distance differences are
meaningful in the chosen input and output units. Neighborhood scores
also depend on tie handling; see [local
preservation](https://jlmelville.github.io/quadra/articles/local-preservation.html#collapsed-embeddings-and-ties).

Sampled metrics report a numerical-failure error when a computed
distance is nonfinite, even if all coordinates are finite. This catches
overflow to infinity or `NaN`; finite results alone do not guarantee
numerical accuracy at extreme coordinate scales.

## Further Reading

### Random Triplet Accuracy

Wang, Y., Huang, H., Rudin, C., & Shaposhnik, Y. (2021). Understanding
how dimension reduction tools work: an empirical approach to deciphering
t-SNE, UMAP, TriMAP, and PaCMAP for data visualization. *J Mach. Learn.
Res*, *22*, 1-73. <https://jmlr.org/papers/v22/20-1061.html>

### Random Pair Distance Correlation

Becht, E., McInnes, L., Healy, J., Dutertre, C. A., Kwok, I. W., Ng, L.
G., … & Newell, E. W. (2019). Dimensionality reduction for visualizing
single-cell data using UMAP. *Nature biotechnology*, *37*(1), 38-44.
<https://doi.org/10.1038/nbt.4314>

### Earth-Mover’s Distance

Heiser, C. N., & Lau, K. S. (2020). A quantitative framework for
evaluating single-cell data structure preservation by dimensionality
reduction techniques. *Cell reports*, *31*(5), 107576.
<https://doi.org/10.1016/j.celrep.2020.107576>
