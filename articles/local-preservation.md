# Local preservation

Use this guide to choose a local metric from the relationship that
matters for your analysis. Start with
[`nn_preservation()`](https://jlmelville.github.io/quadra/reference/nn_preservation.md)
when neighbor identity is the main concern. Use trustworthiness or
continuity for rank-sensitive penalties, local radius correlation for
relative neighborhood scale, mutual-neighbor correlation for reciprocal
graph structure, and RNX to inspect agreement over multiple neighborhood
sizes.

The Iris examples use brute force for both searches. On larger datasets
you can usually leave `nn_method_in` and `nn_method_out` at `"auto"`.

Quadra chooses separately for the input and the map. For dense 2D or 3D
data with Euclidean or squared Euclidean distances, it uses an exact k-d
tree if rnndescent provides `kdtree_knn()`. Otherwise it uses
approximate neighbor descent for the input and brute force for the map.
For example, with the tree available, comparing a 3D point cloud with a
2D projection uses exact neighbors in both spaces.

``` r

library(quadra)

iris_x <- as.matrix(iris[, -5])
pca_iris <- stats::prcomp(iris_x, retx = TRUE, rank. = 2)$x
```

## Neighborhood Preservation

Nearest-neighbor preservation is a useful default: it reports the mean
fraction of input neighbors retained in the embedding. Pass a vector to
`k` to inspect more than one neighborhood size. [Chen and
Buja](https://doi.org/10.1198/jasa.2009.0111) use the fraction of shared
neighbors to assess local structure.

``` r

neighbor_k <- c(15, 30)
neighbor_scores <- nn_preservation(
  iris_x,
  pca_iris,
  k = neighbor_k,
  nn_method_in = "brute",
  nn_method_out = "brute",
  n_threads = 1
)
chance_baselines <- neighbor_k / (nrow(iris_x) - 1)
round(
  data.frame(
    k = neighbor_k,
    preservation = unname(neighbor_scores),
    chance_baseline = chance_baselines
  ),
  3
)
```

    ##    k preservation chance_baseline
    ## 1 15        0.801           0.101
    ## 2 30        0.916           0.201

For this two-dimensional Iris PCA, both preservation values are
substantially above their scale-specific chance baselines. The raw
values answer different neighborhood-scale questions, so the larger
value at `k = 30` should not be read as evidence that 30 neighbors is
universally preferable to 15.

### Collapsed Embeddings and Ties

In a collapsed embedding, all observations map to the same point and all
output distances are zero. The distance-matrix function
[`nbr_pres()`](https://jlmelville.github.io/quadra/reference/nbr_pres.md)
includes every observation tied at the neighborhood boundary. Its output
neighborhood then contains every input neighbor, giving a perfect score
of one:

``` r

collapse_input <- matrix(c(0, 1, 3, 10), ncol = 1)
collapse_output <- matrix(0, nrow = 4, ncol = 2)
collapse_din <- as.matrix(stats::dist(collapse_input))
collapse_dout <- as.matrix(stats::dist(collapse_output))
collapse_preservation <- nbr_pres(collapse_din, collapse_dout, k = 1)
collapse_preservation
```

    ## [1] 1 1 1 1

``` r

range(collapse_dout[row(collapse_dout) != col(collapse_dout)])
```

    ## [1] 0 0

Graph-based functions such as
[`nn_preservation()`](https://jlmelville.github.io/quadra/reference/nn_preservation.md)
select exactly `k` neighbors. On a square grid, for example, an interior
point has four equally close neighbors. At `k = 1`, two searches can
pick different points even when you compare the grid with itself. The
k-d tree breaks ties by observation index, so using it in both spaces
gives a score of 1 for identical coordinates. Supplied graphs use their
given order. For collapsed or nearly collapsed embeddings, inspect raw
output distances or coordinate spread alongside neighborhood scores. The
[global preservation
guide](https://jlmelville.github.io/quadra/articles/global-preservation.html#check-output-scale-alongside-scores)
shows how detailed pair results expose raw distances even when the
metric independently rescales input and output distances.

## Trustworthiness and Continuity

[`trustworthiness()`](https://jlmelville.github.io/quadra/reference/trustworthiness.md)
and
[`continuity()`](https://jlmelville.github.io/quadra/reference/trustworthiness.md)
are exact rank-penalty neighborhood metrics for distance matrices.
Trustworthiness penalizes observations that appear as low-dimensional
neighbors even though they are not close in the input space. Continuity
applies the dual penalty to input-space neighbors that are no longer
nearby in the embedding. [Venna and Kaski introduced both
measures](https://doi.org/10.1007/3-540-44668-0_68).

``` r

din <- as.matrix(stats::dist(iris_x))
dout <- as.matrix(stats::dist(pca_iris))
rank_k <- c(5, 15, 30)
trust_scores <- trustworthiness(din, dout, k = rank_k)
continuity_scores <- continuity(din, dout, k = rank_k)
round(
  data.frame(
    k = rank_k,
    trustworthiness = unname(trust_scores),
    continuity = unname(continuity_scores)
  ),
  3
)
```

    ##    k trustworthiness continuity
    ## 1  5           0.979      0.990
    ## 2 15           0.986      0.993
    ## 3 30           0.994      0.996

Values nearer 1 mean smaller rank penalties. Both metrics are above 0.9
at the shown scales, so this embedding introduces relatively small
trustworthiness and continuity penalties for these Iris neighborhoods.

These functions take two full distance matrices and require `k` to be
less than half the number of observations. If you have Euclidean
coordinates,
[`exact_rank_profiles()`](https://jlmelville.github.io/quadra/reference/exact_rank_profiles.md)
can compute the same penalties one query at a time. For a larger
dataset, sample `query_rows` and keep the full set of candidates. If you
only need to count which neighbors survived, you can use the neighbor
graphs directly with
[`nn_preservation()`](https://jlmelville.github.io/quadra/reference/nn_preservation.md)
or
[`nbr_pres_knn()`](https://jlmelville.github.io/quadra/reference/nbr_pres_knn.md).

### Where did a gap remove neighbors?

Split a slightly jittered grid down the middle. Pointwise continuity
shows which observations lost neighbors when the gap opened. Swapping
the reference and output makes closing the gap an intrusion and swaps
the two kinds of rank penalty.

``` r

set.seed(918)
grid <- as.matrix(expand.grid(
  x = seq(-1, 1, length.out = 20),
  y = seq(-1, 1, length.out = 14)
))
sheet <- grid + matrix(runif(length(grid), -0.02, 0.02), ncol = 2)
open_gap <- function(xy, shift) {
  right <- xy[, 1] > 0
  xy[right, 1] <- xy[right, 1] + shift
  xy
}
split_sheet <- open_gap(sheet, 1)
before <- as.matrix(dist(sheet))
after <- as.matrix(dist(split_sheet))
tear <- pointwise_rank_preservation(before, after, k = 12)
merge <- pointwise_rank_preservation(after, before, k = 12)
round(
  rbind(
    opening = vapply(tear, mean, numeric(1)),
    closing = vapply(merge, mean, numeric(1))
  ),
  3
)
```

    ##         trustworthiness continuity
    ## opening           0.999      0.980
    ## closing           0.980      0.999

Each query contributes one score. The column means recover the aggregate
measures. The plot uses `1 - score` to make larger penalties brighter on
a shared scale.

``` r

par(mfrow = c(2, 2), mar = c(0.5, 0.5, 2.4, 0.5))
limits <- c(0, max(1 - tear$trustworthiness, 1 - tear$continuity))
plot_penalties <- function(xy, scores, title) {
  for (metric in names(scores)) {
    vizier::embed_plot(
      xy,
      x = 1 - scores[[metric]][, "k12"],
      limits = limits,
      color_scheme = "grDevices::Viridis",
      title = paste(title, metric, sep = " / "),
      fixed_aspect = TRUE,
      show_axes = FALSE,
      cex = 1.25
    )
  }
}
plot_penalties(split_sheet, tear, "Opening the gap")
plot_penalties(sheet, merge, "Closing the gap")
```

![Missing-neighbor penalties concentrate along the opened gap. When the
gap closes, the same strip incurs false-neighbor
penalties.](figures/pointwise-plot.png)

Most of the observations away from the cut keep their neighbors. The
bright strip changes columns when the direction of the comparison
reverses.

### Do we lose any more neighbors if we widen the gap?

As far as neighbor overlap is concerned, a point that slips from 12th to
13th place might just as well have ended up 279th. Continuity makes a
distinction between the two. Let’s see what happens if we vary how far
we move the right half of the grid.

I’ll use the 28 points in the two columns closest to the cut as queries.
Each can still have any of the other 279 points as a neighbor. We’re
always starting with the same grid, so let’s find each query’s 12
nearest neighbors once and reuse them for every shift.

``` r

edge <- which(abs(sheet[, 1]) < 0.1)
ref <- rank_neighbors(
  sheet,
  k = 12,
  query_rows = edge
)

score_gap <- function(shift) {
  xy <- open_gap(sheet, shift)
  p <- selected_rank_profiles(
    ref,
    list(split = xy),
    k = 12
  )$split
  data.frame(
    shift = shift,
    overlap = mean(p$retained) / 12,
    continuity = mean(p$continuity)
  )
}
gap_scores <- rbind(
  score_gap(0.5),
  score_gap(1),
  score_gap(2)
)
round(gap_scores, 3)
```

    ##   shift overlap continuity
    ## 1   0.5   0.592      0.952
    ## 2   1.0   0.592      0.859
    ## 3   2.0   0.592      0.794

We keep 59.2% of the original neighbors each time. Even with a shift of
0.5, all 12 nearest neighbors of each query are on its own side of the
gap. As the gap widens, more points on the query’s side overtake the
missing neighbors in the ranking. That’s why continuity falls even
though we haven’t lost any more neighbors.

For a series of fits, give
[`rank_neighbors()`](https://jlmelville.github.io/quadra/reference/selected_rank_profiles.md)
the largest `k` you’ll need. With the neighbors we’ve saved here we
could ask for `k = c(5, 12)` in
[`selected_rank_profiles()`](https://jlmelville.github.io/quadra/reference/selected_rank_profiles.md).
To get the fraction retained at each size, divide the two column means
of `retained` by 5 and 12 respectively.

## Local Procrustes Error

Neighbor overlap stays perfect when a neighborhood’s members stay
together through a shear. Local Procrustes aligns the same observations
and reports the remaining shape error. The matched patches follow
[Goldberg and Ritov](https://arxiv.org/abs/0806.2669). Quadra reports a
normalized, fixed-scale residual for each patch.

``` r

patch <- rbind(c(0, 0), c(1, 0), c(2, 1), c(0.4, 2))
sheared <- patch %*% rbind(c(1, 0), c(0.8, 1))
c(
  overlap = mean(nbr_pres(
    as.matrix(dist(patch)),
    as.matrix(dist(sheared)),
    k = 3
  )),
  local_procrustes = local_procrustes(patch, sheared, k = 3)
)
```

    ##          overlap local_procrustes 
    ##        1.0000000        0.1734413

The alignment allows translation, rotation, and reflection. Scale is
fixed, so a uniform change in size also contributes to the error. The
Swiss-roll workflow shows how to calibrate the whole embedding once and
inspect the remaining per-point errors. [Swiss-roll
workflow](https://jlmelville.github.io/quadra/articles/reference-geometry.md)

## Gap Index

[`gap_index()`](https://jlmelville.github.io/quadra/reference/gap_index.md)
uses the Delaunay triangles of a 2D embedding to measure changes in the
areas between observations. Request `ret_extra = TRUE` for triangle
indices, relative areas, and signed deformations for a map. The index
compares area shares, so shear can preserve the score while changing
shape. [Ros, Arleo and Paulovich introduce Gap
Index](https://arxiv.org/abs/2607.28324) and provide their
[implementation](https://codeberg.org/jros/gap-index). [Swiss-roll
map](https://jlmelville.github.io/quadra/articles/reference-geometry.html#inspect-area-changes-between-observations)

## Local Radius Correlation

Do points in dense regions of the input data still have small radii on
the map? By default,
[`local_radius_correlation()`](https://jlmelville.github.io/quadra/reference/local_radius_correlation.md)
compares the Euclidean distances to each point’s `k`th nearest neighbor
using Spearman’s rank correlation. [Narayan, Berger and
Cho](https://doi.org/10.1038/s41587-020-00801-7) compare local radii
when assessing density preservation.

``` r

radius_scores <- local_radius_correlation(
  iris_x,
  pca_iris,
  k = c(15, 30),
  nn_method_in = "brute",
  nn_method_out = "brute",
  n_threads = 1
)
round(radius_scores, 3)
```

    ## lrc15 lrc30 
    ## 0.893 0.940

The flowers with small radii in the original data tend to have small
radii in the PCA plot too. They may have different neighbors.

Set `statistic = "mean"` to average the distances to the first `k`
neighbors. Use `log = TRUE` to compare log radii or log means when all
values are positive.

### Reusing neighbor graphs

If you supply a graph,
[`local_radius_correlation()`](https://jlmelville.github.io/quadra/reference/local_radius_correlation.md)
uses its `dist` matrix as is. It ignores `metric_in` for an input graph
and `metric_out` for an output graph.

[`nn_preservation()`](https://jlmelville.github.io/quadra/reference/nn_preservation.md)
and
[`mutual_neighbor_correlation()`](https://jlmelville.github.io/quadra/reference/mutual_neighbor_correlation.md)
still default to squared Euclidean distances. For ordinary Euclidean
radii, request Euclidean distances **when you build the graphs**.

``` r

cached <- nn_preservation(
  iris_x,
  pca_iris,
  k = c(15, 30),
  nn_method_in = "brute",
  nn_method_out = "brute",
  metric_in = "euclidean",
  metric_out = "euclidean",
  n_threads = 1,
  ret_extra = TRUE
)

cached_scores <- local_radius_correlation(
  cached$nn_in,
  cached$nn_out,
  k = c(15, 30),
  n_threads = 1
)
round(cached_scores, 3)
```

    ## lrc15 lrc30 
    ## 0.893 0.940

Squaring the radii leaves Spearman’s correlation unchanged if the
neighbors and ties stay the same. It can change Pearson’s correlation.
With `statistic = "mean"`, averaging squared distances can even change
the ranking of the flowers.

[Comparing maps with local radius
correlation](https://jlmelville.github.io/quadra/articles/regional-spacing.md)
shows how scaling the four iris measurements before PCA changes the
apparent density of the three species.

## Mutual Neighbor Correlation

[`mutual_neighbor_correlation()`](https://jlmelville.github.io/quadra/reference/mutual_neighbor_correlation.md)
compares mutual-neighbor count patterns. For each observation, the
mutual-neighbor count is the number of its first `k` nearest neighbors
that also include the observation among their first `k` nearest
neighbors. The comparison draws on
[drnb](https://github.com/jlmelville/drnb).

``` r

mutual_scores <- mutual_neighbor_correlation(
  iris_x,
  pca_iris,
  k = c(15, 30),
  nn_method_in = "brute",
  nn_method_out = "brute",
  n_threads = 1
)
round(mutual_scores, 3)
```

    ## mnc15 mnc30 
    ## 0.768 0.910

Both correlations are positive, so observations with high or low
reciprocal neighbor counts in the input tend to retain that pattern in
this embedding. The result is about graph structure, not direct neighbor
overlap.

This is a graph diagnostic. It does not require neighbor distances, so
cached idx-only nearest-neighbor graphs are enough. It should be
interpreted alongside neighbor-identity metrics such as
[`nn_preservation()`](https://jlmelville.github.io/quadra/reference/nn_preservation.md)
and scale metrics such as
[`local_radius_correlation()`](https://jlmelville.github.io/quadra/reference/local_radius_correlation.md).

### Which pairs share the same neighbors?

Put 16 labeled observations on a ring. The reference graph links each
row to the rows one step away in either direction. Compare it with two
rings that take longer steps between the same observations. Every link
is reciprocal and both new rings replace every direct neighbor. The
comparison is [Fujiwara and colleagues’ Neighbor Dissimilarity, equation
3](https://arxiv.org/abs/2206.13891), also implemented in their [FEALM
code](https://github.com/takanori-fujiwara/fealm).

``` r

ring <- function(step) {
  i <- 0:15
  list(idx = cbind((i + step) %% 16 + 1L, (i - step) %% 16 + 1L))
}
vapply(
  c(step7 = 7, step3 = 3),
  function(step) {
    neighbor_dissimilarity(ring(1), ring(step), k = 2)
  },
  numeric(1)
)
```

    ##    step7    step3 
    ## 0.000000 2.828427

With step seven, rows two positions apart still share one neighbor, so
Neighbor Dissimilarity (ND) is zero. With step three, that shared
neighbor goes to pairs six positions apart. ND rises to 2.83. Each pair
can gain or lose shared neighbors even if its two rows never link
directly. [MNIST
example](https://jlmelville.github.io/quadra/articles/mnist-pca-umap.html#which-images-acquire-shared-neighbors)

## Multi-Scale RNX Agreement

[`rnx_auc()`](https://jlmelville.github.io/quadra/reference/rnx_auc.md)
summarizes exact rank-based neighborhood agreement across all available
neighborhood sizes, weighting smaller neighborhoods more heavily. Use
[`rnx_curve()`](https://jlmelville.github.io/quadra/reference/rnx_curve.md)
when the scale-specific pattern matters. [Lee and colleagues describe
the RNX curve](https://doi.org/10.1016/j.neucom.2012.12.036) and its
[weighted summary](https://doi.org/10.1016/j.neucom.2014.12.095).

``` r

rnx_scores <- c(
  auc = rnx_auc(din, dout),
  rnx_curve(din, dout, k = c(5, 15, 30))
)
round(rnx_scores, 3)
```

    ##   auc  rnx5 rnx15 rnx30 
    ## 0.692 0.622 0.777 0.894

An RNX value of 1 is perfect, 0 is the random-neighborhood baseline, and
negative values indicate worse-than-random agreement. The Iris curve
rises over the displayed values of `k`, so this embedding preserves rank
neighborhoods better at the broader shown scales. That pattern diagnoses
this embedding; it does not establish a universally preferred embedding
or neighborhood size.

[`pointwise_rnx()`](https://jlmelville.github.io/quadra/reference/pointwise_rnx.md)
reports agreement for each observation over the same scales. Request
selected curve columns to find where agreement changes as neighborhoods
grow. The mean pointwise AUC recovers the overall AUC. [MNIST
example](https://jlmelville.github.io/quadra/articles/mnist-pca-umap.html#compare-neighborhood-sizes-for-each-point)

With Euclidean coordinates,
[`exact_rank_profiles()`](https://jlmelville.github.io/quadra/reference/exact_rank_profiles.md)
computes both rank penalties and RNX for each query across a list of
embeddings. It ranks all other observations while keeping only the
current query’s distance and rank workspace. This lets the MNIST
workflow expand the candidate pool while scoring the same audit queries.
[Full-pool MNIST
comparison](https://jlmelville.github.io/quadra/articles/mnist-pca-umap.html#expand-the-candidate-pool-to-all-5000-images)

## Can the same neighbors come back in a different order?

Mean relative rank error (MRRE) measures how far individual neighbors
move in the ranking. With `mrre = TRUE`,
[`selected_rank_profiles()`](https://jlmelville.github.io/quadra/reference/selected_rank_profiles.md)
gives you `mrre_input`, which follows the first `k` input neighbors into
the embedding. With the same option,
[`exact_rank_profiles()`](https://jlmelville.github.io/quadra/reference/exact_rank_profiles.md)
also gives you `mrre_output`, which follows the embedding’s first `k`
neighbors back to the input. Both weight a change at rank 1 twice as
much as the same change at rank 2. Zero means all selected ranks are
unchanged. [Co-ranking definitions, equations 5 and
6](https://proceedings.mlr.press/v4/lee08a/lee08a.pdf)

Keep the query at zero and cycle its three nearest neighbors in opposite
directions. In the first map the original nearest neighbor moves to
second place. In the second map it moves to third.

``` r

line <- cbind(0:7)
cycles <- list(
  forward = cbind(c(0, 2, 3, 1, 4:7)),
  reverse = cbind(c(0, 3, 1, 2, 4:7))
)
cycle_ranks <- exact_rank_profiles(line, cycles, k = 3, mrre = TRUE)
round(
  t(vapply(
    cycle_ranks,
    function(p) {
      c(
        RNX = p$curve[[1]],
        trust = p$trustworthiness[[1]],
        continuity = p$continuity[[1]],
        AUC = p$auc[[1]],
        input_error = p$mrre_input[[1]],
        output_error = p$mrre_output[[1]]
      )
    },
    numeric(6)
  )),
  3
)
```

    ##         RNX trust continuity   AUC input_error output_error
    ## forward   1     1          1 0.381       0.250        0.327
    ## reverse   1     1          1 0.381       0.327        0.250

All three neighbors stay inside the cutoff. Even the full pointwise RNX
curves coincide because the two cycles retain the same number of
neighbors at every size. The input and output errors exchange places
when the cycle reverses. Use these errors when it matters which neighbor
occupies the first few positions. [MNIST
example](https://jlmelville.github.io/quadra/articles/mnist-pca-umap.html#inspect-the-closest-neighbors-within-the-first-15)

## Do groups merge or split?

Place three clouds apart, then move two of their centers together.
Steadiness measures how well groups sampled in the output hold together
in the input. Cohesiveness checks the other direction. Swap the input
and output coordinates to turn the merge into a split. [Jeon and
colleagues introduced the
measures](https://doi.org/10.1109/TVCG.2021.3114833). Their [original
code](https://github.com/hj-n/steadiness-cohesiveness) accompanies the
paper. Quadra follows [ZADU 0.5.4](https://github.com/hj-n/zadu) for
shared-neighbor and map weights.

``` r

set.seed(450)
clouds <- replicate(3, matrix(rnorm(160, sd = 0.45), 80, 2), simplify = FALSE)
place <- function(centers) {
  do.call(
    rbind,
    Map(function(z, offset) sweep(z, 2, offset, "+"), clouds, centers)
  )
}
separate <- place(list(c(-4, 0), c(4, 0), c(0, 7)))
merged <- place(list(c(-0.1, 0), c(0.1, 0), c(0, 7)))
set.seed(451)
merge <- steadiness_cohesiveness(separate, merged, ret_extra = TRUE)
set.seed(451)
split_scores <- steadiness_cohesiveness(merged, separate)
round(rbind(merge = merge$scores, split = split_scores), 3)
```

    ##       steadiness cohesiveness
    ## merge      0.562        0.682
    ## split      0.683        0.602

Steadiness falls further for the merge. Cohesiveness falls further for
the split. Each score summarizes losses between subgroups across random
walks. Use at least two neighbors for these walks. At `k = 1`, a point
and its only neighbor cannot share a neighbor.

Before coloring a map, check how often the walks reached each point. A
point the walks missed gets the same value of one as a point that never
incurred a loss. Here I leave the unvisited points out of the summary.

``` r

count <- merge$coverage$steadiness
table(visited = count > 0, useNA = "ifany")
```

    ## visited
    ## TRUE 
    ##  240

``` r

summary(merge$pointwise$steadiness[which(count > 0)])
```

    ##    Min. 1st Qu.  Median    Mean 3rd Qu.    Max. 
    ##  0.0000  0.3587  0.5565  0.6284  0.9993  1.0000

Check each direction separately. A column of `NA` means Quadra skipped
the walks because no pair showed distortion in that direction. See the
[MNIST group
comparison](https://jlmelville.github.io/quadra/articles/mnist-pca-umap.html#check-groups-without-digit-labels)
for an example with real data.

## Using Existing Neighbor Graphs

With NN-descent, a search graph with just one neighbor per point gives
the search very few links to follow. Even
`nn_preservation(x, x, k = 1, nn_method_in = "nnd", min_search_k = 1)`
can score close to zero. By default Quadra asks NN-descent for at least
30 neighbors when it can, plus one to allow for the point itself. The
score still uses just the first neighbor. Exact searches ignore
`min_search_k`.

To choose a width, compare the approximate input graph with brute force
on a sample of queries, keeping the full candidate pool, distance metric
and tie rule fixed. [Here’s how I checked the pixel neighbors on
MNIST](https://jlmelville.github.io/quadra/articles/mnist-pca-umap.html#spot-check-the-pixel-neighbor-search).
If the search finds 98% of the true top `k` neighbors on those queries,
the mean overlap with a fixed embedding graph can be off by at most
0.02. Each missing neighbor can change the count by at most one. For the
difference between two maps the bound doubles to 0.04. Add the fraction
missed in each output graph if those searches are approximate too. For a
close call, compare the maps directly on the same queries with exact
neighbors.

Parallel neighbor descent can return different graphs even with the same
seed and thread count. To compare maps on the same neighbors, save the
input graph with `ret_extra = TRUE` and reuse `nn_in` for each map.

Even brute force in
[rnndescent](https://github.com/jlmelville/rnndescent) uses single
precision. If your dense Euclidean coordinates have a large common
offset, nearby points can round to the same location. Center each column
with `scale(x, scale = FALSE)` before the search, or supply neighbors
computed in double precision. Centering can change cosine distances.

If another tool provides one-based nearest-neighbor index matrices, pass
them directly to
[`nbr_pres_knn()`](https://jlmelville.github.io/quadra/reference/nbr_pres_knn.md).
Rows are observations and columns are neighbors in nearest-first order.

``` r

input_idx <- matrix(
  c(2, 3, 1, 3, 2, 1, 5, 3, 4, 3),
  ncol = 2,
  byrow = TRUE
)
output_idx <- matrix(
  c(2, 4, 1, 3, 2, 5, 5, 1, 4, 3),
  ncol = 2,
  byrow = TRUE
)

external_overlap <- nbr_pres_knn(
  input_idx,
  output_idx,
  k = 2,
  n_threads = 1
)
external_overlap
```

    ## [1] 0.5 1.0 0.5 0.5 1.0

Two rows retain both neighbors and the other three retain one of two.
This shows how to reuse one-based neighbor indices from any
graph-construction tool without adding an adapter dependency.

Supplied graphs use one-based indices in nearest-first order. Quadra
checks all columns, removes self-indices, and retains the first `k`
non-self neighbors, so self-inclusive graphs need at least `k + 1`
columns. Supplied order resolves ties;
[`nbr_pres()`](https://jlmelville.github.io/quadra/reference/nbr_pres.md)
includes boundary ties, while exact rank metrics break ties by
distance-matrix column order.

Graph searches pass supported sparse inputs to `rnndescent`; nonnumeric
data-frame columns are ignored. Exact Euclidean and squared-Euclidean
searches have the same ordering, subject to ties and approximation.

## Further Reading

### Neighbor Overlap and Rank Criteria

France, S., & Carroll, D. (2007, July). Development of an agreement
metric based upon the RAND index for the evaluation of dimensionality
reduction techniques, with applications to mapping customer data. In
*International Workshop on Machine Learning and Data Mining in Pattern
Recognition* (pp. 499-517). Springer, Berlin, Heidelberg.
<https://doi.org/10.1007/978-3-540-73499-4_38>

Chen, L., & Buja, A. (2009). Local multidimensional scaling for
nonlinear dimension reduction, graph drawing, and proximity analysis.
*Journal of the American Statistical Association*, *104*(485), 209-219.
<http://dx.doi.org/10.1198/jasa.2009.0111>

Lee, J. A., & Verleysen, M. (2009). Quality assessment of dimensionality
reduction: Rank-based criteria. *Neurocomputing*, *72*(7), 1431-1443.
<https://dx.doi.org/10.1016/j.neucom.2008.12.017>

Lee, J. A., Peluffo-Ordonez, D. H., & Verleysen, M. (2015). Multi-scale
similarities in stochastic neighbour embedding: Reducing dimensionality
while preserving both local and global structure. *Neurocomputing*,
*169*, 246-261. <https://dx.doi.org/10.1016/j.neucom.2014.12.095>

### Local Scale and Density Context

Cooley, S. M., Hamilton, T., Deeds, E. J., & Ray, J. C. J. (2019). A
novel metric reveals previously unrecognized distortion in
dimensionality reduction of scRNA-Seq data. *BioRxiv*, 689851.
<https://www.biorxiv.org/content/10.1101/689851v6>

Narayan, A., Berger, B., & Cho, H. (2021). Assessing single-cell
transcriptomic variability through density-preserving data
visualization. *Nature Biotechnology*, *39*, 765-774.
<https://doi.org/10.1038/s41587-020-00801-7>
