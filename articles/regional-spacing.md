# Comparing maps with local radius correlation

The `iris` dataset gives petal and sepal lengths and widths in
centimeters for 50 flowers from each of three species. Here are the
first two principal components before and after scaling each variable to
unit variance.

``` r

x <- as.matrix(iris[, 1:4])
pca <- prcomp(x, rank. = 2)$x
scaled_pca <- prcomp(
  x,
  scale. = TRUE,
  rank. = 2
)$x
```

The four measurements have different variances, so scaling changes how
much each contributes to the distance between flowers.

A flower’s *local radius* for `k = 15` is the Euclidean distance to its
15th nearest neighbor. The smaller the radius, the denser the
neighborhood.

Each map is colored twice. The top row ranks the flowers by their local
radii in the original four measurements. The bottom row ranks them by
their local radii on the map.

![Unscaled PCA on the left and scaled PCA on the right. Purple marks the
30 smallest local radii. In the original measurements and the unscaled
map, all purple points are setosa circles. In the scaled map, more than
half are versicolor triangles or virginica
squares.](figures/iris-pca-density.png)

You have to look a bit closely (dark mode shows it better) but the color
scale on top row of images indicates that in the original space, the
center of the setosa cluster is denser than the versicolor/virginica
cluster. Now look at the bottom row where we color using the density of
the mapped distances. The left hand image shows that unscaled PCA
preserves that. However, scaled PCA has now made the center of the
versicolor/virginica about as dense as the setosa dataset.

So although both methods are putting the density where it belongs, the
unscaled PCA is doing a better job of preserving the relative density in
the original data. This is something we might want to evaluate, and the
`local_radius_correlation` gives us a tool to do so.

## Local radius correlation

How well do the maps preserve the ordering of *all* 150 flowers?

By default,
[`local_radius_correlation()`](https://jlmelville.github.io/quadra/reference/local_radius_correlation.md)
calculates Spearman’s rank correlation between the local radii in the
original data (`x`) and those on the map. The closer to 1, the better
the agreement.

``` r

library(quadra)

lrc <- function(map) {
  local_radius_correlation(
    x,
    map,
    k = c(5, 15),
    nn_method_in = "brute",
    ret_extra = TRUE
  )
}

unscaled <- lrc(pca)
scaled <- lrc(scaled_pca)
scores <- rbind(
  Unscaled = unscaled$lrc,
  Scaled = scaled$lrc
)
round(scores, 2)
```

    ##          lrc5 lrc15
    ## Unscaled 0.76  0.89
    ## Scaled   0.68  0.61

Unscaled PCA preserves relative density better at both neighborhood
sizes, particularly at 15 neighbors (`lrc15`).

Checking the counts and plotting the radii with vizier

With `ret_extra = TRUE`, `scale_in` contains the original radii and
`scale_out` contains the radii on the map. Here’s how to count the
setosas among the 30 flowers with the smallest radii.

``` r

radii <- list(
  Input = unscaled$scale_in,
  Unscaled = unscaled$scale_out,
  Scaled = scaled$scale_out
)
rank15 <- function(r) {
  rank(r[, "lrc15"])
}
ranks <- sapply(radii, rank15)
species <- iris$Species
setosa <- species == "setosa"
colSums(ranks[setosa, ] <= 30)
```

    ##    Input Unscaled   Scaled 
    ##       30       30       14

Pass the ranks to [vizier](https://github.com/jlmelville/vizier) as the
numeric color variable, with the same color limits for all four plots.

``` r

library(vizier)

plot_maps <- function() {
  old <- par(no.readonly = TRUE)
  on.exit(par(old))
  par(
    mfrow = c(2, 2),
    oma = c(3.8, 2.6, 2.3, 0.4),
    mar = c(0.7, 0.5, 0.6, 0.5),
    cex = 1,
    col = "#172D43"
  )
  shapes <- c(16, 17, 15)
  colors <- c(
    "#401259",
    "#1674A0",
    "#12A48F",
    "#85BE54",
    "#F2CD45"
  )
  panel <- function(y, r) {
    embed_plot(
      y,
      r,
      limits = c(1, 150),
      color_scheme = colors,
      num_colors = 5,
      pch = shapes[species],
      fixed_aspect = TRUE,
      show_axes = FALSE,
      cex = 1.16
    )
  }
  label <- function(s, side) {
    mtext(
      s,
      side = side,
      line = 0.5,
      font = 2,
      cex = 1.3
    )
  }

  input <- ranks[, "Input"]
  panel(pca, input)
  label("Unscaled PCA", 3)
  label("Original radii", 2)
  panel(scaled_pca, input)
  label("Scaled PCA", 3)
  panel(
    pca,
    ranks[, "Unscaled"]
  )
  label("Map radii", 2)
  panel(
    scaled_pca,
    ranks[, "Scaled"]
  )

  par(
    oma = rep(0, 4),
    mar = rep(0, 4),
    fig = c(0, 1, 0, 0.115),
    new = TRUE
  )
  plot.new()
  par(cex = 1.2)
  text(
    c(0.27, 0.73),
    0.7,
    c(
      "Most crowded",
      "Least crowded"
    )
  )
  points(
    seq(0.41, 0.59, 0.045),
    rep(0.7, 5),
    pch = 15,
    cex = 2,
    col = colors
  )
  legend(
    "bottom",
    legend = levels(species),
    pch = shapes,
    horiz = TRUE,
    bty = "n"
  )
}
plot_maps()
```

## t-SNE and UMAP

In the PCA example the scaling is explicit. t-SNE and UMAP adjust the
distance scale around each point even if you leave the columns alone.
Two points a centimeter apart can count as close in a sparse
neighborhood and far apart in a dense one. As a result, regions with
very different densities can look equally crowded.

That’s why [Narayan, Berger and
Cho](https://doi.org/10.1038/s41587-020-00801-7) developed den-SNE and
densMAP, available in [densVis](https://github.com/hhcho/densvis). Both
methods encourage the local radii in the map to correlate with those in
the original data. So we’d expect densMAP to have a higher local radius
correlation than vanilla UMAP.

A map could make the setosa group look much too compact relative to the
other two species. As long as the local radii stay in the same order,
Spearman’s rank correlation won’t penalize that exaggeration.

But suppose you spread out the denser of two well-separated clusters
until it becomes the more diffuse of the two. Every point could keep
exactly the same nearest neighbors, so
[`nn_preservation()`](https://jlmelville.github.io/quadra/reference/nn_preservation.md)
could still score 1. Local radius correlation would pick up the
reversal.
