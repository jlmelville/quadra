[![Last Commit](https://img.shields.io/github/last-commit/jlmelville/quadra)](https://github.com/jlmelville/quadra)
[![R-CMD-check](https://github.com/jlmelville/quadra/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/jlmelville/quadra/actions/workflows/R-CMD-check.yaml)
[![codecov](https://codecov.io/github/jlmelville/quadra/graph/badge.svg?token=HxTB6T6KmW)](https://codecov.io/github/jlmelville/quadra)

# Quadra: QUality Assessment of Dimensionality Reduction Algorithms

Quadra is an R package for measuring how well a dimensionality-reduction
embedding preserves structure from the input data.

## Installation

Install Quadra 0.5.0 from GitHub with [pak](https://pak.r-lib.org/).

```R
pak::pak("jlmelville/quadra@v0.5.0")
```

To install the development version, omit the tag.

```R
pak::pak("jlmelville/quadra")
```

Quadra requires rnndescent 0.3.0 or later. If you are upgrading a source installation, rebuild
Quadra after updating rnndescent so its compiled code uses the new distance functions.

Quadra contains C++ code, so installing from source requires the appropriate
build tools. On Windows, install
[Rtools](https://cran.r-project.org/bin/windows/Rtools/). On macOS, see the
[R for macOS FAQ](https://cran.r-project.org/bin/macosx/RMacOSX-FAQ.html#Installation-of-source-packages)
if compilation or linking fails.

## Quick Start

Nearest-neighbor preservation asks how many of each observation's input-space
neighbors remain neighbors in the embedding. Here is a small PCA example:

```R
library(quadra)

iris_x <- as.matrix(iris[, -5])
iris_pca <- stats::prcomp(iris_x, rank. = 2)$x

nn_preservation(
  iris_x, iris_pca, k = c(5, 15),
  nn_method_in = "brute"
)
```

Here `nnp5` is 0.64. On average, the PCA plot keeps just over three of each flower's five nearest
neighbors. Five neighbors chosen at random from the other 149 flowers would give an expected score
of about 0.034. Widen the neighborhood to 15 flowers and the fraction retained rises to about 0.80.

The development version chooses a neighbor search separately for the input and the map.
With an rnndescent version that provides `kdtree_knn()`, the default `"auto"` uses an exact
k-d tree for dense 2D or 3D Euclidean data, including squared Euclidean distances. Otherwise
it uses neighbor descent for the input and brute force for the map. Here we request brute
force for the four original measurements.

## Compare two maps

Does scaling each column to unit variance before PCA help? Keep the original measurements as
the reference for both maps. Draw the triplets and pairs once so both maps get the same
comparisons. Here we sample ten triplets per flower and 1,000 pairs in total.

```R
iris_scaled <- stats::prcomp(iris_x, scale. = TRUE, rank. = 2)$x
set.seed(42)
triplets <- sample_triplets(nrow(iris_x), n_triplets = 10)
pairs <- sample_pairs(nrow(iris_x), n_pairs = 1000)

score_map <- function(map) {
  c(
    nn_preservation(iris_x, map, k = 5, nn_method_in = "brute"),
    triplet = random_triplet_accuracy(iris_x, map, triplets = triplets),
    stress = random_pair_distance_stress(iris_x, map, pairs = pairs)
  )
}
rbind(pca = score_map(iris_pca), scaled_pca = score_map(iris_scaled))
```

Higher `nnp5` means more neighbors retained. Higher triplet accuracy means the map more often
preserves which of two flowers is closer to a third. Lower stress means the matched distances
agree more closely. Stress uses Euclidean distances by default in the development version
and squared Euclidean distances in quadra 0.5.0. Both versions scale distances separately
to the range 0 to 1 in each space. With these samples, unscaled PCA does better on all
three measures.

## Learn More

The [metric overview](https://jlmelville.github.io/quadra/articles/metrics-overview.html) helps
you choose a measure and decide whether to score the whole dataset or a sample. For individual
metrics, see the guides to
[local preservation](https://jlmelville.github.io/quadra/articles/local-preservation.html),
[global preservation](https://jlmelville.github.io/quadra/articles/global-preservation.html),
or [label retrieval](https://jlmelville.github.io/quadra/articles/label-retrieval.html).

For a worked example, pick the question closest to yours.

- Can you trust the digit next to yours in a UMAP plot?
  [Compare PCA, UMAP and t-SNE on MNIST](https://jlmelville.github.io/quadra/articles/mnist-pca-umap.html).
- What happens to the scores when two digits set the scale of a map?
  [Compare two LTSA fits](https://jlmelville.github.io/quadra/articles/ltsa-map-spread.html).
- Should a map preserve distances across a fold or along the sheet?
  [Unroll a Swiss roll](https://jlmelville.github.io/quadra/articles/reference-geometry.html).
- How can two clouds merge while their short distances still look perfect?
  [Compare the bands](https://jlmelville.github.io/quadra/articles/distance-band-fidelity.html).
- How does scaling before PCA affect density preservation?
  [Compare the two Iris PCA maps](https://jlmelville.github.io/quadra/articles/regional-spacing.html).

## Acknowledgments

[ZADU], the Python library by Hyeon Jeon and colleagues, pointed me to several measures, including
the [Gap Index] of Ros, Arleo and Paulovich. For Steadiness and Cohesiveness, Quadra follows ZADU
0.5.4 in how it weights shared neighbors and how it combines losses in the pointwise maps.

- [drnb] inspired three comparisons in Quadra. I compare the distance ranks of sampled pairs,
  estimate stress from sampled pairs, and compare counts of reciprocal neighbors between spaces.
- The distance-band profile comes from [Yoshio Takaeda's benchmark]. It asks how well distances
  are preserved among pairs that fall within a given radius in the input.
- For the Class Angular Distortion Index, Quadra follows [Gunaratne, Kobourov and Miller's code].
  The cosine of an angle can change by at most two, so dividing the mean squared change by four
  puts the score on a scale from zero to one.
- The idea of comparing distance distributions with Earth Mover's Distance comes from
  [Heiser and Lau's work on single-cell data]. Quadra estimates those distributions by sampling
  pairs of observations.

[ZADU]: https://github.com/hj-n/zadu
[drnb]: https://github.com/jlmelville/drnb
[Gap Index]: https://arxiv.org/abs/2607.28324
[Yoshio Takaeda's benchmark]: https://github.com/toorpia/dr-fidelity-benchmark
[Gunaratne, Kobourov and Miller's code]: https://github.com/KaviruGunaratne/cadi
[Heiser and Lau's work on single-cell data]: https://github.com/KenLauLab/DR-structure-preservation

## License

[GPLv3 or later](https://www.gnu.org/licenses/gpl-3.0.txt).
