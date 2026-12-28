# quadra 0.5.0.9000

## Breaking changes

* `nn_preservation()`, `local_radius_correlation()` and
  `mutual_neighbor_correlation()` now default to `nn_method_in = "auto"` and
  `nn_method_out = "auto"`. If rnndescent exports `kdtree_knn()`, Quadra uses
  its exact search for dense 2D and 3D data with Euclidean or squared
  Euclidean distances. It chooses separately for the input and the map.

  The tree uses double precision, breaks ties by observation index and
  draws no random numbers. Scores and subsequent random draws can change.
  To keep the previous searches, set `nn_method_in = "nnd"` and
  `nn_method_out = "brute"`. These are also the fallbacks when the tree is
  unavailable or inapplicable. With `"auto"`, passing extra search arguments
  in `nn_args_in` or `nn_args_out` keeps the previous method on that side.
  Supplied graphs bypass search as before.

* `random_pair_distance_correlation()`, `random_pair_distance_emd()`,
  `random_pair_distance_stress()` and `local_radius_correlation()` now use
  Euclidean distances by default for coordinates in both spaces. This can
  change Pearson correlation, EMD, stress and the ranking of mean neighbor
  distances. To use the previous distance units, set
  `metric_in = "sqeuclidean"` and `metric_out = "sqeuclidean"`.

  `local_radius_correlation()` still uses the distances stored in a supplied
  graph. Changing the metric argument for that graph has no effect.

## New features

* `exact_rank_profiles(..., edges = TRUE)` shows which neighbors each query
  lost, gained or retained. Compare their ranks and Euclidean distances in
  the reference and each embedding.

# quadra 0.5.0

* `selected_rank_profiles()` scores continuity, RNX, retained neighbors and
  optional input MRRE at the neighborhood sizes you choose. Save the reference
  neighbors with `rank_neighbors()` to compare successive maps on the same
  queries. Both functions can process queries in parallel with `n_threads`.
* Print a saved reference to see how many observations you queried and the
  largest `k` you can score. For a reference called `ref`, use `ref$neighbors`
  to inspect the indices.
* `nn_preservation()` and `nbr_pres_knn()` use less memory when comparing
  neighbor graphs. `mutual_neighbor_correlation()` also uses less memory
  when the neighbor indices are integers.
* `trustworthiness()`, `continuity()`, `rnx_curve()` and `rnx_auc()` run faster
  on dense distance matrices. Ties still follow column order.
* `nbr_pres()` now finds the neighborhood cutoff without fully sorting each
  row of distances. It still includes all neighbors tied at the cutoff and
  caps each score at one.

# quadra 0.4.2

* `mutual_neighbor_correlation()` counts reciprocal neighbors faster,
  especially for large `k`. For each requested `k`, counting now takes
  time proportional to the number of edges in the selected neighborhoods.
* Quadra rejects empty neighbor graphs and graphs with fewer than `k`
  columns before allocating memory to check their indices.
* You can interrupt long trustworthiness and continuity calculations
  more quickly when you request many values of `k`.

# quadra 0.4.1

* Reusing a neighbor graph is faster. Quadra now checks the indices for
  invalid values, duplicates and self-neighbors in one pass, including
  columns beyond the largest requested `k`.
* You can now interrupt `random_triplet_accuracy()` while it samples triplets
  in parallel. With the same seed and thread count, it draws the same
  triplets as in 0.4.0.

# quadra 0.4.0

## Neighbor search

* Quadra now asks NN-Descent for at least 30 neighbors when enough rows
  are available. Narrow searches could miss most of the nearest neighbors,
  even when comparing a map with itself. The wider search can change scores
  and increase search time. Set `min_search_k = 1` to restore the previous
  search width. Supplied graphs and explicit initial graphs keep their own
  widths. Returned graphs still contain only the requested neighbors.
* Reusing a graph without self-neighbors takes less time. Quadra still
  checks the entire index matrix and, for radius correlations, all distances.

## New measures and diagnostics

* `label_precision()` reports the fraction of neighbors with the query's
  label at one or more cutoffs. Use `query_rows` to score selected rows
  against the full graph and `ret_extra = TRUE` for per-query results.
* `steadiness_cohesiveness(..., ret_extra = TRUE)` now reports how many
  sampled groups included each point in each direction. Check `coverage`
  to distinguish unvisited points from points with no observed loss.

## Fixes

* Quadra now assigns zero cosine and correlation distances to duplicate
  rows, including those found by approximate searches. Rounding could
  produce positive stress or a spurious radius correlation even when
  every observation had an exact copy as its nearest neighbor.
* `pr_auc()` and `class_pair_auc()` now include queries whose matching
  and nonmatching candidates have identical sets of distances. AUC
  summaries also keep distinct numeric labels separate when they print alike.
* `gap_index()` now centers and uniformly rescales the embedding before
  triangulation. If the triangulation omits any points, the function
  stops instead of scoring the remaining triangles.
* Long serial calls to `random_triplet_accuracy()` now respond to interrupts
  while drawing triplets.

# quadra 0.3.0

## New features and requirements

* Require rnndescent 0.3.0 or later. Its compiled cosine and correlation distances preserve the
  expected values when otherwise ordinary coordinates are multiplied by `1e100`.
* Use `coords` and `query_rows` in `pr_auc()` or `roc_auc()` to score selected observations
  against the full candidate pool without building a square distance matrix.
* Read the number of shared neighbors at each requested size from the `retained` matrix in
  each embedding's `exact_rank_profiles()` result.
* Add `neighbor_dissimilarity()` to compare shared neighbors in two graphs and identify the
  observation pairs that gain or lose them.
* Add `exact_rank_profiles()` to compare Euclidean neighborhood ranks across embeddings without
  storing a full distance matrix. Use `query_rows` to check selected observations against the full
  candidate pool. Use `mrre = TRUE` to see how far the closest neighbors move in either direction.
* Add `steadiness_cohesiveness()` to check whether groups on the map hold together in the input
  and whether input groups hold together on the map. Neither check needs class labels.
* Return per-band fitted scale multipliers with detailed distance-band profiles.
* Add `class_pair_auc()` to see which pairs of classes became easier or harder to retrieve. It
  reports ROC and PR AUC and the number of queries that contribute to each score.
* Add `class_angular_distortion_index()` for directed class-pair angular distortion.
* Add `gap_index()` for regional area distortion in two-dimensional embeddings.
* Add per-anchor counts and accuracy with `random_triplet_accuracy(..., by_anchor = TRUE)`.
* Add `pointwise_rnx()` for observation-level RNX AUC and selected neighborhood sizes.
* Add `label_trustworthiness_continuity()` to compare the fraction of points closer to their own
  centroid for each pair of classes in the input and the embedding.
* Add `random_pair_distance_band_profile()` for Spearman correlation and fitted-scale stress
  across input-distance bands, with reusable pair samples.
* Add `pointwise_rank_preservation()` for observation-level trustworthiness and continuity.
* Add `local_procrustes()` for fixed-scale shape error on matched reference neighborhoods.

## Worked examples

* Compare PCA, UMAP and t-SNE on the same MNIST images. See which pixel neighbors each map keeps
  and how many of its first few neighbors show the same digit as the query.
* Compare two LTSA maps whose neighbor overlap is nearly identical even though two images dominate
  the spread of one map. The Swiss-roll example shows how the choice of reference geometry changes
  which embedding best preserves distances.

## Bug fixes and other improvements

* Make random-triplet result construction safe during garbage collection, without changing sampled
  comparisons or random-number sequences.
* Neighbor-overlap calculations no longer create `.Random.seed` when it is absent.
* Sampled pair and triplet metrics now report nonfinite computed distances as numerical failures.
* `random_pair_distance_stress()` avoids overflow and underflow when squaring large or small
  residuals.
* Exact-rank metrics can now be interrupted during calculation.
* `mutual_neighbor_correlation()` is faster.
* The global and local preservation guides now show how to detect collapsed embeddings whose scores
  appear perfect.

# quadra 0.2.1

## New features

* Random-pair distance metrics and `random_triplet_accuracy()` now accept reusable samples from
  `sample_pairs()` and `sample_triplets()`. With `ret_extra = TRUE`, they return the sampled
  comparisons with pair distances or triplet agreement outcomes.
* New `rnx_curve()` returns exact rank agreement by neighborhood size. `trustworthiness()` and
  `continuity()` now accept multiple `k` values.
* `roc_auc()` and `pr_auc()` now accept `ret_extra = TRUE` to return row-aligned query AUCs and the
  number of defined queries.

## Bug fixes and minor improvements

* `nbr_pres()`, `trustworthiness()`, `continuity()`, and `rnx_auc()` now reject nonfinite
  off-diagonal distances; diagonal values remain ignored.

# quadra 0.2.0

## New features

* New metric: `trustworthiness()` and `continuity()` for exact distance-matrix rank-penalty
  neighborhood preservation at a fixed `k`. Only useful for small datasets, though because it needs
  the full distance matrix.
* New metric: `local_radius_correlation()` for comparing local radius or scale preservation from raw
  observations or nearest-neighbor graphs with distances. Possibly useful for dimensionality
  reduction methods that attempt to retain the density of the input data (which standard t-SNE and
  UMAP do not).
* Added Spearman rank-correlation support to `random_pair_distance_correlation()` via
  `method = "spearman"`.
* New metric: `random_pair_distance_stress()` for sampled root mean squared differences between
  matched random-pair distances. This is like a traditional STRESS metric (basically the root mean
  square error between the input and output distances), but only sampling a subset of distances, so
  this can scale to larger datasets.
* New metric: `mutual_neighbor_correlation()` for comparing mutual-neighbor count patterns between
  input and output nearest-neighbor graphs.
* `random_triplet_accuracy()`, `rnx_auc()`, `nn_preservation()` and `nbr_pres_knn()` are now
  implemented with C++ so should be faster to calculate.

## Bug fixes and minor improvements

* Substantially improved input validation across the package.
* Corrected self-neighbor handling in `nbr_pres_knn()` and supplied nearest-neighbor graphs.
* `roc_auc()` and `pr_auc()` now handle retrieval problems with undefined rows consistently.
* `nbr_pres_knn()` now supports multithreaded calculations through `n_threads`.
* You can now install rnndescent from [CRAN](https://cran.r-project.org/package=rnndescent).
* `grain_size` for thread-handling has been removed from any API that exposed it.
* Numeric `random_triplet_accuracy()` sampling uses a new sampler, so the exact sample sequence can
  differ from earlier versions. Set the seed and thread count for reproducible results within this
  version. Matrix triplet inputs are unchanged.
* Fix for issue where index-only nearest neighbor graphs were not allowed for metrics that didn't
  need the distances.
* `nn_preservation()` now excludes the "self"-neighbor (i.e. the item itself) from nearest-neighbor
  graphs. When calculating the graph internally, `k + 1` extra neighbors will be requested from
  `rnndescent`.

# quadra 0.1.0 (November 20 2023)

## New features

* New function: `random_triplet_accuracy`, as used in the
  [PaCMAP paper](https://jmlr.org/papers/v22/20-1061.html) for evaluating global preservation.
* New function: `nn_preservation` a nearest neighbor preservation function which can use approximate
  nearest neighbors and multiple threads for faster calculations. It also supports metrics other
  than Euclidean.
* New function: `random_pair_distance_correlation` for evaluating global preservation, similar to
  the method used by [Becht and co-workers](https://doi.org/10.1038/nbt.4314).
* New function: `random_pair_distance_emd` for evaluating global preservation, similar to the method
  of [Heiser and Lau](https://doi.org/10.1016/j.celrep.2020.107576).
* Changed license to GPL3+.
* Building this package now requires compiling C++.
* This package also now has a non-CRAN dependency:
  [rnndescent](https://github.com/jlmelville/rnndescent), which is on github.

## Bug fixes and minor improvements

* Added a `NEWS.md` file to track changes to the package.

# quadra 0.0.0.9000 (December 31 2021)

* Initial version. MIT Licensed.
