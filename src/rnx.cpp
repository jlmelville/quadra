#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

#include <Rcpp.h>

#include <pforr.h>

#include "native-validation.h"
#include "rank-tree.h"

using namespace Rcpp;

namespace {

// Bound the control vector before reserving space for a copy. Check for
// duplicates without sorting so result columns and rows retain caller order.
void check_unique_positions(const IntegerVector &values, std::size_t available,
                            const char *name) {
  if (static_cast<std::size_t>(values.size()) > available ||
      (values.size() > 1 && Rf_any_duplicated(values, FALSE))) {
    stop("%s must contain unique values", name);
  }
}

void validate_query_rows(const IntegerVector &rows, int n_obs) {
  if (rows.size() == 0) {
    stop("query_rows must be nonempty");
  }
  check_unique_positions(rows, n_obs, "query_rows");
  for (const int row : rows) {
    if (row < 1 || row > n_obs) {
      stop("query_rows contains a position outside the reference");
    }
  }
}

} // namespace

int validate_exact_distance_matrices(const NumericMatrix &din,
                                     const NumericMatrix &dout) {
  if (din.nrow() != dout.nrow() || din.ncol() != dout.ncol()) {
    stop("din and dout must have the same dimensions");
  }
  if (din.nrow() != din.ncol()) {
    stop("din and dout must be square distance matrices");
  }
  if (din.nrow() < 3) {
    stop("exact rank metrics require at least three observations");
  }
  return din.nrow();
}

bool rank_value_less(double lhs, double rhs) {
  const bool lhs_missing = std::isnan(lhs);
  const bool rhs_missing = std::isnan(rhs);
  if (lhs_missing || rhs_missing) {
    return !lhs_missing && rhs_missing;
  }
  return lhs < rhs;
}

std::vector<std::size_t> first_tie_ranks(const std::vector<double> &distances,
                                         std::size_t row) {
  const auto n_obs = distances.size();
  std::vector<std::size_t> order;
  order.reserve(n_obs - 1);
  for (std::size_t col = 0; col < n_obs; ++col) {
    if (col != row) {
      order.push_back(col);
    }
  }

  std::stable_sort(order.begin(), order.end(),
                   [&](std::size_t lhs, std::size_t rhs) {
                     return rank_value_less(distances[lhs], distances[rhs]);
                   });

  std::vector<std::size_t> ranks(n_obs, 0);
  for (std::size_t rank = 0; rank < order.size(); ++rank) {
    ranks[order[rank]] = rank + 1;
  }
  return ranks;
}

std::vector<std::size_t> row_ranks_first_ties(const NumericMatrix &distances,
                                              std::size_t row,
                                              std::vector<double> &buffer) {
  // Gather the strided row once so the sort compares contiguous values.
  for (std::size_t col = 0; col < buffer.size(); ++col) {
    buffer[col] = distances(row, col);
  }
  return first_tie_ranks(buffer, row);
}

void accumulate_max_ranks(const std::vector<std::size_t> &ranks_in,
                          const std::vector<std::size_t> &ranks_out,
                          std::size_t row, std::vector<double> &histogram) {
  for (std::size_t j = 0; j < ranks_in.size(); ++j) {
    if (j != row) {
      ++histogram[std::max(ranks_in[j], ranks_out[j])];
    }
  }
}

void add_max_ranks(const NumericMatrix &din, const NumericMatrix &dout,
                   std::vector<double> &buffer, std::size_t row,
                   std::vector<double> &histogram) {
  const auto ranks_in = row_ranks_first_ties(din, row, buffer);
  const auto ranks_out = row_ranks_first_ties(dout, row, buffer);
  accumulate_max_ranks(ranks_in, ranks_out, row, histogram);
}

std::vector<double> max_rank_histogram(const NumericMatrix &din,
                                       const NumericMatrix &dout,
                                       std::size_t n_obs) {
  const std::size_t n_ranks = n_obs - 1;
  std::vector<double> histogram(n_ranks + 1, 0);
  std::vector<double> buffer(n_obs);

  for (std::size_t i = 0; i < n_obs; ++i) {
    if (i % 16 == 0) {
      Rcpp::checkUserInterrupt();
    }
    add_max_ranks(din, dout, buffer, i, histogram);
  }
  return histogram;
}

double rnx_at_k(double overlap_count, std::size_t n_queries,
                std::size_t n_ranks, std::size_t k) {
  const double size = static_cast<double>(k);
  const double ranks = static_cast<double>(n_ranks);
  const double qnx = overlap_count / (size * static_cast<double>(n_queries));
  return ((qnx * ranks) - size) / (ranks - size);
}

double rnx_auc_from_max_rank_histogram(const std::vector<double> &histogram,
                                       std::size_t n_queries,
                                       std::vector<double> *counts = nullptr) {
  const std::size_t n_ranks = histogram.size() - 1;
  double top_left = 0;
  double num = 0;
  double den = 0;
  for (std::size_t k = 1; k < n_ranks; ++k) {
    top_left += histogram[k];
    const double rnx = rnx_at_k(top_left, n_queries, n_ranks, k);
    if (counts != nullptr) {
      (*counts)[k] = top_left;
    }
    const double size = static_cast<double>(k);
    num += rnx / size;
    den += 1.0 / size;
  }
  return num / den;
}

std::vector<std::size_t> validate_rank_penalty_ks(const IntegerVector &k,
                                                  std::size_t n_obs) {
  if (k.size() < 1) {
    stop("k must be nonempty");
  }
  check_unique_positions(k, (n_obs - 1) / 2, "k");
  std::vector<std::size_t> rank_ks;
  rank_ks.reserve(k.size());
  for (R_xlen_t i = 0; i < k.size(); ++i) {
    const int rank_k = k[i];
    if (rank_k == NA_INTEGER || rank_k < 1) {
      stop("k must contain positive integers");
    }
    const auto rank_k_size = static_cast<std::size_t>(rank_k);
    if ((2 * rank_k_size) >= n_obs) {
      stop("k must be less than half the number of observations");
    }
    rank_ks.push_back(rank_k_size);
  }
  return rank_ks;
}

NumericVector rank_penalty_scores(const NumericMatrix &din,
                                  const NumericMatrix &dout,
                                  const IntegerVector &k, bool continuity) {
  const std::size_t n_obs = validate_exact_distance_matrices(din, dout);
  const auto rank_ks = validate_rank_penalty_ks(k, n_obs);
  std::vector<double> penalties(rank_ks.size(), 0);
  std::vector<double> buffer(n_obs);

  for (std::size_t i = 0; i < n_obs; ++i) {
    const auto ranks_in = row_ranks_first_ties(din, i, buffer);
    const auto ranks_out = row_ranks_first_ties(dout, i, buffer);

    for (std::size_t j = 0; j < n_obs; ++j) {
      // A single row can require a pass over many cutoffs per neighbor.
      if (j % 1024 == 0) {
        Rcpp::checkUserInterrupt();
      }
      if (j == i) {
        continue;
      }
      const std::size_t neighborhood_rank =
          continuity ? ranks_in[j] : ranks_out[j];
      const std::size_t penalty_rank = continuity ? ranks_out[j] : ranks_in[j];
      for (std::size_t k_idx = 0; k_idx < rank_ks.size(); ++k_idx) {
        const std::size_t rank_k = rank_ks[k_idx];
        if (neighborhood_rank <= rank_k && penalty_rank > rank_k) {
          penalties[k_idx] += static_cast<double>(penalty_rank - rank_k);
        }
      }
    }
  }

  NumericVector scores(k.size());
  for (R_xlen_t k_idx = 0; k_idx < scores.size(); ++k_idx) {
    const std::size_t rank_k = rank_ks[k_idx];
    const double normalization =
        static_cast<double>(n_obs) * static_cast<double>(rank_k) *
        static_cast<double>((2 * n_obs) - (3 * rank_k) - 1);
    scores[k_idx] = 1.0 - ((2.0 * penalties[k_idx]) / normalization);
  }
  return scores;
}

// [[Rcpp::export(rng = false)]]
double rnx_auc_direct(const NumericMatrix &din, const NumericMatrix &dout) {
  const std::size_t n_obs = validate_exact_distance_matrices(din, dout);
  const auto histogram = max_rank_histogram(din, dout, n_obs);
  return rnx_auc_from_max_rank_histogram(histogram, n_obs);
}

std::vector<std::size_t> validate_rnx_curve_ks(const IntegerVector &k,
                                               std::size_t n_ranks) {
  check_unique_positions(k, n_ranks - 1, "k");
  std::vector<std::size_t> rank_ks;
  rank_ks.reserve(k.size());
  for (R_xlen_t i = 0; i < k.size(); ++i) {
    const int rank_k = k[i];
    if (rank_k == NA_INTEGER || rank_k < 1) {
      stop("k must contain positive integers");
    }
    const auto rank_k_size = static_cast<std::size_t>(rank_k);
    if (rank_k_size >= n_ranks) {
      stop("k must be less than the number of non-self observations");
    }
    rank_ks.push_back(rank_k_size);
  }
  return rank_ks;
}

// [[Rcpp::export(rng = false)]]
NumericVector rnx_curve_direct(const NumericMatrix &din,
                               const NumericMatrix &dout,
                               const IntegerVector &k) {
  const std::size_t n_obs = validate_exact_distance_matrices(din, dout);
  const std::size_t n_ranks = n_obs - 1;
  if (k.size() < 1) {
    stop("k must be nonempty");
  }
  const auto rank_ks = validate_rnx_curve_ks(k, n_ranks);

  const auto histogram = max_rank_histogram(din, dout, n_obs);
  std::vector<double> full_curve(n_ranks, 0);
  double top_left = 0;
  for (std::size_t rank_k = 1; rank_k < n_ranks; ++rank_k) {
    top_left += histogram[rank_k];
    full_curve[rank_k] = rnx_at_k(top_left, n_obs, n_ranks, rank_k);
  }

  NumericVector curve(k.size());
  for (R_xlen_t i = 0; i < curve.size(); ++i) {
    curve[i] = full_curve[rank_ks[i]];
  }
  return curve;
}

// [[Rcpp::export(rng = false)]]
NumericVector trustworthiness_exact_multi(const NumericMatrix &din,
                                          const NumericMatrix &dout,
                                          const IntegerVector &k) {
  return rank_penalty_scores(din, dout, k, false);
}

// [[Rcpp::export(rng = false)]]
NumericVector continuity_exact_multi(const NumericMatrix &din,
                                     const NumericMatrix &dout,
                                     const IntegerVector &k) {
  return rank_penalty_scores(din, dout, k, true);
}

std::vector<double>
penalty_normalizers(std::size_t n_obs,
                    const std::vector<std::size_t> &rank_ks) {
  std::vector<double> normalizers;
  normalizers.reserve(rank_ks.size());
  for (const auto rank_k : rank_ks) {
    normalizers.push_back(static_cast<double>(rank_k) *
                          static_cast<double>((2 * n_obs) - (3 * rank_k) - 1));
  }

  return normalizers;
}

void set_row_penalties(const std::vector<std::size_t> &ranks_in,
                       const std::vector<std::size_t> &ranks_out,
                       const std::vector<std::size_t> &rank_ks,
                       const std::vector<double> &normalizers,
                       std::size_t result_row, NumericMatrix &trustworthiness,
                       NumericMatrix &continuity) {
  for (std::size_t col = 0; col < rank_ks.size(); ++col) {
    if (col % 16 == 0) {
      Rcpp::checkUserInterrupt();
    }
    const auto rank_k = rank_ks[col];
    double false_penalty = 0;
    double missing_penalty = 0;
    for (std::size_t j = 0; j < ranks_in.size(); ++j) {
      // Self has rank zero in both spaces and incurs neither penalty.
      const auto ri = ranks_in[j];
      const auto ro = ranks_out[j];
      if (ro <= rank_k && ri > rank_k) {
        false_penalty += static_cast<double>(ri - rank_k);
      } else if (ri <= rank_k && ro > rank_k) {
        missing_penalty += static_cast<double>(ro - rank_k);
      }
    }
    trustworthiness(result_row, col) =
        1.0 - 2.0 * false_penalty / normalizers[col];
    continuity(result_row, col) =
        1.0 - 2.0 * missing_penalty / normalizers[col];
  }
}

// [[Rcpp::export(rng = false)]]
List pointwise_rank_preservation_exact(const NumericMatrix &din,
                                       const NumericMatrix &dout,
                                       const IntegerVector &k) {
  const int n_obs = validate_exact_distance_matrices(din, dout);
  const int n_sizes = quadra::checked_matrix_extent(k.size(), "k");
  const auto rank_ks = validate_rank_penalty_ks(k, n_obs);
  quadra::checked_matrix_size<double>(n_obs, n_sizes, "pointwise rank output");
  NumericMatrix trustworthiness(n_obs, n_sizes);
  NumericMatrix continuity(n_obs, n_sizes);
  const auto normalizers = penalty_normalizers(n_obs, rank_ks);
  std::vector<double> buffer(n_obs);

  for (int i = 0; i < n_obs; ++i) {
    const auto ranks_in = row_ranks_first_ties(din, i, buffer);
    const auto ranks_out = row_ranks_first_ties(dout, i, buffer);
    set_row_penalties(ranks_in, ranks_out, rank_ks, normalizers, i,
                      trustworthiness, continuity);
  }

  return List::create(Named("trustworthiness") = trustworthiness,
                      Named("continuity") = continuity);
}

// [[Rcpp::export(rng = false)]]
List pointwise_rnx_exact(const NumericMatrix &din, const NumericMatrix &dout,
                         const IntegerVector &k) {
  const int n_obs = validate_exact_distance_matrices(din, dout);
  const int n_sizes = quadra::checked_matrix_extent(k.size(), "k");
  const std::size_t n_ranks = n_obs - 1;
  const auto rank_ks = validate_rnx_curve_ks(k, n_ranks);
  quadra::checked_matrix_size<double>(n_obs, n_sizes, "pointwise RNX output");
  NumericVector auc(n_obs);
  NumericMatrix curve(n_obs, n_sizes);
  std::vector<double> histogram(n_ranks + 1, 0);
  std::vector<double> row_counts(rank_ks.empty() ? 0 : n_ranks);
  std::vector<double> buffer(n_obs);

  for (int i = 0; i < n_obs; ++i) {
    if (i % 16 == 0) {
      Rcpp::checkUserInterrupt();
    }
    std::fill(histogram.begin(), histogram.end(), 0);
    add_max_ranks(din, dout, buffer, i, histogram);
    auc[i] = rnx_auc_from_max_rank_histogram(
        histogram, 1, rank_ks.empty() ? nullptr : &row_counts);
    for (std::size_t col = 0; col < rank_ks.size(); ++col) {
      curve(i, col) =
          rnx_at_k(row_counts[rank_ks[col]], 1, n_ranks, rank_ks[col]);
    }
  }
  return List::create(Named("auc") = auc, Named("curve") = curve);
}

// Take the data pointer on the main thread, before dispatching any queries.
struct Coordinates {
  const double *data;
  std::size_t n;
  int dims;
  explicit Coordinates(const NumericMatrix &x)
      : data(x.begin()), n(x.nrow()), dims(x.ncol()) {}
};

// Form Euclidean distances in coordinate order, as in stats::dist(). Updating
// all candidates together keeps the inner loop contiguous in R's columns.
template <typename Vector>
void fill_euclidean_distances(const Coordinates &x, std::size_t row,
                              Vector &distances) {
  std::fill(distances.begin(), distances.end(), 0.0);
  for (int dim = 0; dim < x.dims; ++dim) {
    const double *column = x.data + static_cast<std::size_t>(dim) * x.n;
    const double anchor = column[row];
    for (std::size_t j = 0; j < x.n; ++j) {
      const double delta = anchor - column[j];
      distances[j] += delta * delta;
    }
  }
  for (auto &value : distances) {
    if (!std::isfinite(value)) {
      throw std::runtime_error("Nonfinite computed Euclidean distance");
    }
    value = std::sqrt(value);
  }
}

// [[Rcpp::export(rng = false)]]
NumericVector euclidean_distances_from_row(const NumericMatrix &x, int row) {
  if (row < 1 || row > x.nrow()) {
    stop("row must index a coordinate row");
  }
  NumericVector distances(x.nrow());
  fill_euclidean_distances(Coordinates(x), row - 1, distances);
  return distances;
}

std::vector<std::size_t> euclidean_row_ranks(const NumericMatrix &x,
                                             std::size_t row,
                                             std::vector<double> &distances) {
  fill_euclidean_distances(Coordinates(x), row, distances);
  return first_tie_ranks(distances, row);
}

// Each selected rank occurs exactly once, so every nonzero slot is
// overwritten before the prefix sum for this row.
void set_relative_rank_errors(const std::vector<std::size_t> &selected,
                              const std::vector<std::size_t> &other,
                              const std::vector<std::size_t> &sizes,
                              const std::vector<double> &normalizers,
                              std::vector<double> &errors, int row,
                              NumericMatrix &result) {
  for (std::size_t j = 0; j < selected.size(); ++j) {
    const auto rank = selected[j];
    if (rank > 0 && rank < errors.size()) {
      const double r = static_cast<double>(rank);
      errors[rank] = std::abs(static_cast<double>(other[j]) - r) / r;
    }
  }
  std::partial_sum(errors.begin(), errors.end(), errors.begin());
  for (std::size_t col = 0; col < sizes.size(); ++col) {
    const auto k = sizes[col];
    result(row, col) = errors[k] / normalizers[k];
  }
}

struct RankEdges {
  std::vector<int> query, neighbor, rank_in, rank_out;
  std::vector<double> distance_in, distance_out;

  void append(int anchor, const std::vector<std::size_t> &reference,
              const std::vector<double> &input_distances,
              const std::vector<std::size_t> &embedded,
              const std::vector<double> &map_distances, std::size_t width) {
    // Self has rank zero. Keep the union once, even for multiple cutoffs.
    for (std::size_t j = 0; j < reference.size(); ++j) {
      if (reference[j] == 0 || std::min(reference[j], embedded[j]) > width)
        continue;
      query.push_back(anchor);
      neighbor.push_back(static_cast<int>(j + 1));
      rank_in.push_back(static_cast<int>(reference[j]));
      rank_out.push_back(static_cast<int>(embedded[j]));
      distance_in.push_back(input_distances[j]);
      distance_out.push_back(map_distances[j]);
    }
  }

  DataFrame as_data_frame() const {
    return DataFrame::create(
        Named("query") = query, Named("neighbor") = neighbor,
        Named("rank_in") = rank_in, Named("rank_out") = rank_out,
        Named("distance_in") = distance_in,
        Named("distance_out") = distance_out);
  }
};

struct CoordinateRankProfile {
  NumericMatrix trustworthiness;
  NumericMatrix continuity;
  NumericVector auc;
  NumericMatrix curve;
  IntegerMatrix retained;
  NumericMatrix mrre_input;
  NumericMatrix mrre_output;
  CoordinateRankProfile(int n, int n_sizes, bool mrre)
      : trustworthiness(n, n_sizes), continuity(n, n_sizes), auc(n),
        curve(n, n_sizes), retained(n, n_sizes),
        mrre_input(n, mrre ? n_sizes : 0), mrre_output(n, mrre ? n_sizes : 0) {}
};

std::vector<double>
relative_rank_normalizers(int n, const std::vector<std::size_t> &sizes,
                          bool mrre) {
  const auto max_k = mrre ? *std::max_element(sizes.begin(), sizes.end()) : 0;
  std::vector<double> normalizers(max_k + 1);
  for (std::size_t r = 1; r <= max_k; ++r) {
    const double rank = static_cast<double>(r);
    normalizers[r] = normalizers[r - 1] + (n - 2.0 * rank) / rank;
  }
  return normalizers;
}

// [[Rcpp::export(rng = false)]]
List coordinate_rank_profiles(const NumericMatrix &input,
                              const List &embeddings, const IntegerVector &k,
                              bool mrre, const IntegerVector &query_rows,
                              bool edges) {
  const int n = input.nrow();
  if (n < 3 || input.ncol() < 1 || embeddings.size() < 1) {
    stop("Expected reference coordinates and at least one embedding");
  }
  const int n_queries =
      quadra::checked_matrix_extent(query_rows.size(), "query_rows");
  const int n_sizes = quadra::checked_matrix_extent(k.size(), "k");
  const auto sizes = validate_rank_penalty_ks(k, n);
  validate_query_rows(query_rows, n);
  quadra::checked_matrix_size<double>(n_queries, n_sizes,
                                      "rank profile output");
  const auto normalizers = penalty_normalizers(n, sizes);
  const auto mrre_normalizers = relative_rank_normalizers(n, sizes, mrre);
  std::vector<double> errors(mrre_normalizers.size());
  std::vector<NumericMatrix> maps;
  std::vector<CoordinateRankProfile> profiles;
  for (R_xlen_t m = 0; m < embeddings.size(); ++m) {
    NumericMatrix map = as<NumericMatrix>(embeddings[m]);
    if (map.nrow() != n || map.ncol() < 1) {
      stop("Each embedding must have the same rows as the reference");
    }
    maps.push_back(map);
    profiles.emplace_back(n_queries, n_sizes, mrre);
  }
  std::vector<double> distances(n), histogram(n), row_counts(n);
  const auto width = *std::max_element(sizes.begin(), sizes.end());
  std::vector<RankEdges> edge_tables(edges ? maps.size() : 0);
  // Otherwise the embedding can overwrite the input distances as before.
  std::vector<double> input_distances(edges ? n : 0);
  for (int q = 0; q < n_queries; ++q) {
    const int anchor = query_rows[q] - 1;
    checkUserInterrupt();
    const auto reference =
        euclidean_row_ranks(input, anchor, edges ? input_distances : distances);
    for (std::size_t m = 0; m < maps.size(); ++m) {
      checkUserInterrupt();
      const auto embedded = euclidean_row_ranks(maps[m], anchor, distances);
      if (edges) {
        edge_tables[m].append(query_rows[q], reference, input_distances,
                              embedded, distances, width);
      }
      auto &p = profiles[m];
      set_row_penalties(reference, embedded, sizes, normalizers, q,
                        p.trustworthiness, p.continuity);
      if (mrre) {
        set_relative_rank_errors(reference, embedded, sizes, mrre_normalizers,
                                 errors, q, p.mrre_input);
        set_relative_rank_errors(embedded, reference, sizes, mrre_normalizers,
                                 errors, q, p.mrre_output);
      }
      std::fill(histogram.begin(), histogram.end(), 0.0);
      accumulate_max_ranks(reference, embedded, anchor, histogram);
      p.auc[q] = rnx_auc_from_max_rank_histogram(histogram, 1, &row_counts);
      for (std::size_t col = 0; col < sizes.size(); ++col) {
        const auto size = sizes[col];
        p.retained(q, col) = static_cast<int>(row_counts[size]);
        p.curve(q, col) = rnx_at_k(row_counts[size], 1, n - 1, size);
      }
    }
  }
  List result(embeddings.size());
  for (R_xlen_t m = 0; m < result.size(); ++m) {
    const auto &p = profiles[m];
    List profile = List::create(Named("trustworthiness") = p.trustworthiness,
                                Named("continuity") = p.continuity,
                                Named("auc") = p.auc, Named("curve") = p.curve);
    if (mrre) {
      profile["mrre_input"] = p.mrre_input;
      profile["mrre_output"] = p.mrre_output;
    }
    profile["retained"] = p.retained;
    if (edges)
      profile["edges"] = edge_tables[m].as_data_frame();
    result[m] = profile;
  }
  return result;
}

namespace {

// R's interrupt and allocation APIs stay on the calling thread. Each worker
// owns its scratch space and writes disjoint rows of preallocated results.
template <typename Worker>
void rank_batches(std::size_t n, std::size_t batch, std::size_t threads,
                  Worker worker) {
  for (std::size_t start = 0; start < n; start += batch) {
    checkUserInterrupt();
    pforr::parallel_for(start, std::min(start + batch, n), worker, threads, 4);
  }
}

void scan_selected_ranks(const Coordinates &map, int row, const int *neighbors,
                         std::size_t stride, std::vector<double> &distances,
                         std::vector<int> &ranks) {
  fill_euclidean_distances(map, row, distances);
  // Contiguous counts are cheap even for several hundred neighbors. For
  // wider prefixes, bound the work by the cost of one full ranking.
  if (ranks.size() > 768) {
    const auto all = first_tie_ranks(distances, row);
    for (std::size_t j = 0; j < ranks.size(); ++j) {
      ranks[j] = static_cast<int>(all[neighbors[j * stride] - 1]);
    }
    return;
  }

  distances[row] = std::numeric_limits<double>::infinity();
  for (std::size_t j = 0; j < ranks.size(); ++j) {
    const std::size_t id = neighbors[j * stride] - 1;
    const double d = distances[id];
    int preceding = 0;
    // Only lower row numbers win a tie.
    for (std::size_t i = 0; i < id; ++i)
      preceding += distances[i] <= d;
    for (std::size_t i = id + 1; i < map.n; ++i)
      preceding += distances[i] < d;
    ranks[j] = preceding + 1;
  }
}

} // namespace

// [[Rcpp::export(rng = false)]]
IntegerMatrix rank_neighbor_indices(const NumericMatrix &input, int k,
                                    const IntegerVector &query_rows,
                                    double n_threads) {
  const auto threads = quadra::checked_thread_count(n_threads);
  if (input.ncol() < 1 || k < 1 || k > (input.nrow() - 1) / 2) {
    stop("Invalid reference coordinates or neighborhood size");
  }
  validate_query_rows(query_rows, input.nrow());
  const auto nq =
      quadra::checked_matrix_extent(query_rows.size(), "query_rows");
  quadra::checked_matrix_size<int>(nq, k, "rank neighbors");
  IntegerMatrix neighbors(nq, k);
  const Coordinates x(input);
  const int *rows = query_rows.begin();
  int *out = neighbors.begin();

  rank_batches(nq, 64, threads, [&](std::size_t first, std::size_t end) {
    std::vector<double> distances(x.n);
    std::vector<int> order(x.n);
    for (auto i = first; i < end; ++i) {
      const int row = rows[i] - 1;
      fill_euclidean_distances(x, row, distances);
      distances[row] = std::numeric_limits<double>::infinity();
      std::iota(order.begin(), order.end(), 0);
      std::partial_sort(order.begin(), order.begin() + k, order.end(),
                        [&](int a, int b) {
                          return distances[a] < distances[b] ||
                                 (distances[a] == distances[b] && a < b);
                        });
      for (int j = 0; j < k; ++j)
        out[i + static_cast<std::size_t>(j) * nq] = order[j] + 1;
    }
  });
  return neighbors;
}

// [[Rcpp::export(rng = false)]]
List selected_rank_profile(const NumericMatrix &embedding,
                           const IntegerMatrix &neighbors,
                           const IntegerVector &query_rows,
                           const IntegerVector &k, bool mrre,
                           double n_threads) {
  const auto threads = quadra::checked_thread_count(n_threads);
  const int n = embedding.nrow();
  const int nq = neighbors.nrow();
  if (n < 3 || embedding.ncol() < 1 || query_rows.size() != nq) {
    stop("Incompatible embedding and query dimensions");
  }
  validate_query_rows(query_rows, n);
  const auto sizes = validate_rank_penalty_ks(k, n);
  const auto width = *std::max_element(sizes.begin(), sizes.end());
  if (width > static_cast<std::size_t>(neighbors.ncol())) {
    stop("Too few reference neighbors for k");
  }
  const int *ids = neighbors.begin(), *rows = query_rows.begin();
  std::vector<int> seen(n, -1);
  for (int i = 0; i < nq; ++i) {
    if (i % 1024 == 0)
      checkUserInterrupt();
    for (std::size_t j = 0; j < width; ++j) {
      const int id = ids[i + j * nq];
      if (id < 1 || id > n || id == rows[i] || seen[id - 1] == i) {
        stop("Expected distinct, non-self reference neighbors within the "
             "embedding");
      }
      seen[id - 1] = i;
    }
  }

  const int nk = quadra::checked_matrix_extent(k.size(), "k");
  quadra::checked_matrix_size<double>(nq, nk, "rank profile output");
  NumericMatrix continuity(nq, nk), curve(nq, nk), error(nq, mrre ? nk : 0);
  IntegerMatrix retained(nq, nk);
  double *scores = continuity.begin(), *rnx = curve.begin(),
         *errors = error.begin();
  int *counts = retained.begin();
  const auto normalizers = penalty_normalizers(n, sizes);
  const auto divisors = relative_rank_normalizers(n, sizes, mrre);

  const Coordinates map(embedding);
  // Small batches often finish scanning before a shared index pays off.
  const quadra::RankTree tree(map.data, n, map.dims == 2 && nq >= 256);
  const std::size_t batch = tree.empty() ? 64 : 1024;
  rank_batches(nq, batch, threads, [&](std::size_t first, std::size_t end) {
    std::vector<int> ranks(width);
    std::vector<double> distances(tree.empty() ? n : 0);
    std::vector<double> relative(mrre ? width + 1 : 0);
    for (auto i = first; i < end; ++i) {
      const int row = rows[i] - 1;
      if (tree.empty()) {
        scan_selected_ranks(map, row, ids + i, nq, distances, ranks);
      } else {
        tree.ranks(map.data, map.data + map.n, row, ids + i, nq, ranks);
      }
      if (mrre) {
        for (std::size_t j = 0; j < width; ++j) {
          const double r = static_cast<double>(j + 1);
          relative[j + 1] = relative[j] + std::abs(ranks[j] - r) / r;
        }
      }
      for (std::size_t col = 0; col < sizes.size(); ++col) {
        const auto size = sizes[col];
        int shared = 0;
        double penalty = 0;
        for (std::size_t j = 0; j < size; ++j) {
          const auto rank = static_cast<std::size_t>(ranks[j]);
          if (rank <= size)
            ++shared;
          else
            penalty += static_cast<double>(rank - size);
        }
        const auto offset = i + col * nq;
        counts[offset] = shared;
        scores[offset] = 1.0 - 2.0 * penalty / normalizers[col];
        rnx[offset] = rnx_at_k(shared, 1, n - 1, size);
        if (mrre)
          errors[offset] = relative[size] / divisors[size];
      }
    }
  });
  List profile =
      List::create(Named("continuity") = continuity, Named("curve") = curve);
  if (mrre)
    profile["mrre_input"] = error;
  profile["retained"] = retained;
  return profile;
}
