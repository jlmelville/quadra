#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

#include <Rcpp.h>

#include "native-validation.h"
#include "neighbor-overlap-core.h"

using namespace Rcpp;

namespace {

// Scan the full graph before any caller removes self or selects a prefix.
// Each entry records the last row in which that neighbor appeared.
template <int RTYPE> List scan_neighbor_rows(const Matrix<RTYPE> &idx) {
  const int n = idx.nrow();
  const int width = idx.ncol();
  if (n < 1 || width < 1) {
    stop("idx must have at least one row and one column");
  }
  std::vector<int> last_seen(n, -1);
  bool non_integer = false;
  bool out_of_range = false;
  bool duplicate = false;
  bool self = false;
  for (int i = 0; i < n; ++i) {
    if (i % 1024 == 0) {
      checkUserInterrupt();
    }
    for (int j = 0; j < width; ++j) {
      const auto value = idx(i, j);
      if (!traits::is_finite<RTYPE>(value) || value != std::floor(value)) {
        non_integer = true;
        continue;
      }
      if (value < 1 || value > n) {
        out_of_range = true;
        continue;
      }
      const int neighbor = static_cast<int>(value) - 1;
      self |= neighbor == i;
      duplicate |= last_seen[neighbor] == i;
      last_seen[neighbor] = i;
    }
  }
  // Let R report errors in the same order regardless of their row positions.
  return List::create(_["non_integer"] = non_integer,
                      _["out_of_range"] = out_of_range,
                      _["duplicate"] = duplicate, _["self"] = self);
}

} // namespace

// [[Rcpp::export(rng = false)]]
List scan_neighbor_indices(SEXP idx) {
  return std::visit(
      [](const auto &matrix) { return scan_neighbor_rows(matrix); },
      quadra::neighbor_matrix(idx));
}

std::vector<quadra::detail::KQuery> prepare_k_queries(const IntegerVector &k,
                                                      std::size_t max_cols) {
  if (k.size() < 1) {
    stop("k must be nonempty");
  }

  std::vector<quadra::detail::KQuery> queries;
  queries.reserve(std::min(static_cast<std::size_t>(k.size()), max_cols));
  for (R_xlen_t i = 0; i < k.size(); ++i) {
    if (k[i] == NA_INTEGER || k[i] < 1) {
      stop("k must contain positive integers");
    }
    const auto value = static_cast<std::size_t>(k[i]);
    if (value > max_cols) {
      stop("k cannot be larger than the number of columns in idx or ref_idx");
    }
    if (queries.size() == max_cols) {
      stop("k must contain unique values");
    }
    queries.push_back({value, static_cast<std::size_t>(i)});
  }

  std::sort(
      queries.begin(), queries.end(),
      [](const quadra::detail::KQuery &lhs, const quadra::detail::KQuery &rhs) {
        return lhs.value < rhs.value;
      });
  for (std::size_t i = 1; i < queries.size(); ++i) {
    if (queries[i].value == queries[i - 1].value) {
      stop("k must contain unique values");
    }
  }
  return queries;
}

namespace {

template <int RTYPE>
void check_neighbor_indices(const Matrix<RTYPE> &idx, std::size_t n_cols) {
  const auto n = idx.nrow();
  const auto cells = static_cast<std::size_t>(n) * n_cols;
  const auto *data = idx.begin();
  for (std::size_t i = 0; i < cells; ++i) {
    quadra::checked_neighbor_index(data[i], n);
  }
}

template <int T, int U>
IntegerMatrix overlap_counts(const Matrix<T> &idx, const Matrix<U> &ref_idx,
                             const IntegerVector &k, double n_threads) {
  if (idx.nrow() != ref_idx.nrow()) {
    stop("idx and ref_idx must have the same number of rows");
  }

  const int n_sizes = quadra::checked_matrix_extent(k.size(), "k");
  const auto queries =
      prepare_k_queries(k, std::min(idx.ncol(), ref_idx.ncol()));
  const std::size_t n_obs = idx.nrow();
  const std::size_t max_k = queries.back().value;
  const std::size_t thread_count = quadra::checked_thread_count(n_threads);
  const auto cells = quadra::checked_matrix_size<int>(
      n_obs, queries.size(), "neighbor-overlap output");

  // Validate on the R thread. Workers only read the materialized buffers
  // and join before either matrix goes out of scope.
  check_neighbor_indices(idx, max_k);
  check_neighbor_indices(ref_idx, max_k);

  std::vector<int> counts(cells, 0);
  quadra::detail::compute_overlap_counts(idx.begin(), ref_idx.begin(), n_obs,
                                         queries, counts, thread_count);

  IntegerMatrix result(idx.nrow(), n_sizes);
  std::copy(counts.begin(), counts.end(), result.begin());
  return result;
}

} // namespace

// [[Rcpp::export(rng = false)]]
IntegerMatrix neighbor_overlap_counts(SEXP idx, SEXP ref_idx,
                                      const IntegerVector &k,
                                      double n_threads = 0) {
  return std::visit(
      [&](const auto &x, const auto &y) {
        return overlap_counts(x, y, k, n_threads);
      },
      quadra::neighbor_matrix(idx), quadra::neighbor_matrix(ref_idx));
}
