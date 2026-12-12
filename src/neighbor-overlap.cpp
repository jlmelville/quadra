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
  if (!Rf_isMatrix(idx) || (TYPEOF(idx) != INTSXP && TYPEOF(idx) != REALSXP)) {
    stop("idx must be an integer or double matrix");
  }
  if (TYPEOF(idx) == INTSXP) {
    return scan_neighbor_rows(IntegerMatrix(idx));
  }
  return scan_neighbor_rows(NumericMatrix(idx));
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

std::vector<std::size_t> copy_neighbor_indices(const NumericMatrix &idx,
                                               std::size_t n_cols) {
  const std::size_t n_obs = idx.nrow();
  std::vector<std::size_t> copied(quadra::checked_matrix_size<std::size_t>(
      n_obs, n_cols, "neighbor-index copy"));

  for (std::size_t col = 0; col < n_cols; ++col) {
    for (std::size_t row = 0; row < n_obs; ++row) {
      copied[quadra::detail::matrix_offset(row, col, n_obs)] =
          static_cast<std::size_t>(
              quadra::checked_neighbor_index(idx(row, col), idx.nrow()));
    }
  }
  return copied;
}

// [[Rcpp::export(rng = false)]]
IntegerMatrix neighbor_overlap_counts(const NumericMatrix &idx,
                                      const NumericMatrix &ref_idx,
                                      const IntegerVector &k,
                                      double n_threads = 0) {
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

  const auto idx_cpp = copy_neighbor_indices(idx, max_k);
  const auto ref_idx_cpp = copy_neighbor_indices(ref_idx, max_k);

  std::vector<int> counts(cells, 0);
  quadra::detail::compute_overlap_counts(idx_cpp, ref_idx_cpp, n_obs, queries,
                                         counts, thread_count);

  IntegerMatrix result(idx.nrow(), n_sizes);
  std::copy(counts.begin(), counts.end(), result.begin());
  return result;
}
