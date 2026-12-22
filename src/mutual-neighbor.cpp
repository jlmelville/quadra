#include <cstddef>
#include <numeric>
#include <vector>

#include <Rcpp.h>

#include "native-validation.h"

// Graph preparation removes self-neighbors and checks for duplicates.
template <int RTYPE>
Rcpp::IntegerVector mutual_neighbor_counts(const Rcpp::Matrix<RTYPE> &idx,
                                           int k) {
  if (k == NA_INTEGER || k < 1 || k > idx.ncol()) {
    Rcpp::stop(
        "k must be positive and no larger than the number of columns in idx");
  }

  std::size_t work = 0;
  auto check_interrupt = [&]() {
    if (work++ % 65536 == 0) {
      Rcpp::checkUserInterrupt();
    }
  };

  // Validate the selected columns once and count incoming edges by target.
  const int n = idx.nrow();
  std::vector<std::size_t> offsets(static_cast<std::size_t>(n) + 1, 0);
  for (int col = 0; col < k; ++col) {
    for (int i = 0; i < n; ++i) {
      check_interrupt();
      const int j = quadra::checked_neighbor_index(idx(i, col), n) - 1;
      ++offsets[j];
    }
  }

  // Each offset starts at the end of its incoming list. Filling backwards
  // leaves the start of each list in offsets and the total in offsets[n].
  std::partial_sum(offsets.begin(), offsets.end(), offsets.begin());
  std::vector<int> incoming(offsets.back());
  for (int col = 0; col < k; ++col) {
    for (int i = 0; i < n; ++i) {
      check_interrupt();
      const int j = static_cast<int>(idx(i, col)) - 1;
      incoming[--offsets[j]] = i;
    }
  }

  // Mark the rows that chose i. The row number doubles as a marker so we
  // never have to clear the array between observations.
  Rcpp::IntegerVector counts(n);
  std::vector<int> marked(n, -1);
  for (int i = 0; i < n; ++i) {
    for (auto pos = offsets[i]; pos < offsets[i + 1]; ++pos) {
      check_interrupt();
      marked[incoming[pos]] = i;
    }
    int count = 0;
    for (int col = 0; col < k; ++col) {
      check_interrupt();
      const int j = static_cast<int>(idx(i, col)) - 1;
      count += marked[j] == i;
    }
    counts[i] = count;
  }
  return counts;
}

// [[Rcpp::export(rng = false)]]
Rcpp::IntegerVector mutual_neighbor_counts_cpp(SEXP idx, int k) {
  return std::visit(
      [k](const auto &matrix) { return mutual_neighbor_counts(matrix, k); },
      quadra::neighbor_matrix(idx));
}
