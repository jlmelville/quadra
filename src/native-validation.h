#ifndef QUADRA_NATIVE_VALIDATION_H
#define QUADRA_NATIVE_VALIDATION_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <variant>
#include <vector>

#include <Rcpp.h>

namespace quadra {

// Keep integer and double graphs in their original storage. The caller must
// check index values before narrowing or using them as offsets.
inline std::variant<Rcpp::IntegerMatrix, Rcpp::NumericMatrix>
neighbor_matrix(SEXP idx) {
  if (!Rf_isMatrix(idx) || (TYPEOF(idx) != INTSXP && TYPEOF(idx) != REALSXP)) {
    Rcpp::stop("idx must be an integer or double matrix");
  }
  if (TYPEOF(idx) == INTSXP) {
    return Rcpp::IntegerMatrix(idx);
  }
  return Rcpp::NumericMatrix(idx);
}

// Public argument contracts belong in R. These guards protect independently
// callable registered routines before narrowing, allocation, or thread setup.
inline int checked_neighbor_index(double value, int n_obs) {
  if (!std::isfinite(value) || value < 1 || value > n_obs ||
      value != std::floor(value)) {
    Rcpp::stop("neighbor indices must be integers between 1 and the row count");
  }
  return static_cast<int>(value);
}

inline std::size_t checked_thread_count(double n_threads) {
  if (!std::isfinite(n_threads) || n_threads < 0 ||
      n_threads != std::floor(n_threads)) {
    Rcpp::stop(
        "n_threads must be one finite, whole, nonnegative value within the "
        "supported integer range");
  }
  if (n_threads > static_cast<double>((std::numeric_limits<int>::max)())) {
    Rcpp::stop("n_threads exceeds the supported integer range");
  }
  return static_cast<std::size_t>(n_threads);
}

inline int checked_nonnegative_count(double value, const char *name) {
  if (!std::isfinite(value) || value < 0 || value != std::floor(value)) {
    Rcpp::stop("%s must be finite, whole, and nonnegative", name);
  }
  if (value > static_cast<double>((std::numeric_limits<int>::max)())) {
    Rcpp::stop("%s exceeds the supported integer range", name);
  }
  return static_cast<int>(value);
}

inline int checked_matrix_extent(R_xlen_t length, const char *name) {
  if (length > (std::numeric_limits<int>::max)()) {
    Rcpp::stop("length of %s exceeds the R matrix dimension limit", name);
  }
  return static_cast<int>(length);
}

// Check the product once before allocating or computing offsets into a matrix.
template <typename T>
std::size_t checked_matrix_size(std::size_t rows, std::size_t cols,
                                const char *name) {
  const auto limit = std::min(static_cast<std::size_t>(R_XLEN_T_MAX),
                              std::vector<T>().max_size());
  if (rows != 0 && cols > limit / rows) {
    Rcpp::stop("%s exceeds the supported matrix size", name);
  }
  return rows * cols;
}

} // namespace quadra

#endif // QUADRA_NATIVE_VALIDATION_H
