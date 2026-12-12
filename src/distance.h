// BSD 2-Clause License
//
// Copyright 2022 James Melville
//
// Redistribution and use in source and binary forms, with or without
// modification, are permitted provided that the following conditions are met:
//
// 1. Redistributions of source code must retain the above copyright notice,
//    this list of conditions and the following disclaimer.
//
// 2. Redistributions in binary form must reproduce the above copyright notice,
//    this list of conditions and the following disclaimer in the documentation
//    and/or other materials provided with the distribution.
//
// THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
// AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
// IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
// ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
// LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
// CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
// SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
// INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
// CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
// ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
// POSSIBILITY OF SUCH DAMAGE.

#ifndef QUADRA_DISTANCE_H
#define QUADRA_DISTANCE_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>

#include <Rcpp.h>

#include "tdoann/distance.h"

using It = const double *;

inline void check_distance_finite(double distance) {
  if (!std::isfinite(distance)) {
    // Called by workers too: propagate through pforr without calling the R API.
    throw std::runtime_error(
        "numerical failure: computed a nonfinite distance");
  }
}

inline std::function<double(It, It, It)>
create_dfun(const std::string &metric) {
  if (metric == "euclidean") {
    return tdoann::euclidean<double, It>;
  } else if (metric == "sqeuclidean") {
    return tdoann::squared_euclidean<double, It>;
  } else if (metric == "cosine") {
    return tdoann::cosine<double, It>;
  } else if (metric == "hamming") {
    return tdoann::hamming<double, It>;
  } else if (metric == "manhattan") {
    return tdoann::manhattan<double, It>;
  } else if (metric == "correlation") {
    return tdoann::correlation<double, It>;
  } else {
    throw std::invalid_argument("Unknown distance metric: " + metric);
  }
}

// Construct on the R thread. Workers read the matrix storage while its Rcpp
// owner is alive, and all workers join before the exported call returns.
class DistanceSpace {
public:
  DistanceSpace(const Rcpp::NumericMatrix &coordinates,
                const std::string &metric)
      : data_(coordinates.begin()), n_features_(coordinates.nrow()),
        distance_(create_dfun(metric)),
        angular_(metric == "cosine" || metric == "correlation") {}

  double between(std::size_t lhs, std::size_t rhs) const {
    const auto first = data_ + lhs * n_features_;
    const auto second = data_ + rhs * n_features_;
    const double value = distance_(first, first + n_features_, second);
    check_distance_finite(value);
    if (!angular_) {
      return value;
    }
    // rnndescent 0.3.0 can leave a positive residual even for duplicates.
    // Verify equality before zeroing a small positive distance.
    if (value > 0 && value <= 4 * std::numeric_limits<double>::epsilon() &&
        std::equal(first, first + n_features_, second)) {
      return 0;
    }
    return std::clamp(value, 0.0, 2.0);
  }

private:
  const double *data_;
  std::size_t n_features_;
  std::function<double(It, It, It)> distance_;
  bool angular_;
};

#endif // QUADRA_DISTANCE_H
