#ifndef QUADRA_RANK_TREE_H
#define QUADRA_RANK_TREE_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace quadra {

// Partition the points by the first selected neighbor they precede. A prefix
// sum of these bins gives every requested rank in a single tree traversal.
class RankTree {
  struct Point {
    double x, y;
    int row;
  };

  struct Cell {
    int begin, end;
    double xmin, xmax, ymin, ymax;
    int left = -1, right = -1;
  };

  struct Target {
    double distance;
    int row, position;

    bool operator<(const Target &other) const {
      return distance < other.distance ||
             (distance == other.distance && row < other.row);
    }
  };

  std::vector<Point> points;
  std::vector<Cell> cells;

  // Compare rounded Euclidean distances, including at the box boundaries.
  // Distinct sums of squares can round to the same distance.
  static double distance(double dx, double dy) {
    double sum = dx * dx;
    sum += dy * dy;
    return std::sqrt(sum);
  }

  int build(int begin, int end) {
    const int id = static_cast<int>(cells.size());
    const Point &p = points[begin];
    Cell cell{begin, end, p.x, p.x, p.y, p.y};
    for (int i = begin + 1; i < end; ++i) {
      cell.xmin = std::min(cell.xmin, points[i].x);
      cell.xmax = std::max(cell.xmax, points[i].x);
      cell.ymin = std::min(cell.ymin, points[i].y);
      cell.ymax = std::max(cell.ymax, points[i].y);
    }
    cells.push_back(cell);
    if (end - begin > 24) {
      const int mid = begin + (end - begin) / 2;
      const bool split_x = cell.xmax - cell.xmin >= cell.ymax - cell.ymin;
      std::nth_element(points.begin() + begin, points.begin() + mid,
                       points.begin() + end,
                       [split_x](const Point &a, const Point &b) {
                         return split_x ? a.x < b.x : a.y < b.y;
                       });
      const int left = build(begin, mid);
      const int right = build(mid, end);
      cells[id].left = left;
      cells[id].right = right;
    }
    return id;
  }

  using Iterator = std::vector<Target>::const_iterator;

  void visit(int id, const Point &query, Iterator first, Iterator last,
             Iterator origin, int *bins) const {
    const Cell &cell = cells[id];
    const double near_dist =
        distance(query.x - std::clamp(query.x, cell.xmin, cell.xmax),
                 query.y - std::clamp(query.y, cell.ymin, cell.ymax));
    const double far_dist =
        distance(std::max(query.x - cell.xmin, cell.xmax - query.x),
                 std::max(query.y - cell.ymin, cell.ymax - query.y));

    // Strict inequalities leave exact ties to the observation-order rule.
    while (first != last && first->distance < near_dist)
      ++first;
    while (first != last && (last - 1)->distance > far_dist)
      --last;
    if (first == last) {
      bins[first - origin] += cell.end - cell.begin;
    } else if (cell.left >= 0) {
      visit(cell.left, query, first, last, origin, bins);
      visit(cell.right, query, first, last, origin, bins);
    } else {
      for (int i = cell.begin; i < cell.end; ++i) {
        const auto &p = points[i];
        const Target key{distance(query.x - p.x, query.y - p.y), p.row, 0};
        ++bins[std::upper_bound(first, last, key) - origin];
      }
    }
  }

public:
  // An empty tree signals a scan. If even the diagonal could overflow, the
  // scan checks actual distances, including those a tree might prune.
  RankTree(const double *data, int n, bool use_tree) {
    if (!use_tree)
      return;
    points.reserve(n);
    for (int i = 0; i < n; ++i) {
      const double x = data[i], y = data[static_cast<std::size_t>(n) + i];
      if (!std::isfinite(x) || !std::isfinite(y)) {
        throw std::runtime_error("Nonfinite computed Euclidean distance");
      }
      points.push_back({x, y, i});
    }
    build(0, n);
    const auto &box = cells.front();
    if (!std::isfinite(distance(box.xmax - box.xmin, box.ymax - box.ymin))) {
      cells.clear();
    }
  }

  bool empty() const { return cells.empty(); }

  void ranks(const double *x, const double *y, int row, const int *neighbors,
             std::size_t stride, std::vector<int> &result) const {
    const Point query{x[row], y[row], row};
    std::vector<Target> targets;
    targets.reserve(result.size());
    for (std::size_t j = 0; j < result.size(); ++j) {
      const int ref = neighbors[j * stride] - 1;
      targets.push_back({distance(query.x - x[ref], query.y - y[ref]), ref,
                         static_cast<int>(j)});
    }
    std::sort(targets.begin(), targets.end());
    std::vector<int> bins(targets.size() + 1);
    visit(0, query, targets.begin(), targets.end(), targets.begin(),
          bins.data());

    // The tree includes the anchor. Remove its contribution even when
    // other observations at zero distance precede it.
    const Target self{0, row, 0};
    int preceding = 0;
    for (std::size_t j = 0; j < targets.size(); ++j) {
      preceding += bins[j];
      result[targets[j].position] = preceding + 1 - (self < targets[j]);
    }
  }
};

} // namespace quadra

#endif // QUADRA_RANK_TREE_H
