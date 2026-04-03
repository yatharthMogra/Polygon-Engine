#pragma once

#include "geometry.hpp"

#include <memory>
#include <vector>

namespace pe {

/// Axis-aligned quadtree for points in a bounding region.
class Quadtree {
 public:
  static constexpr int kDefaultMaxPoints = 4;

  explicit Quadtree(Rectangle bounds, int max_points_per_leaf = kDefaultMaxPoints);

  void clear();
  void insert(const Point& p);

  /// All points whose coordinates lie inside `range` (inclusive bounds).
  std::vector<Point> rangeQuery(const Rectangle& range) const;

  Rectangle bounds() const { return root_bounds_; }

 private:
  struct Node {
    Rectangle region;
    std::vector<Point> points;
    std::unique_ptr<Node> child[4];
    bool isLeaf() const {
      return !child[0] && !child[1] && !child[2] && !child[3];
    }
  };

  void subdivide(Node* n);
  void insertRecursive(Node* n, const Point& p);
  void rangeQueryRecursive(const Node* n, const Rectangle& range, std::vector<Point>* out) const;

  std::unique_ptr<Node> root_;
  Rectangle root_bounds_;
  int max_points_;
};

}  // namespace pe
