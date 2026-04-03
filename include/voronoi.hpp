#pragma once

#include "geometry.hpp"

#include <vector>

namespace pe {

/// Finite segment or clipped ray between two points (both in plane).
struct VoronoiEdge {
  Point a;
  Point b;
};

/// Builds Voronoi diagram as the geometric dual of the Delaunay triangulation
/// (same combinatorial result as Fortune's algorithm for non-degenerate point sets).
class VoronoiDiagram {
 public:
  /// Sites must be distinct enough for stable triangulation; diagram clipped to `bbox`.
  void build(const std::vector<Point>& sites, const Rectangle& bbox);

  const std::vector<VoronoiEdge>& edges() const { return edges_; }

 private:
  std::vector<VoronoiEdge> edges_;
};

/// Public API matching plan naming; delegates to Delaunay-dual construction.
class FortuneAlgorithm {
 public:
  std::vector<VoronoiEdge> construct(const std::vector<Point>& sites, const Rectangle& clip_box);
};

}  // namespace pe
