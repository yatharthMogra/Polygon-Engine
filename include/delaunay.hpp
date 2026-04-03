#pragma once

#include "geometry.hpp"

#include <array>
#include <vector>

namespace pe {

struct DelaunayTriangle {
  std::array<int, 3> v{};  // indices into vertex list
};

/// Incremental-style Delaunay via Bowyer–Watson (super-triangle, circumcircle removal).
class DelaunayTriangulation {
 public:
  /// Inserts all points (duplicates allowed; may create degenerate triangles near duplicates).
  void build(const std::vector<Point>& points);

  const std::vector<Point>& vertices() const { return verts_; }
  const std::vector<DelaunayTriangle>& triangles() const { return tris_; }

  /// True if p lies inside circumcircle of triangle (v0,v1,v2) in CCW order.
  static bool inCircumcircle(const Point& a, const Point& b, const Point& c, const Point& p);

 private:
  void addPoint(int pi);
  static bool ccw(const Point& a, const Point& b, const Point& c);

  std::vector<Point> verts_;
  std::vector<DelaunayTriangle> tris_;
};

}  // namespace pe
