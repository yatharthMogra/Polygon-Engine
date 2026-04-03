#pragma once

#include "geometry.hpp"

#include <vector>

namespace pe {

/// Simple closed polygon: vertices in order (CCW recommended for exterior).
/// First vertex is not repeated at the end.
class Polygon {
 public:
  Polygon() = default;
  explicit Polygon(std::vector<Point> vertices) : verts_(std::move(vertices)) {}

  const std::vector<Point>& vertices() const { return verts_; }
  std::vector<Point>& vertices() { return verts_; }

  bool empty() const { return verts_.size() < 3; }
  std::size_t size() const { return verts_.size(); }

  Rectangle bounds() const { return boundingBox(verts_); }

 private:
  std::vector<Point> verts_;
};

}  // namespace pe
