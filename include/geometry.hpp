#pragma once

#include "polygon_engine/detail/predicates.hpp"

#include <algorithm>
#include <cmath>
#include <optional>
#include <utility>
#include <vector>

namespace pe {

using Point = detail::Point2;

struct Vector2 {
  double x = 0;
  double y = 0;
};

inline Vector2 operator-(const Point& a, const Point& b) {
  return {a.x - b.x, a.y - b.y};
}

inline Point operator+(const Point& p, const Vector2& v) {
  return {p.x + v.x, p.y + v.y};
}

inline double dot(const Vector2& u, const Vector2& v) {
  return u.x * v.x + u.y * v.y;
}

inline double cross(const Vector2& u, const Vector2& v) {
  return u.x * v.y - u.y * v.x;
}

/// Signed doubled area of triangle ABC; CCW if positive.
inline double orient2d(const Point& a, const Point& b, const Point& c) {
  return detail::orient2d_impl(a, b, c);
}

struct Rectangle {
  double min_x = 0, min_y = 0, max_x = 0, max_y = 0;

  bool contains(const Point& p) const {
    return p.x >= min_x - detail::kEps && p.x <= max_x + detail::kEps &&
           p.y >= min_y - detail::kEps && p.y <= max_y + detail::kEps;
  }

  bool intersects(const Rectangle& o) const {
    return !(max_x < o.min_x || o.max_x < min_x || max_y < o.min_y || o.max_y < min_y);
  }
};

Rectangle boundingBox(const std::vector<Point>& pts);

/// Winding number: counts how many times polygon winds around p (integer for exact math).
int windingNumber(const Point& p, const std::vector<Point>& ring);

/// True if p is strictly inside simple polygon (odd-even via winding).
bool pointInPolygon(const Point& p, const std::vector<Point>& ring);

std::optional<Point> segmentIntersectionOpen(const Point& a, const Point& b, const Point& c,
                                            const Point& d);

/// Closed-segment intersection; parameters t on AB, u on CD in [0,1] when returned.
std::optional<std::pair<Point, std::pair<double, double>>> segmentIntersectionClosed(
    const Point& a, const Point& b, const Point& c, const Point& d);

}  // namespace pe
