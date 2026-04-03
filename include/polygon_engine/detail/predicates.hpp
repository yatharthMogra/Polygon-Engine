#pragma once

#include <cmath>
#include <optional>

namespace pe::detail {

inline constexpr double kEps = 1e-12;
inline constexpr double kEpsSq = 1e-24;

struct Point2 {
  double x = 0;
  double y = 0;
};

inline bool approxEq(double a, double b, double eps = kEps) {
  return std::fabs(a - b) <= eps;
}

/// Signed area * 2 of triangle (a, b, c). CCW if positive.
inline double orient2d_impl(const Point2& a, const Point2& b, const Point2& c) {
  return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

inline bool leftOn(const Point2& a, const Point2& b, const Point2& p) {
  double o = orient2d_impl(a, b, p);
  return o >= -kEps;
}

inline bool left(const Point2& a, const Point2& b, const Point2& p) {
  return orient2d_impl(a, b, p) > kEps;
}

/// Intersection of open segments (a,b) and (c,d). Empty if parallel or no crossing.
inline std::optional<Point2> segmentIntersection(
    const Point2& a, const Point2& b, const Point2& c, const Point2& d) {
  double rx = b.x - a.x, ry = b.y - a.y;
  double sx = d.x - c.x, sy = d.y - c.y;
  double denom = rx * sy - ry * sx;
  if (std::fabs(denom) < kEps) return std::nullopt;
  double qpx = c.x - a.x, qpy = c.y - a.y;
  double t = (qpx * sy - qpy * sx) / denom;
  double u = (qpx * ry - qpy * rx) / denom;
  if (t <= kEps || t >= 1.0 - kEps || u <= kEps || u >= 1.0 - kEps)
    return std::nullopt;
  return Point2{a.x + t * rx, a.y + t * ry};
}

/// Intersection including endpoints (for boolean/WA), t,u in [0,1].
inline std::optional<Point2> segmentIntersectionClosed(
    const Point2& a, const Point2& b, const Point2& c, const Point2& d,
    double* out_t = nullptr, double* out_u = nullptr) {
  double rx = b.x - a.x, ry = b.y - a.y;
  double sx = d.x - c.x, sy = d.y - c.y;
  double denom = rx * sy - ry * sx;
  if (std::fabs(denom) < kEps) return std::nullopt;
  double qpx = c.x - a.x, qpy = c.y - a.y;
  double t = (qpx * sy - qpy * sx) / denom;
  double u = (qpx * ry - qpy * rx) / denom;
  if (t < -kEps || t > 1.0 + kEps || u < -kEps || u > 1.0 + kEps)
    return std::nullopt;
  if (out_t) *out_t = t;
  if (out_u) *out_u = u;
  return Point2{a.x + t * rx, a.y + t * ry};
}

}  // namespace pe::detail
