#include "geometry.hpp"

namespace pe {

Rectangle boundingBox(const std::vector<Point>& pts) {
  if (pts.empty()) return {0, 0, 0, 0};
  double minx = pts[0].x, maxx = pts[0].x, miny = pts[0].y, maxy = pts[0].y;
  for (const auto& p : pts) {
    minx = std::min(minx, p.x);
    maxx = std::max(maxx, p.x);
    miny = std::min(miny, p.y);
    maxy = std::max(maxy, p.y);
  }
  return {minx, miny, maxx, maxy};
}

int windingNumber(const Point& p, const std::vector<Point>& ring) {
  int w = 0;
  const int n = static_cast<int>(ring.size());
  for (int i = 0; i < n; ++i) {
    const Point& a = ring[i];
    const Point& b = ring[(i + 1) % n];
    if (a.y <= p.y) {
      if (b.y > p.y && detail::orient2d_impl(a, b, p) > detail::kEps) ++w;
    } else {
      if (b.y <= p.y && detail::orient2d_impl(a, b, p) < -detail::kEps) --w;
    }
  }
  return w;
}

bool pointInPolygon(const Point& p, const std::vector<Point>& ring) {
  return windingNumber(p, ring) != 0;
}

std::optional<Point> segmentIntersectionOpen(const Point& a, const Point& b, const Point& c,
                                            const Point& d) {
  return detail::segmentIntersection(a, b, c, d);
}

std::optional<std::pair<Point, std::pair<double, double>>> segmentIntersectionClosed(
    const Point& a, const Point& b, const Point& c, const Point& d) {
  double t, u;
  auto pt = detail::segmentIntersectionClosed(a, b, c, d, &t, &u);
  if (!pt) return std::nullopt;
  return std::make_pair(*pt, std::make_pair(t, u));
}

}  // namespace pe
