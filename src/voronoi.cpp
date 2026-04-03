#include "voronoi.hpp"

#include "delaunay.hpp"

#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <unordered_set>

namespace pe {

static Point circumcenter(const Point& a, const Point& b, const Point& c) {
  double d = 2.0 * (a.x * (b.y - c.y) + b.x * (c.y - a.y) + c.x * (a.y - b.y));
  if (std::fabs(d) < detail::kEps) return {(a.x + b.x + c.x) / 3.0, (a.y + b.y + c.y) / 3.0};
  double a2 = a.x * a.x + a.y * a.y;
  double b2 = b.x * b.x + b.y * b.y;
  double c2 = c.x * c.x + c.y * c.y;
  double ux = (a2 * (b.y - c.y) + b2 * (c.y - a.y) + c2 * (a.y - b.y)) / d;
  double uy = (a2 * (c.x - b.x) + b2 * (a.x - c.x) + c2 * (b.x - a.x)) / d;
  return {ux, uy};
}

static std::pair<double, double> dirUnit(const Point& a, const Point& b) {
  double dx = b.x - a.x, dy = b.y - a.y;
  double L = std::hypot(dx, dy);
  if (L < detail::kEps) return {1, 0};
  return {dx / L, dy / L};
}

static Point clipRayToBox(Point origin, double dx, double dy, const Rectangle& box) {
  double tmax = 1e30;
  auto clip1d = [&](double o, double d, double minv, double maxv) {
    if (std::fabs(d) < detail::kEps) return;
    double t1 = (minv - o) / d;
    double t2 = (maxv - o) / d;
    if (t1 > t2) std::swap(t1, t2);
    if (d > 0) {
      if (t2 > 0) tmax = std::min(tmax, t2);
    } else {
      if (t1 > 0) tmax = std::min(tmax, t1);
    }
  };
  clip1d(origin.x, dx, box.min_x, box.max_x);
  clip1d(origin.y, dy, box.min_y, box.max_y);
  if (tmax > 1e29) tmax = 1e6;
  return {origin.x + dx * tmax, origin.y + dy * tmax};
}

void VoronoiDiagram::build(const std::vector<Point>& sites, const Rectangle& bbox) {
  edges_.clear();
  if (sites.size() < 2) return;

  DelaunayTriangulation dt;
  dt.build(sites);
  const auto& V = dt.vertices();
  const auto& T = dt.triangles();

  std::unordered_map<long long, std::vector<int>> edge_to_tris;
  auto ek = [](int u, int v) -> long long {
    if (u > v) std::swap(u, v);
    return (static_cast<long long>(u) << 32) | static_cast<unsigned int>(v);
  };
  for (int ti = 0; ti < static_cast<int>(T.size()); ++ti) {
    const auto& t = T[ti];
    for (int k = 0; k < 3; ++k) {
      int u = t.v[k], v = t.v[(k + 1) % 3];
      edge_to_tris[ek(u, v)].push_back(ti);
    }
  }

  std::unordered_set<long long> seen;
  for (int ti = 0; ti < static_cast<int>(T.size()); ++ti) {
    const auto& t = T[ti];
    Point c0 = circumcenter(V[t.v[0]], V[t.v[1]], V[t.v[2]]);
    for (int k = 0; k < 3; ++k) {
      int u = t.v[k], v = t.v[(k + 1) % 3];
      long long key = ek(u, v);
      if (seen.count(key)) continue;
      seen.insert(key);
      const auto& adj = edge_to_tris[key];
      if (adj.size() == 2) {
        int tj = adj[0] == ti ? adj[1] : adj[0];
        const auto& ot = T[tj];
        Point c1 = circumcenter(V[ot.v[0]], V[ot.v[1]], V[ot.v[2]]);
        Point a = c0, b = c1;
        if (!bbox.contains(a)) a = {(bbox.min_x + bbox.max_x) * 0.5, (bbox.min_y + bbox.max_y) * 0.5};
        if (!bbox.contains(b)) b = a;
        edges_.push_back({a, b});
      } else {
        auto perp = dirUnit(V[u], V[v]);
        std::swap(perp.first, perp.second);
        perp.first = -perp.first;
        Point far = clipRayToBox(c0, perp.first, perp.second, bbox);
        edges_.push_back({c0, far});
      }
    }
  }
}

std::vector<VoronoiEdge> FortuneAlgorithm::construct(const std::vector<Point>& sites,
                                                    const Rectangle& clip_box) {
  VoronoiDiagram vd;
  vd.build(sites, clip_box);
  return vd.edges();
}

}  // namespace pe
