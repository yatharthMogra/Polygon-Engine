#include "delaunay.hpp"

#include <algorithm>
#include <unordered_map>
#include <unordered_set>

namespace pe {

bool DelaunayTriangulation::ccw(const Point& a, const Point& b, const Point& c) {
  return orient2d(a, b, c) > detail::kEps;
}

bool DelaunayTriangulation::inCircumcircle(const Point& a, const Point& b, const Point& c,
                                          const Point& p) {
  double o = orient2d(a, b, c);
  if (std::fabs(o) < detail::kEps) return false;
  if (o < 0) return inCircumcircle(a, c, b, p);
  double ax = a.x - p.x, ay = a.y - p.y;
  double bx = b.x - p.x, by = b.y - p.y;
  double cx = c.x - p.x, cy = c.y - p.y;
  double a11 = ax * ax + ay * ay;
  double a21 = bx * bx + by * by;
  double a31 = cx * cx + cy * cy;
  double det = ax * (by * a31 - cy * a21) - ay * (bx * a31 - cx * a21) +
               a11 * (bx * cy - by * cx);
  return det > detail::kEps;
}

using Edge = std::pair<int, int>;

static Edge normEdge(int i, int j) {
  if (i > j) std::swap(i, j);
  return {i, j};
}

void DelaunayTriangulation::addPoint(int pi) {
  const Point& p = verts_[pi];
  std::vector<int> bad;
  for (int ti = 0; ti < static_cast<int>(tris_.size()); ++ti) {
    const auto& t = tris_[ti];
    const Point& a = verts_[t.v[0]];
    const Point& b = verts_[t.v[1]];
    const Point& c = verts_[t.v[2]];
    if (inCircumcircle(a, b, c, p)) bad.push_back(ti);
  }
  if (bad.empty()) return;

  std::unordered_set<long long> boundary;
  auto ekey = [](Edge e) -> long long {
    return (static_cast<long long>(e.first) << 32) | static_cast<unsigned int>(e.second);
  };
  for (int ti : bad) {
    const auto& t = tris_[ti];
    for (int k = 0; k < 3; ++k) {
      Edge e = normEdge(t.v[k], t.v[(k + 1) % 3]);
      long long k0 = ekey(e);
      auto it = boundary.find(k0);
      if (it != boundary.end())
        boundary.erase(it);
      else
        boundary.insert(k0);
    }
  }

  std::vector<DelaunayTriangle> kept;
  std::unordered_set<int> badset(bad.begin(), bad.end());
  for (int i = 0; i < static_cast<int>(tris_.size()); ++i)
    if (!badset.count(i)) kept.push_back(tris_[i]);
  tris_.swap(kept);

  for (long long key : boundary) {
    int v0 = static_cast<int>(key >> 32);
    int v1 = static_cast<int>(key & 0xffffffffu);
    tris_.push_back(DelaunayTriangle{{{v0, v1, pi}}});
  }
}

void DelaunayTriangulation::build(const std::vector<Point>& points) {
  verts_ = points;
  tris_.clear();
  if (verts_.size() < 3) return;

  Rectangle bb = boundingBox(verts_);
  double dx = bb.max_x - bb.min_x;
  double dy = bb.max_y - bb.min_y;
  double d = std::max(dx, dy) * 2.0 + 1.0;
  double mx = (bb.min_x + bb.max_x) * 0.5;
  double my = (bb.min_y + bb.max_y) * 0.5;
  int s0 = static_cast<int>(verts_.size());
  int s1 = s0 + 1;
  int s2 = s0 + 2;
  verts_.push_back({mx - 2 * d, my - d});
  verts_.push_back({mx + 2 * d, my - d});
  verts_.push_back({mx, my + 2 * d});

  tris_.push_back(DelaunayTriangle{{{s0, s1, s2}}});

  std::vector<int> order(verts_.size() - 3);
  for (std::size_t i = 0; i < order.size(); ++i) order[i] = static_cast<int>(i);
  std::sort(order.begin(), order.end(), [&](int i, int j) {
    if (verts_[i].x != verts_[j].x) return verts_[i].x < verts_[j].x;
    return verts_[i].y < verts_[j].y;
  });

  for (int pi : order) addPoint(pi);

  std::vector<DelaunayTriangle> fin;
  for (const auto& t : tris_) {
    bool touches = false;
    for (int k = 0; k < 3; ++k)
      if (t.v[k] >= s0) touches = true;
    if (!touches) fin.push_back(t);
  }
  tris_ = std::move(fin);
  verts_.resize(s0);
}

}  // namespace pe
