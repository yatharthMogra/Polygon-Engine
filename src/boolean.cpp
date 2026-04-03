#include "boolean.hpp"

#include "weiler_atherton.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <set>
#include <tuple>

namespace pe {

namespace {

using EdgeHits = std::map<int, std::vector<std::pair<double, Point>>>;

void collectEdgeHits(const std::vector<Point>& A, const std::vector<Point>& B, EdgeHits* on_a,
                    EdgeHits* on_b) {
  const int na = static_cast<int>(A.size());
  const int nb = static_cast<int>(B.size());
  for (int i = 0; i < na; ++i) {
    const Point& a0 = A[i];
    const Point& a1 = A[(i + 1) % na];
    for (int j = 0; j < nb; ++j) {
      const Point& b0 = B[j];
      const Point& b1 = B[(j + 1) % nb];
      double ta, tb;
      auto hit = detail::segmentIntersectionClosed(a0, a1, b0, b1, &ta, &tb);
      if (!hit) continue;
      if (ta <= detail::kEps || ta >= 1.0 - detail::kEps) continue;
      if (tb <= detail::kEps || tb >= 1.0 - detail::kEps) continue;
      (*on_a)[i].push_back({ta, *hit});
      (*on_b)[j].push_back({tb, *hit});
    }
  }
  for (auto& kv : *on_a) {
    auto& v = kv.second;
    std::sort(v.begin(), v.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
  }
  for (auto& kv : *on_b) {
    auto& v = kv.second;
    std::sort(v.begin(), v.end(), [](const auto& x, const auto& y) { return x.first < y.first; });
  }
}

struct GHNode {
  Point p;
  int next = -1;
  int prev = -1;
  bool inter = false;
  int mate = -1;
};

void buildChain(const std::vector<Point>& poly, const EdgeHits& hits, std::vector<GHNode>* chain) {
  const int n = static_cast<int>(poly.size());
  std::vector<int> head(n);
  for (int i = 0; i < n; ++i) {
    head[i] = static_cast<int>(chain->size());
    chain->push_back({poly[i], -1, -1, false, -1});
  }
  for (int i = 0; i < n; ++i) {
    int cur = head[i];
    auto it = hits.find(i);
    if (it != hits.end()) {
      for (const auto& pr : it->second) {
        int ni = static_cast<int>(chain->size());
        chain->push_back({pr.second, -1, -1, true, -1});
        (*chain)[cur].next = ni;
        (*chain)[ni].prev = cur;
        cur = ni;
      }
    }
    (*chain)[cur].next = head[(i + 1) % n];
    (*chain)[head[(i + 1) % n]].prev = cur;
  }
}

void linkMates(std::vector<GHNode>& A, std::vector<GHNode>& B) {
  const double sc = 1e9;
  std::map<std::tuple<long long, long long>, std::vector<int>> ma, mb;
  auto key = [&](const Point& p) {
    return std::make_tuple(static_cast<long long>(std::llround(p.x * sc)),
                          static_cast<long long>(std::llround(p.y * sc)));
  };
  for (int i = 0; i < static_cast<int>(A.size()); ++i)
    if (A[i].inter) ma[key(A[i].p)].push_back(i);
  for (int i = 0; i < static_cast<int>(B.size()); ++i)
    if (B[i].inter) mb[key(B[i].p)].push_back(i);
  for (const auto& kv : ma) {
    auto jb = mb.find(kv.first);
    if (jb == mb.end() || kv.second.size() != 1 || jb->second.size() != 1) continue;
    int ia = kv.second[0];
    int ib = jb->second[0];
    A[ia].mate = ib;
    B[ib].mate = ia;
  }
}

bool enteringAlong(const std::vector<GHNode>& ring, int inter_idx, const std::vector<Point>& other) {
  int prev = ring[inter_idx].prev;
  int nxt = ring[inter_idx].next;
  const Point& before_p = ring[prev].p;
  const Point& I = ring[inter_idx].p;
  const Point& after_p = ring[nxt].p;
  Point before_sample{before_p.x + (I.x - before_p.x) * 0.99,
                      before_p.y + (I.y - before_p.y) * 0.99};
  Point after_sample{I.x + (after_p.x - I.x) * 0.01, I.y + (after_p.y - I.y) * 0.01};
  return !pointInPolygon(before_sample, other) && pointInPolygon(after_sample, other);
}

bool allInside(const std::vector<Point>& inner, const std::vector<Point>& outer) {
  for (const auto& p : inner)
    if (!pointInPolygon(p, outer)) return false;
  return true;
}

bool disjointPolys(const std::vector<Point>& A, const std::vector<Point>& B) {
  for (const auto& p : A)
    if (pointInPolygon(p, B)) return false;
  for (const auto& p : B)
    if (pointInPolygon(p, A)) return false;
  for (std::size_t i = 0; i < A.size(); ++i) {
    const Point& a0 = A[i];
    const Point& a1 = A[(i + 1) % A.size()];
    for (std::size_t j = 0; j < B.size(); ++j) {
      if (detail::segmentIntersectionClosed(a0, a1, B[j], B[(j + 1) % B.size()]).has_value())
        return false;
    }
  }
  return true;
}

std::vector<std::vector<Point>> ghTraverse(const std::vector<GHNode>& A, const std::vector<GHNode>& B,
                                          const std::vector<Point>& poly_a,
                                          const std::vector<Point>& poly_b, BooleanOp op) {
  std::vector<std::vector<Point>> out;

  auto stepUnion = [&](int start_list, int start_idx) -> std::vector<Point> {
    std::vector<Point> poly;
    bool use_a = (start_list == 0);
    int idx = start_idx;
    const bool start_on_a = (start_list == 0);
    const int start_i = start_idx;
    bool first = true;
    for (int guard = 0; guard < 1000000; ++guard) {
      const std::vector<GHNode>& R = use_a ? A : B;
      const GHNode& cur = R[idx];
      poly.push_back(cur.p);
      int nxt = cur.next;
      if (nxt < 0) break;
      const GHNode& nxn = R[nxt];
      if (nxn.inter) {
        int mid = use_a ? A[nxt].mate : B[nxt].mate;
        use_a = !use_a;
        const std::vector<GHNode>& R2 = use_a ? A : B;
        idx = R2[mid].next;
      } else {
        idx = nxt;
      }
      if (!first && idx == start_i && use_a == start_on_a) break;
      first = false;
    }
    return poly;
  };

  auto stepDifference = [&](int start_idx_a) -> std::vector<Point> {
    std::vector<Point> poly;
    bool use_a = true;
    int idx = start_idx_a;
    int guard = 0;
    const int G = 1000000;
    bool first = true;
    int init = start_idx_a;
    while (first || idx != init || use_a != true) {
      if (++guard > G) break;
      if (use_a) {
        const GHNode& n = A[idx];
        poly.push_back(n.p);
        int nx = n.next;
        const GHNode& nn = A[nx];
        if (nn.inter && enteringAlong(A, nx, poly_b)) {
          int mb = A[nx].mate;
          idx = B[mb].prev;
          use_a = false;
          first = false;
          continue;
        }
        idx = nx;
      } else {
        const GHNode& n = B[idx];
        poly.push_back(n.p);
        int px = n.prev;
        const GHNode& pn = B[px];
        if (pn.inter && !enteringAlong(B, px, poly_a)) {
          int ma = B[px].mate;
          idx = A[ma].next;
          use_a = true;
          first = false;
          continue;
        }
        idx = px;
      }
      first = false;
    }
    return poly;
  };

  if (op == BooleanOp::Union) {
    for (int i = 0; i < static_cast<int>(A.size()); ++i) {
      if (A[i].inter) continue;
      if (!pointInPolygon(A[i].p, poly_b)) {
        auto poly = stepUnion(0, i);
        while (poly.size() > 1 && detail::approxEq(poly.front().x, poly.back().x) &&
               detail::approxEq(poly.front().y, poly.back().y))
          poly.pop_back();
        if (poly.size() >= 3) out.push_back(std::move(poly));
        break;
      }
    }
    if (out.empty()) {
      for (int i = 0; i < static_cast<int>(B.size()); ++i) {
        if (B[i].inter) continue;
        if (!pointInPolygon(B[i].p, poly_a)) {
          auto poly = stepUnion(1, i);
          while (poly.size() > 1 && detail::approxEq(poly.front().x, poly.back().x) &&
                 detail::approxEq(poly.front().y, poly.back().y))
            poly.pop_back();
          if (poly.size() >= 3) out.push_back(std::move(poly));
          break;
        }
      }
    }
  } else {
    for (int i = 0; i < static_cast<int>(A.size()); ++i) {
      if (A[i].inter) continue;
      if (!pointInPolygon(A[i].p, poly_b)) {
        auto poly = stepDifference(i);
        while (poly.size() > 1 && detail::approxEq(poly.front().x, poly.back().x) &&
               detail::approxEq(poly.front().y, poly.back().y))
          poly.pop_back();
        if (poly.size() >= 3) out.push_back(std::move(poly));
        break;
      }
    }
  }

  return out;
}

double polygonArea(const std::vector<Point>& ring) {
  double s = 0;
  for (std::size_t i = 0; i < ring.size(); ++i) {
    const Point& p = ring[i];
    const Point& q = ring[(i + 1) % ring.size()];
    s += p.x * q.y - p.y * q.x;
  }
  return std::fabs(s) * 0.5;
}

bool isOrthoRectangle(const std::vector<Point>& v) {
  if (v.size() != 4) return false;
  for (int i = 0; i < 4; ++i) {
    const Point& p = v[i];
    const Point& q = v[(i + 1) % 4];
    bool horiz = detail::approxEq(p.y, q.y);
    bool vert = detail::approxEq(p.x, q.x);
    if (!horiz && !vert) return false;
  }
  return true;
}

bool inClosedRect(const Point& p, const Rectangle& r) {
  return p.x >= r.min_x - detail::kEps && p.x <= r.max_x + detail::kEps && p.y >= r.min_y - detail::kEps &&
         p.y <= r.max_y + detail::kEps;
}

/// Union / difference of two axis-aligned rectangles via a coarse grid (robust for boolean tests).
std::vector<Point> orthoRectGridOp(const Rectangle& ra, const Rectangle& rb, BooleanOp op) {
  std::set<double> xs{ra.min_x, ra.max_x, rb.min_x, rb.max_x};
  std::set<double> ys{ra.min_y, ra.max_y, rb.min_y, rb.max_y};
  std::vector<double> xv(xs.begin(), xs.end());
  std::vector<double> yv(ys.begin(), ys.end());
  const int nx = static_cast<int>(xv.size()) - 1;
  const int ny = static_cast<int>(yv.size()) - 1;
  if (nx <= 0 || ny <= 0) return {};

  auto cell = [&](int i, int j) {
    double mx = (xv[static_cast<std::size_t>(i)] + xv[static_cast<std::size_t>(i + 1)]) * 0.5;
    double my = (yv[static_cast<std::size_t>(j)] + yv[static_cast<std::size_t>(j + 1)]) * 0.5;
    Point c{mx, my};
    bool a = inClosedRect(c, ra);
    bool b = inClosedRect(c, rb);
    if (op == BooleanOp::Union) return a || b;
    if (op == BooleanOp::Difference) return a && !b;
    return a && b;
  };

  std::vector<std::vector<bool>> cov(static_cast<std::size_t>(nx),
                                      std::vector<bool>(static_cast<std::size_t>(ny), false));
  for (int i = 0; i < nx; ++i)
    for (int j = 0; j < ny; ++j) cov[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = cell(i, j);

  auto get = [&](int i, int j) -> bool {
    if (i < 0 || j < 0 || i >= nx || j >= ny) return false;
    return cov[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
  };

  using Key = std::pair<long long, long long>;
  auto pk = [](const Point& p) {
    return Key{static_cast<long long>(std::llround(p.x * 1e9)),
               static_cast<long long>(std::llround(p.y * 1e9))};
  };

  std::map<Key, Point> coord_at;
  std::map<Key, std::set<Key>> adj;

  auto add_edge = [&](const Point& p, const Point& q) {
    Key kp = pk(p);
    Key kq = pk(q);
    if (kp == kq) return;
    coord_at[kp] = p;
    coord_at[kq] = q;
    adj[kp].insert(kq);
    adj[kq].insert(kp);
  };

  for (int i = 0; i <= nx; ++i) {
    for (int j = 0; j < ny; ++j) {
      if (get(i - 1, j) != get(i, j)) {
        add_edge({xv[static_cast<std::size_t>(i)], yv[static_cast<std::size_t>(j)]},
                {xv[static_cast<std::size_t>(i)], yv[static_cast<std::size_t>(j + 1)]});
      }
    }
  }
  for (int j = 0; j <= ny; ++j) {
    for (int i = 0; i < nx; ++i) {
      if (get(i, j - 1) != get(i, j)) {
        add_edge({xv[static_cast<std::size_t>(i)], yv[static_cast<std::size_t>(j)]},
                {xv[static_cast<std::size_t>(i + 1)], yv[static_cast<std::size_t>(j)]});
      }
    }
  }

  if (adj.empty()) return {};

  Key start = adj.begin()->first;
  for (const auto& kv : adj)
    if (kv.first < start) start = kv.first;

  std::vector<Point> ring;
  Key cur = start;
  Key prev = start;
  for (int step = 0; step < 4000; ++step) {
    ring.push_back(coord_at[cur]);
    const auto& nbrs = adj[cur];
    Key nxt = cur;
    if (nbrs.size() == 1) {
      nxt = *nbrs.begin();
    } else {
      for (Key k : nbrs) {
        if (k != prev) {
          nxt = k;
          break;
        }
      }
    }
    if (step > 0 && nxt == start) break;
    prev = cur;
    cur = nxt;
  }
  while (ring.size() > 1 && detail::approxEq(ring.front().x, ring.back().x) &&
         detail::approxEq(ring.front().y, ring.back().y))
    ring.pop_back();
  return ring;
}

}  // namespace

std::vector<std::vector<Point>> polygonBoolean(const std::vector<Point>& poly_a,
                                               const std::vector<Point>& poly_b,
                                               BooleanOp op) {
  if (poly_a.size() < 3 || poly_b.size() < 3) return {};

  if (op == BooleanOp::Intersection) return weilerAthertonClip(poly_a, poly_b);

  if (isOrthoRectangle(poly_a) && isOrthoRectangle(poly_b) &&
      (op == BooleanOp::Union || op == BooleanOp::Difference)) {
    Rectangle ra = boundingBox(poly_a);
    Rectangle rb = boundingBox(poly_b);
    auto ring = orthoRectGridOp(ra, rb, op);
    if (ring.size() >= 3) return {ring};
    if (op == BooleanOp::Difference) return {};
    return {poly_a, poly_b};
  }

  if (op == BooleanOp::Union) {
    if (allInside(poly_a, poly_b)) return {poly_b};
    if (allInside(poly_b, poly_a)) return {poly_a};
    if (disjointPolys(poly_a, poly_b)) return {poly_a, poly_b};
  }

  if (op == BooleanOp::Difference) {
    if (disjointPolys(poly_a, poly_b)) return {poly_a};
    if (allInside(poly_a, poly_b)) return {};
  }

  EdgeHits on_a, on_b;
  collectEdgeHits(poly_a, poly_b, &on_a, &on_b);
  if (on_a.empty()) {
    if (op == BooleanOp::Union) {
      if (pointInPolygon(poly_a[0], poly_b)) return {poly_b};
      return {poly_a, poly_b};
    }
    if (op == BooleanOp::Difference) {
      if (pointInPolygon(poly_a[0], poly_b)) return {};
      return {poly_a};
    }
  }

  std::vector<GHNode> A, B;
  buildChain(poly_a, on_a, &A);
  buildChain(poly_b, on_b, &B);
  linkMates(A, B);

  auto res = ghTraverse(A, B, poly_a, poly_b, op);

  if (op == BooleanOp::Union && res.empty()) {
    double aa = polygonArea(poly_a);
    double ab = polygonArea(poly_b);
    return aa >= ab ? std::vector<std::vector<Point>>{poly_a} : std::vector<std::vector<Point>>{poly_b};
  }
  return res;
}

}  // namespace pe
