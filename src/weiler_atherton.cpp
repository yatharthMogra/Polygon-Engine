#include "weiler_atherton.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <tuple>

namespace pe {

namespace {

bool samePoint(const Point& a, const Point& b) {
  return detail::approxEq(a.x, b.x) && detail::approxEq(a.y, b.y);
}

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

struct Node {
  Point p;
  int next = -1;
  bool inter = false;
  int mate = -1;
  bool enter = false;
  bool visited = false;
};

void buildChain(const std::vector<Point>& poly, const EdgeHits& hits, std::vector<Node>* chain) {
  const int n = static_cast<int>(poly.size());
  std::vector<int> head(n);
  for (int i = 0; i < n; ++i) {
    head[i] = static_cast<int>(chain->size());
    chain->push_back({poly[i], -1, false, -1, false, false});
  }
  for (int i = 0; i < n; ++i) {
    int cur = head[i];
    auto it = hits.find(i);
    if (it != hits.end()) {
      for (const auto& pr : it->second) {
        int ni = static_cast<int>(chain->size());
        chain->push_back({pr.second, -1, true, -1, false, false});
        (*chain)[cur].next = ni;
        cur = ni;
      }
    }
    (*chain)[cur].next = head[(i + 1) % n];
  }
}

void linkByPoint(std::vector<Node>& A, std::vector<Node>& B) {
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
    if (jb == mb.end() || jb->second.size() != 1 || kv.second.size() != 1) continue;
    int ia = kv.second[0];
    int ib = jb->second[0];
    A[ia].mate = ib;
    B[ib].mate = ia;
  }
}

void classifySubject(std::vector<Node>& S, const std::vector<Point>& clip) {
  for (int i = 0; i < static_cast<int>(S.size()); ++i) {
    if (!S[i].inter) continue;
    int prev = -1;
    for (int j = 0; j < static_cast<int>(S.size()); ++j) {
      if (S[j].next == i) {
        prev = j;
        break;
      }
    }
    if (prev < 0) continue;
    int nxt = S[i].next;
    const Point& before_p = S[prev].p;
    const Point& I = S[i].p;
    const Point& after_p = S[nxt].p;
    Point before_sample{before_p.x + (I.x - before_p.x) * 0.99,
                        before_p.y + (I.y - before_p.y) * 0.99};
    Point after_sample{I.x + (after_p.x - I.x) * 0.01, I.y + (after_p.y - I.y) * 0.01};
    S[i].enter = !pointInPolygon(before_sample, clip) && pointInPolygon(after_sample, clip);
  }
}

void resetVisited(std::vector<Node>& A, std::vector<Node>& B) {
  for (auto& n : A) n.visited = false;
  for (auto& n : B) n.visited = false;
}

}  // namespace

std::vector<std::vector<Point>> weilerAthertonClip(const std::vector<Point>& subject,
                                                  const std::vector<Point>& clip) {
  std::vector<std::vector<Point>> out;
  if (subject.size() < 3 || clip.size() < 3) return out;

  EdgeHits on_s, on_c;
  collectEdgeHits(subject, clip, &on_s, &on_c);

  if (on_s.empty()) {
    if (pointInPolygon(subject[0], clip)) out.push_back(subject);
    return out;
  }

  std::vector<Node> S, C;
  buildChain(subject, on_s, &S);
  buildChain(clip, on_c, &C);
  linkByPoint(S, C);
  classifySubject(S, clip);

  auto trace = [&](int start_s) -> std::vector<Point> {
    std::vector<Point> poly;
    bool use_s = true;
    int idx = start_s;
    std::vector<Node>* cur = &S;
    const int max_iter = 100000;
    for (int it = 0; it < max_iter; ++it) {
      Node& n = (*cur)[idx];
      if (n.inter) {
        if (use_s && n.enter && n.visited) break;
        if (use_s && n.enter) n.visited = true;
        if (!use_s && n.mate >= 0) C[n.mate].visited = true;
      }
      poly.push_back(n.p);
      int nx = n.next;
      if (nx < 0) break;
      Node& nn = (*cur)[nx];
      if (nn.inter && use_s && !nn.enter) {
        if (nn.mate < 0) break;
        idx = nn.mate;
        cur = &C;
        use_s = false;
        continue;
      }
      if (nn.inter && !use_s) {
        if (nn.mate < 0) break;
        idx = nn.mate;
        cur = &S;
        use_s = true;
        continue;
      }
      idx = nx;
    }
    return poly;
  };

  for (int i = 0; i < static_cast<int>(S.size()); ++i) {
    if (!S[i].inter || !S[i].enter) continue;
    resetVisited(S, C);
    std::vector<Point> poly = trace(i);
    while (poly.size() > 1 && samePoint(poly.front(), poly.back())) poly.pop_back();
    if (poly.size() >= 3) out.push_back(std::move(poly));
  }

  if (out.empty() && pointInPolygon(subject[0], clip)) out.push_back(subject);
  return out;
}

}  // namespace pe
