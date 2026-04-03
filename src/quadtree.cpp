#include "spatial_index.hpp"

namespace pe {

static Rectangle quarter(const Rectangle& r, int q) {
  double mx = (r.min_x + r.max_x) * 0.5;
  double my = (r.min_y + r.max_y) * 0.5;
  switch (q) {
    case 0:
      return {r.min_x, r.min_y, mx, my};
    case 1:
      return {mx, r.min_y, r.max_x, my};
    case 2:
      return {r.min_x, my, mx, r.max_y};
    default:
      return {mx, my, r.max_x, r.max_y};
  }
}

Quadtree::Quadtree(Rectangle bounds, int max_points_per_leaf)
    : root_bounds_(bounds), max_points_(max_points_per_leaf) {
  root_ = std::make_unique<Node>();
  root_->region = bounds;
}

void Quadtree::clear() {
  root_ = std::make_unique<Node>();
  root_->region = root_bounds_;
}

void Quadtree::subdivide(Node* n) {
  for (int i = 0; i < 4; ++i) {
    n->child[i] = std::make_unique<Node>();
    n->child[i]->region = quarter(n->region, i);
  }
  std::vector<Point> pts = std::move(n->points);
  for (const Point& p : pts) {
    for (int i = 0; i < 4; ++i) {
      const Rectangle& c = n->child[i]->region;
      if (p.x >= c.min_x - detail::kEps && p.x <= c.max_x + detail::kEps &&
          p.y >= c.min_y - detail::kEps && p.y <= c.max_y + detail::kEps) {
        n->child[i]->points.push_back(p);
        break;
      }
    }
  }
}

void Quadtree::insertRecursive(Node* n, const Point& p) {
  if (!n->isLeaf()) {
    for (int i = 0; i < 4; ++i) {
      const Rectangle& c = n->child[i]->region;
      if (p.x >= c.min_x - detail::kEps && p.x <= c.max_x + detail::kEps &&
          p.y >= c.min_y - detail::kEps && p.y <= c.max_y + detail::kEps) {
        insertRecursive(n->child[i].get(), p);
        return;
      }
    }
    n->points.push_back(p);
    return;
  }
  n->points.push_back(p);
  if (static_cast<int>(n->points.size()) > max_points_) subdivide(n);
}

void Quadtree::insert(const Point& p) {
  insertRecursive(root_.get(), p);
}

void Quadtree::rangeQueryRecursive(const Node* n, const Rectangle& range,
                                  std::vector<Point>* out) const {
  if (!n->region.intersects(range)) return;
  if (n->isLeaf()) {
    for (const Point& p : n->points) {
      if (range.contains(p)) out->push_back(p);
    }
    return;
  }
  for (int i = 0; i < 4; ++i)
    if (n->child[i]) rangeQueryRecursive(n->child[i].get(), range, out);
}

std::vector<Point> Quadtree::rangeQuery(const Rectangle& range) const {
  std::vector<Point> r;
  rangeQueryRecursive(root_.get(), range, &r);
  return r;
}

}  // namespace pe
