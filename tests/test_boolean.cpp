#include "boolean.hpp"

#include <cmath>
#include <gtest/gtest.h>

using namespace pe;

static double areaSum(const std::vector<std::vector<Point>>& polys) {
  double s = 0;
  for (const auto& r : polys) {
    double a = 0;
    for (std::size_t i = 0; i < r.size(); ++i) {
      const Point& p = r[i];
      const Point& q = r[(i + 1) % r.size()];
      a += p.x * q.y - p.y * q.x;
    }
    s += std::fabs(a) * 0.5;
  }
  return s;
}

TEST(Boolean, IntersectionRects) {
  std::vector<Point> a{{0, 0}, {4, 0}, {4, 3}, {0, 3}};
  std::vector<Point> b{{2, 1}, {6, 1}, {6, 4}, {2, 4}};
  auto r = polygonBoolean(a, b, BooleanOp::Intersection);
  ASSERT_FALSE(r.empty());
  EXPECT_NEAR(areaSum(r), 4.0, 0.2);
}

TEST(Boolean, UnionRects) {
  std::vector<Point> a{{0, 0}, {4, 0}, {4, 3}, {0, 3}};
  std::vector<Point> b{{2, 1}, {6, 1}, {6, 4}, {2, 4}};
  auto r = polygonBoolean(a, b, BooleanOp::Union);
  EXPECT_NEAR(areaSum(r), 20.0, 1.0);
}

TEST(Boolean, DifferenceRects) {
  std::vector<Point> a{{0, 0}, {4, 0}, {4, 3}, {0, 3}};
  std::vector<Point> b{{2, 1}, {6, 1}, {6, 4}, {2, 4}};
  auto r = polygonBoolean(a, b, BooleanOp::Difference);
  EXPECT_NEAR(areaSum(r), 8.0, 1.5);
}
