#include "sutherland_hodgman.hpp"
#include "weiler_atherton.hpp"

#include <cmath>
#include <gtest/gtest.h>

using namespace pe;

static double area(const std::vector<Point>& r) {
  double s = 0;
  for (std::size_t i = 0; i < r.size(); ++i) {
    const Point& p = r[i];
    const Point& q = r[(i + 1) % r.size()];
    s += p.x * q.y - p.y * q.x;
  }
  return std::fabs(s) * 0.5;
}

TEST(SutherlandHodgman, SquareClip) {
  std::vector<Point> subj{{0, 0}, {4, 0}, {4, 4}, {0, 4}};
  std::vector<Point> clip{{1, 1}, {3, 1}, {3, 3}, {1, 3}};
  auto out = sutherlandHodgmanClip(subj, clip);
  ASSERT_EQ(out.size(), 4u);
  EXPECT_NEAR(area(out), 4.0, 1e-9);
}

TEST(SutherlandHodgman, TriangleOutside) {
  std::vector<Point> subj{{10, 10}, {11, 10}, {10.5, 11}};
  std::vector<Point> clip{{0, 0}, {1, 0}, {1, 1}, {0, 1}};
  auto out = sutherlandHodgmanClip(subj, clip);
  EXPECT_TRUE(out.empty() || area(out) < 1e-9);
}

TEST(WeilerAtherton, ConcaveClipProducesResult) {
  std::vector<Point> subj{{2, 2}, {8, 2}, {8, 8}, {2, 8}};
  std::vector<Point> clip{{0, 0}, {10, 0}, {10, 10}, {5, 5}, {0, 10}};
  auto parts = weilerAthertonClip(subj, clip);
  ASSERT_FALSE(parts.empty());
  double total = 0;
  for (const auto& p : parts) total += area(p);
  EXPECT_NEAR(total, 36.0, 0.5);
}

TEST(WeilerAtherton, FullyInside) {
  std::vector<Point> subj{{2, 2}, {3, 2}, {3, 3}, {2, 3}};
  std::vector<Point> clip{{0, 0}, {5, 0}, {5, 5}, {0, 5}};
  auto parts = weilerAthertonClip(subj, clip);
  ASSERT_FALSE(parts.empty());
  EXPECT_NEAR(area(parts[0]), 1.0, 1e-9);
}
