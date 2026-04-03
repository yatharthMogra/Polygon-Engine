#include "spatial_index.hpp"

#include <gtest/gtest.h>
#include <random>

using namespace pe;

TEST(Quadtree, RangeQuery) {
  Rectangle world{-10, -10, 10, 10};
  Quadtree qt(world, 4);
  qt.insert({0, 0});
  qt.insert({1, 1});
  qt.insert({9, 9});
  qt.insert({-5, 3});
  Rectangle q{0, 0, 2, 2};
  auto pts = qt.rangeQuery(q);
  ASSERT_EQ(pts.size(), 2u);
}

TEST(Quadtree, ManyPoints) {
  Rectangle world{0, 0, 1000, 1000};
  Quadtree qt(world, 8);
  std::mt19937 gen(42);
  std::uniform_real_distribution<double> u(0, 1000);
  for (int i = 0; i < 500; ++i) qt.insert({u(gen), u(gen)});
  Rectangle q{400, 400, 600, 600};
  auto pts = qt.rangeQuery(q);
  for (const auto& p : pts) {
    EXPECT_GE(p.x, 400);
    EXPECT_LE(p.x, 600);
    EXPECT_GE(p.y, 400);
    EXPECT_LE(p.y, 600);
  }
}
