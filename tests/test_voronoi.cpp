#include "voronoi.hpp"

#include <gtest/gtest.h>

using namespace pe;

TEST(Voronoi, FewSites) {
  std::vector<Point> sites{{0, 0}, {2, 0}, {1, 1.5}};
  Rectangle box{-5, -5, 5, 5};
  VoronoiDiagram vd;
  vd.build(sites, box);
  EXPECT_FALSE(vd.edges().empty());
}

TEST(FortuneAlgorithm, Construct) {
  std::vector<Point> sites{{0, 0}, {1, 0}, {0.5, 0.8}};
  Rectangle box{-2, -2, 2, 2};
  FortuneAlgorithm fa;
  auto e = fa.construct(sites, box);
  EXPECT_FALSE(e.empty());
}
