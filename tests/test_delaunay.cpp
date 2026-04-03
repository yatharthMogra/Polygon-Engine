#include "delaunay.hpp"

#include <gtest/gtest.h>

using namespace pe;

static bool inCircum(const std::vector<Point>& v, const DelaunayTriangle& t, const Point& p) {
  return DelaunayTriangulation::inCircumcircle(v[t.v[0]], v[t.v[1]], v[t.v[2]], p);
}

TEST(Delaunay, EmptySmall) {
  DelaunayTriangulation dt;
  dt.build({});
  EXPECT_TRUE(dt.triangles().empty());
}

TEST(Delaunay, NoPointInCircumcircleInteger) {
  std::vector<Point> pts;
  for (int y = 0; y < 6; ++y)
    for (int x = 0; x < 6; ++x)
      pts.push_back({static_cast<double>(x) + 0.017 * y, static_cast<double>(y) + 0.013 * x});

  DelaunayTriangulation dt;
  dt.build(pts);
  const auto& V = dt.vertices();
  const auto& T = dt.triangles();
  ASSERT_FALSE(T.empty());

  for (const auto& tri : T) {
    for (std::size_t i = 0; i < V.size(); ++i) {
      bool vertex_of_tri = (static_cast<int>(i) == tri.v[0] || static_cast<int>(i) == tri.v[1] ||
                            static_cast<int>(i) == tri.v[2]);
      if (vertex_of_tri) continue;
      EXPECT_FALSE(inCircum(V, tri, V[i]))
          << "Delaunay circumcircle violation for vertex " << i;
    }
  }
}

TEST(Delaunay, Grid) {
  std::vector<Point> pts;
  for (int y = 0; y < 5; ++y)
    for (int x = 0; x < 5; ++x) pts.push_back({static_cast<double>(x), static_cast<double>(y)});
  DelaunayTriangulation dt;
  dt.build(pts);
  EXPECT_GT(dt.triangles().size(), 10u);
}
