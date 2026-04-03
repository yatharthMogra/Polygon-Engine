#include "delaunay.hpp"
#include "spatial_index.hpp"

#include <benchmark/benchmark.h>

#include <random>
#include <vector>

using namespace pe;

static void BM_QuadtreeInsertRange(benchmark::State& state) {
  int n = static_cast<int>(state.range(0));
  Rectangle world{0, 0, 10000, 10000};
  std::mt19937 gen(1);
  std::uniform_real_distribution<double> u(0, 10000);
  std::vector<Point> data;
  data.reserve(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) data.push_back({u(gen), u(gen)});

  for (auto _ : state) {
    Quadtree qt(world, 16);
    for (const auto& p : data) qt.insert(p);
    Rectangle q{4000, 4000, 6000, 6000};
    auto r = qt.rangeQuery(q);
    benchmark::DoNotOptimize(r);
  }
  state.SetItemsProcessed(state.iterations() * n);
}

static void BM_DelaunayBuild(benchmark::State& state) {
  int n = static_cast<int>(state.range(0));
  std::vector<Point> pts;
  pts.reserve(static_cast<std::size_t>(n));
  std::mt19937 gen(2);
  std::uniform_real_distribution<double> u(0, 1);
  for (int i = 0; i < n; ++i) pts.push_back({u(gen), u(gen)});

  for (auto _ : state) {
    DelaunayTriangulation dt;
    dt.build(pts);
    benchmark::DoNotOptimize(dt.triangles().size());
  }
  state.SetItemsProcessed(state.iterations() * n);
}

BENCHMARK(BM_QuadtreeInsertRange)->Arg(1000)->Arg(10000)->Arg(100000);
BENCHMARK(BM_DelaunayBuild)->Arg(500)->Arg(5000)->Arg(20000);
