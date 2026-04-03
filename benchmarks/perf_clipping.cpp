#include "sutherland_hodgman.hpp"

#include <benchmark/benchmark.h>

#include <cmath>
#include <vector>

using namespace pe;

static void BM_SutherlandHodgman(benchmark::State& state) {
  int n = static_cast<int>(state.range(0));
  std::vector<Point> subj;
  std::vector<Point> clip{{0, 0}, {1, 0}, {1, 1}, {0, 1}};
  subj.reserve(static_cast<std::size_t>(n));
  for (int i = 0; i < n; ++i) {
    double t = 2.0 * 3.141592653589793 * i / n;
    subj.push_back({0.5 + 0.4 * std::cos(t), 0.5 + 0.4 * std::sin(t)});
  }
  for (auto _ : state) {
    auto out = sutherlandHodgmanClip(subj, clip);
    benchmark::DoNotOptimize(out);
  }
  state.SetItemsProcessed(state.iterations());
}

BENCHMARK(BM_SutherlandHodgman)->Arg(256)->Arg(4096)->Arg(65536);
