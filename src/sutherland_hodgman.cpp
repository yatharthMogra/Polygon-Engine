#include "sutherland_hodgman.hpp"

namespace pe {

static bool inside(const Point& p, const Point& clip_edge_start, const Point& clip_edge_end) {
  return detail::leftOn(clip_edge_start, clip_edge_end, p);
}

static Point intersection(const Point& a, const Point& b, const Point& c, const Point& d) {
  double den = (a.x - b.x) * (c.y - d.y) - (a.y - b.y) * (c.x - d.x);
  double t = ((a.x - c.x) * (c.y - d.y) - (a.y - c.y) * (c.x - d.x)) / den;
  return {a.x + t * (b.x - a.x), a.y + t * (b.y - a.y)};
}

std::vector<Point> sutherlandHodgmanClip(const std::vector<Point>& subject,
                                        const std::vector<Point>& clip_convex_ccw) {
  if (subject.size() < 3 || clip_convex_ccw.size() < 3) return {};

  std::vector<Point> output = subject;
  const int nc = static_cast<int>(clip_convex_ccw.size());

  for (int i = 0; i < nc; ++i) {
    const Point& c_start = clip_convex_ccw[i];
    const Point& c_end = clip_convex_ccw[(i + 1) % nc];
    if (output.empty()) break;

    std::vector<Point> input = std::move(output);
    output.clear();

    Point S = input.back();
    for (const Point& E : input) {
      bool Ein = inside(E, c_start, c_end);
      bool Sin = inside(S, c_start, c_end);
      if (Ein) {
        if (!Sin) output.push_back(intersection(S, E, c_start, c_end));
        output.push_back(E);
      } else if (Sin) {
        output.push_back(intersection(S, E, c_start, c_end));
      }
      S = E;
    }
  }

  return output;
}

}  // namespace pe
