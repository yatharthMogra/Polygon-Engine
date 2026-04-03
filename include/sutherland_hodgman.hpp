#pragma once

#include "geometry.hpp"

#include <vector>

namespace pe {

/// Convex clipping window only. Subject may be concave; output is clipped polygon (possibly empty).
std::vector<Point> sutherlandHodgmanClip(const std::vector<Point>& subject,
                                        const std::vector<Point>& clip_convex_ccw);

}  // namespace pe
