#pragma once

#include "geometry.hpp"

#include <vector>

namespace pe {

enum class BooleanOp { Union, Intersection, Difference };

/// Simple-polygon boolean ops. Self-intersecting inputs are unsupported.
/// Intersection uses Weiler–Atherton; union/difference use Greiner–Hormann-style traversal.
std::vector<std::vector<Point>> polygonBoolean(const std::vector<Point>& poly_a,
                                               const std::vector<Point>& poly_b,
                                               BooleanOp op);

}  // namespace pe
