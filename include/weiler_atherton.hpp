#pragma once

#include "geometry.hpp"

#include <vector>

namespace pe {

/// Clip subject polygon by clip polygon (simple, CCW). May produce multiple disjoint outputs.
std::vector<std::vector<Point>> weilerAthertonClip(const std::vector<Point>& subject,
                                                    const std::vector<Point>& clip);

}  // namespace pe
