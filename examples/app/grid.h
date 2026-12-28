#pragma once

#include <cstddef>
#include <stdexcept>
#include <vector>

namespace sayram::app {

inline std::vector<double> uniform_grid(double lower, double upper,
                                        std::size_t count) {
  if (count < 2 || !(upper > lower)) {
    throw std::invalid_argument(
        "uniform_grid: need increasing bounds and at least two points");
  }
  std::vector<double> points(count);
  for (std::size_t i = 0; i < count; ++i) {
    points[i] = lower + (upper - lower) * static_cast<double>(i) /
                            static_cast<double>(count - 1);
  }
  return points;
}

inline std::vector<double> uniform_edges(double lower, double upper,
                                         std::size_t cells) {
  return uniform_grid(lower, upper, cells + 1);
}

}  // namespace sayram::app
