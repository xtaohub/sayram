#include "app/diagnostics.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace sayram::app {

FieldRange check_nonnegative(const Array3D<double>& field) {
  if (field.empty()) {
    throw std::invalid_argument("check_nonnegative: empty field");
  }
  FieldRange range{std::numeric_limits<double>::infinity(),
                   -std::numeric_limits<double>::infinity()};
  for (std::size_t index = 0; index < field.size(); ++index) {
    const double value = field.data()[index];
    if (!std::isfinite(value) || value < 0.0) {
      throw std::runtime_error("invalid phase-space density at index " +
                               std::to_string(index));
    }
    range.min = std::min(range.min, value);
    range.max = std::max(range.max, value);
  }
  return range;
}

}  // namespace sayram::app
