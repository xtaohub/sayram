#pragma once

#include "array3d.h"

namespace sayram::app {

struct FieldRange {
  double min;
  double max;
};

// Assert that a positivity-preserving solve produced no negative or nonfinite
// values. This is a check, not a repair: any negative value is a bug.
FieldRange check_nonnegative(const Array3D<double>& field);

}  // namespace sayram::app
