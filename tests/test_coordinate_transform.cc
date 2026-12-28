#include <cmath>
#include <iostream>
#include <stdexcept>

// This test intentionally includes no magnetic-field module.
#include "coordinates/coordinate_transform.h"

namespace cv = sayram::coordinates;

namespace {
void close(double got, double expected) {
  if (!std::isfinite(got) || std::abs(got - expected) > 1e-12) {
    throw std::runtime_error("model-independent coordinate transform");
  }
}
}  // namespace

int main() try {
  // An independently specified map: q1=2*alpha0, q2=3*alpha0+4*log10(E).
  // It exercises the common contract without any dipole formulas or parameters.
  const cv::Jacobian jacobian{2.0, 3.0, 4.0};
  const cv::D result = cv::transform_D({5.0, 0.5, 7.0}, jacobian);
  close(result.D11, 20.0);
  close(result.D12, 34.0);
  close(result.D22, 169.0);
  close(cv::transform_G(24.0, jacobian), 3.0);

  std::cout << "model-independent coordinate transforms passed\n";
} catch (const std::exception& error) {
  std::cerr << error.what() << '\n';
  return 1;
}
