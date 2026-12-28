#include <cmath>
#include <numbers>
#include <iostream>
#include <stdexcept>

#include "coordinates/coordinate_transform.h"
#include "coordinates/dipole.h"
#include "physics.h"

namespace sc = sayram::coordinates::dipole;
namespace cv = sayram::coordinates;

namespace {
void close(double a, double b, double tol, const char* what) {
  if (!std::isfinite(a) || !std::isfinite(b) ||
      std::abs(a - b) > tol * std::max(1.0, std::abs(b))) {
    std::cerr << what << ": " << a << " vs " << b << '\n';
    throw std::runtime_error(what);
  }
}
}  // namespace

int main() try {
  for (double L : {sc::Parameters{}.Lref, 4.25}) {
    for (double alpha_deg : {5.0, 45.0, 81.0}) {
      const double alpha0 = alpha_deg * std::numbers::pi / 180.0;
      for (double energy_mev : {0.5, 1.02, 3.4}) {
        const cv::DiffusionRates rates{0.31, -0.07, 0.19};
        const double rest_energy = sc::Parameters{}.rest_energy_mev;
        const double r = (energy_mev + 2.0 * rest_energy) /
                         (std::numbers::ln10 * (energy_mev + rest_energy));
        const auto from_rates = cv::p_rates_to_log10_energy(rates, energy_mev);
        close(from_rates.D11, rates.Da0a0, 2e-13, "rate aa");
        close(from_rates.D12, r * rates.Da0p_over_p, 2e-13, "rate a0p");
        close(from_rates.D22, r * r * rates.Dpp_over_p2, 2e-13, "rate pp");

        const sayram::coordinates::Jacobian jacobian =
            sc::jacobian(alpha0, energy_mev, L);
        const auto q = cv::transform_D(from_rates, jacobian);
        close(q.D11, jacobian.A11 * jacobian.A11 * from_rates.D11, 2e-13,
              "q aa");
        const double G_alpha_log_energy = 1.7;
        close(cv::transform_G(G_alpha_log_energy, jacobian),
              1.7 / std::abs(jacobian.A11 * jacobian.A22), 2e-13,
              "G transform");
      }
    }
  }
  bool threw = false;
  try {
    (void)cv::p_rates_to_log10_energy({1, 1, 1}, -1.0);
  } catch (const std::invalid_argument&) {
    threw = true;
  }
  if (!threw) throw std::runtime_error("negative energy not rejected");
  std::cout << "rate conversion checks passed\n";
} catch (const std::exception& e) {
  std::cerr << "rate conversion test failed: " << e.what() << '\n';
  return 1;
}
