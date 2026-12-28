#include "coordinates/coordinate_transform.h"

#include <cmath>
#include <numbers>
#include <stdexcept>

namespace sayram::coordinates {

D transform_D(const D& Ds, const Jacobian& A) {
  const double t = A.A21 * Ds.D11 + A.A22 * Ds.D12;
  return {A.A11 * A.A11 * Ds.D11, A.A11 * t,
          A.A21 * t + A.A22 * (A.A21 * Ds.D12 + A.A22 * Ds.D22)};
}

double transform_G(double Gs, const Jacobian& A) {
  const double det = A.A11 * A.A22;
  if (!std::isfinite(det) || det == 0.0) {
    throw std::invalid_argument("coordinate transform: singular Jacobian");
  }
  return Gs / std::abs(det);
}

double dlog10_energy_dp(double energy_mev, double rest_energy_mev) {
  if (!(energy_mev > 0.0) || !std::isfinite(energy_mev)) {
    throw std::invalid_argument("coordinate transform: invalid energy");
  }
  return sayram::physics::dloge_dp(std::log(energy_mev), rest_energy_mev, 1.0) /
         std::numbers::ln10;
}

D p_rates_to_log10_energy(const DiffusionRates& rates, double energy_mev,
                          double rest_energy_mev) {
  const double p = sayram::physics::momentum(energy_mev, rest_energy_mev, 1.0);
  const double r = p * dlog10_energy_dp(energy_mev, rest_energy_mev);
  return {rates.Da0a0, r * rates.Da0p_over_p, r * r * rates.Dpp_over_p2};
}

}  // namespace sayram::coordinates
