#include "coordinates/dipole.h"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "coordinates/coordinate_transform.h"
#include "physics.h"

namespace sayram::coordinates::dipole {
namespace {

// A closed-form approximation for Y(y) exists (Schulz & Lanzerotti 1974), but
// the coordinate maps also need h(y), h'(y), and the inverse y(h). Building
// them from one monotone table keeps the derivative and inverse consistent;
// the approximation would still require a numerical inverse and has less
// controlled derivative behavior. The quadrature and table are therefore
// preferable to using the fitted Y directly.
//
// 64-point Gauss-Legendre quadrature on [-1, 1].
//
// These are the nodes x_i and weights w_i of the 64-point rule, which is
// exact for polynomials up to degree 127. They are used to evaluate the
// bounce integral Y(y) after the substitution
//     lambda = lambda_m sin(pi theta / 2),   theta in [0, 1],
// which removes the square-root singularity at the mirror point and leaves a
// smooth integrand. The rule is applied through theta = (x_i + 1) / 2 and
// w_i / 2. Sixty-four points make the quadrature error negligible compared
// with the table interpolation error; the table is built once, so this fixed
// rule avoids adaptive quadrature for every tabulated y.
constexpr double gauss_nodes[64] = {
    -0.99930504173577217, -0.99634011677195522, -0.99101337147674429,
    -0.98333625388462598, -0.97332682778991098, -0.96100879965205366,
    -0.94641137485840277, -0.92956917213193957, -0.91052213707850282,
    -0.88931544599511414, -0.86599939815409277, -0.84062929625258032,
    -0.81326531512279754, -0.78397235894334139, -0.75281990726053194,
    -0.71988185017161077, -0.68523631305423327, -0.64896547125465731,
    -0.61115535517239328, -0.57189564620263400, -0.53127946401989457,
    -0.48940314570705296, -0.44636601725346409, -0.40227015796399157,
    -0.35722015833766813, -0.31132287199021097, -0.26468716220876742,
    -0.21742364374000708, -0.16964442042399280, -0.12146281929612056,
    -0.07299312178779904, -0.02435029266342444, 0.02435029266342444,
    0.07299312178779904,  0.12146281929612056,  0.16964442042399280,
    0.21742364374000708,  0.26468716220876742,  0.31132287199021097,
    0.35722015833766813,  0.40227015796399157,  0.44636601725346409,
    0.48940314570705296,  0.53127946401989457,  0.57189564620263400,
    0.61115535517239328,  0.64896547125465731,  0.68523631305423327,
    0.71988185017161077,  0.75281990726053194,  0.78397235894334139,
    0.81326531512279754,  0.84062929625258032,  0.86599939815409277,
    0.88931544599511414,  0.91052213707850282,  0.92956917213193957,
    0.94641137485840277,  0.96100879965205366,  0.97332682778991098,
    0.98333625388462598,  0.99101337147674429,  0.99634011677195522,
    0.99930504173577217};
constexpr double gauss_weights[64] = {
    0.0017832807216942642, 0.0041470332605646485, 0.0065044579689784374,
    0.0088467598263633606, 0.011168139460131008,  0.0134630478967191200,
    0.0157260304760251100, 0.0179517157756972880, 0.0201348231535300390,
    0.0222701738083829450, 0.0243527025687110860, 0.0263774697150548940,
    0.0283396726142594240, 0.0302346570724024880, 0.0320579283548514120,
    0.0338051618371418770, 0.0354722132568822260, 0.0370551285402400190,
    0.0385501531786156050, 0.0399537411327204540, 0.0412625632426234860,
    0.0424735151236535420, 0.0435837245293234710, 0.0445905581637566010,
    0.0454916279274181000, 0.0462847965813143750, 0.0469681828162100070,
    0.0475401657148303430, 0.0479993885964583030, 0.0483447622348029330,
    0.0485754674415034280, 0.0486909570091396890, 0.0486909570091396890,
    0.0485754674415034280, 0.0483447622348029330, 0.0479993885964583030,
    0.0475401657148303430, 0.0469681828162100070, 0.0462847965813143750,
    0.0454916279274181000, 0.0445905581637566010, 0.0435837245293234710,
    0.0424735151236535420, 0.0412625632426234860, 0.0399537411327204540,
    0.0385501531786156050, 0.0370551285402400190, 0.0354722132568822260,
    0.0338051618371418770, 0.0320579283548514120, 0.0302346570724024880,
    0.0283396726142594240, 0.0263774697150548940, 0.0243527025687110860,
    0.0222701738083829450, 0.0201348231535300390, 0.0179517157756972880,
    0.0157260304760251100, 0.0134630478967191200, 0.0111681394601310080,
    0.0088467598263633606, 0.0065044579689784374, 0.0041470332605646485,
    0.0017832807216942642};

// sin(lambda_m) for a given y = sin(alpha0), from
// (1 - s^2)^3 = y^2 sqrt(1 + 3 s^2).
double mirror_sine(double y) {
  double s = std::sqrt(std::max(0.0, 1.0 - std::pow(y, 2.0 / 3.0)));
  for (int it = 0; it < 80; ++it) {
    const double root = std::sqrt(1.0 + 3.0 * s * s);
    const double g = std::pow(1.0 - s * s, 3) - y * y * root;
    const double dg =
        -6.0 * s * std::pow(1.0 - s * s, 2) - 3.0 * y * y * s / root;
    if (std::abs(dg) < 1e-300) break;
    s = std::clamp(s - g / dg, 0.0, 1.0 - 1e-15);
  }
  return s;
}

// Y_of_y: full-bounce (mirror-to-mirror) integral Y(y), with the theta
// substitution that removes the square-root singularity at the mirror point.
double Y_of_y(double y) {
  if (y >= 1.0) return 0.0;
  const double lambda_m = std::asin(mirror_sine(y));
  if (!(lambda_m > 0.0)) return 0.0;

  double sum = 0.0;
  for (int i = 0; i < 64; ++i) {
    const double theta = 0.5 * (gauss_nodes[i] + 1.0);
    const double weight = 0.5 * gauss_weights[i];
    const double lam = lambda_m * std::sin(0.5 * std::numbers::pi * theta);
    const double dlam = lambda_m * 0.5 * std::numbers::pi *
                        std::cos(0.5 * std::numbers::pi * theta);
    const double sin_lam = std::sin(lam);
    const double cos_lam = std::cos(lam);
    const double f =
        std::sqrt(1.0 + 3.0 * sin_lam * sin_lam) / std::pow(cos_lam, 6);
    const double radicand = std::max(0.0, 1.0 - y * y * f);
    const double integrand = std::sqrt(radicand) * cos_lam *
                             std::sqrt(1.0 + 3.0 * sin_lam * sin_lam);
    sum += weight * integrand * dlam;
  }
  return 2.0 * sum;
}

// Lookup table for the universal function h(y) = Y(y)/y on (0,1].
//
// The table is built once. It uses 1500 logarithmically spaced points near
// y = 0 and 1500 linearly spaced points over the rest of the interval, then
// evaluates Y(y) by Gauss-Legendre quadrature and stores h(y). A monotone
// cubic (PCHIP-like) interpolant supplies h(y) and h'(y). The inverse y(h) is
// found from the same table by bisection followed by Newton iterations on the
// same cubic, so forward values, derivatives and inverses are consistent.
//
// The class is an implementation detail of the dipole module; table() returns
// the single shared instance.
class HTable {
 public:
  HTable() { build(); }  // Build the lookup table.

  // Interpolate h(y) from the monotone cubic.
  double h(double y) const {
    if (y >= 1.0) return 0.0;
    y = std::max(y, y_.front());
    const std::size_t k = locate(y);
    const double dy = y_[k + 1] - y_[k];
    const double t = (y - y_[k]) / dy;
    const double h00 = 2.0 * t * t * t - 3.0 * t * t + 1.0;
    const double h10 = t * t * t - 2.0 * t * t + t;
    const double h01 = -2.0 * t * t * t + 3.0 * t * t;
    const double h11 = t * t * t - t * t;
    return h00 * h_[k] + h10 * dy * slopes_[k] + h01 * h_[k + 1] +
           h11 * dy * slopes_[k + 1];
  }

  // Interpolate dh/dy from the same cubic.
  double h_prime(double y) const {
    if (y >= 1.0) return 0.0;
    y = std::max(y, y_.front());
    const std::size_t k = locate(y);
    const double dy = y_[k + 1] - y_[k];
    const double t = (y - y_[k]) / dy;
    const double d00 = 6.0 * t * t - 6.0 * t;
    const double d10 = 3.0 * t * t - 4.0 * t + 1.0;
    const double d01 = -6.0 * t * t + 6.0 * t;
    const double d11 = 3.0 * t * t - 2.0 * t;
    return d00 * h_[k] / dy + d10 * slopes_[k] + d01 * h_[k + 1] / dy +
           d11 * slopes_[k + 1];
  }

  // Return y such that h(y) = h_value.
  double inverse(double h_value) const {
    if (h_value <= 0.0) return 1.0;
    if (h_value >= h_.front()) return y_.front();
    std::size_t lo = 0;
    std::size_t hi = y_.size() - 1;
    while (hi - lo > 1) {
      const std::size_t mid = (lo + hi) / 2;
      if (h_[mid] > h_value) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    const double t = (h_value - h_[lo]) / (h_[hi] - h_[lo]);
    double y = (1.0 - t) * y_[lo] + t * y_[hi];
    double left = y_[lo];
    double right = y_[hi];
    // Invert the same cubic used by h(), rather than a piecewise-linear
    // approximation. Otherwise forward/inverse derivatives disagree and
    // cancellation in the energy Jacobian can even change its sign.
    for (int it = 0; it < 16; ++it) {
      const double residual = h(y) - h_value;
      if (std::abs(residual) < 2e-15 * std::max(1.0, h_value)) break;
      if (residual > 0.0)
        left = y;
      else
        right = y;
      const double next = y - residual / h_prime(y);
      y = (next > left && next < right) ? next : 0.5 * (left + right);
    }
    return y;
  }

 private:
  // Return the index of the interval containing y.
  std::size_t locate(double y) const {
    const auto it = std::upper_bound(y_.begin(), y_.end(), y);
    if (it == y_.begin()) return 0;
    if (it == y_.end()) return y_.size() - 2;
    return static_cast<std::size_t>(it - y_.begin()) - 1;
  }

  // Compute monotone PCHIP slopes at the table nodes.
  void compute_slopes() {
    const std::size_t n = y_.size();
    std::vector<double> dx(n - 1);
    std::vector<double> delta(n - 1);
    for (std::size_t i = 0; i + 1 < n; ++i) {
      dx[i] = y_[i + 1] - y_[i];
      delta[i] = (h_[i + 1] - h_[i]) / dx[i];
    }
    slopes_.assign(n, 0.0);
    for (std::size_t i = 1; i + 1 < n; ++i) {
      if (delta[i - 1] * delta[i] <= 0.0) {
        slopes_[i] = 0.0;
      } else {
        const double w1 = 2.0 * dx[i] + dx[i - 1];
        const double w2 = dx[i] + 2.0 * dx[i - 1];
        slopes_[i] = (w1 + w2) / (w1 / delta[i - 1] + w2 / delta[i]);
      }
    }
    auto endpoint = [](double dx0, double dx1, double d0, double d1) {
      double m = ((2.0 * dx0 + dx1) * d0 - dx0 * d1) / (dx0 + dx1);
      if (m * d0 <= 0.0) {
        m = 0.0;
      } else if (d0 * d1 < 0.0 && std::abs(m) > 3.0 * std::abs(d0)) {
        m = 3.0 * d0;
      }
      return m;
    };
    slopes_.front() = endpoint(dx.front(), dx[1], delta.front(), delta[1]);
    slopes_.back() = endpoint(dx.back(), dx[dx.size() - 2], delta.back(),
                              delta[delta.size() - 2]);
  }

  // Sample Y(y), then fill h and its slopes.
  void build() {
    constexpr std::size_t n_log = 1500;
    constexpr std::size_t n_lin = 1500;
    const double y_min = 1.0e-6;
    std::vector<double> ys;
    ys.reserve(n_log + n_lin);
    for (std::size_t i = 0; i < n_log; ++i) {
      const double t = static_cast<double>(i) / (n_log - 1);
      ys.push_back(y_min * std::pow(0.1 / y_min, t));
    }
    for (std::size_t i = 1; i < n_lin; ++i) {
      const double t = static_cast<double>(i) / (n_lin - 1);
      ys.push_back(0.1 + t * 0.9);
    }
    y_ = std::move(ys);
    h_.resize(y_.size());
    for (std::size_t i = 0; i < y_.size(); ++i) {
      const double y = y_[i];
      h_[i] = (y >= 1.0) ? 0.0 : Y_of_y(y) / y;
    }
    for (std::size_t i = 1; i < h_.size(); ++i) {
      if (!(h_[i] < h_[i - 1])) {
        throw std::runtime_error(
            "Reference-invariant coordinates: h(y) table is not monotone");
      }
    }
    compute_slopes();
  }

  std::vector<double> y_;
  std::vector<double> h_;
  std::vector<double> slopes_;  // dh/dy at the table nodes
};

const HTable& table() {
  static const HTable t;
  return t;
}

constexpr double small_angle = 1.7453292519943295e-3;  // 0.1 degree

}  // namespace

double h_of_y(double y) { return table().h(y); }

double y_of_h(double h) { return table().inverse(h); }

double K_of_alpha0(double alpha0, double L, const Parameters& parameters) {
  const double B0 = parameters.B0;
  const double y = std::sin(std::clamp(alpha0, 0.0, 0.5 * std::numbers::pi));
  return std::sqrt(B0 / L) * h_of_y(y);
}

double alpha0_of_K(double K, double L, const Parameters& parameters) {
  const double B0 = parameters.B0;
  if (!(K > 0.0)) return 0.5 * std::numbers::pi;
  const double kappa = K * std::sqrt(L / B0);
  const double y = y_of_h(kappa);
  return std::asin(std::clamp(y, 0.0, 1.0));
}

double alpha0_ref(double alpha0, double L, const Parameters& parameters) {
  const double Lref = parameters.Lref;
  if (std::abs(L - Lref) < 1.0e-12) return alpha0;
  if (alpha0 < small_angle) {
    const double s = std::sin(alpha0) * std::sqrt(L / Lref);
    return std::asin(std::clamp(s, 0.0, 1.0));
  }
  const double K = K_of_alpha0(alpha0, L, parameters);
  return alpha0_of_K(K, Lref, parameters);
}

double alpha0_from_ref(double alpha0_ref_rad, double L,
                       const Parameters& parameters) {
  const double Lref = parameters.Lref;
  if (std::abs(L - Lref) < 1.0e-12) return alpha0_ref_rad;
  if (alpha0_ref_rad < small_angle) {
    const double s = std::sin(alpha0_ref_rad) * std::sqrt(Lref / L);
    return std::asin(std::clamp(s, 0.0, 1.0));
  }
  const double K = K_of_alpha0(alpha0_ref_rad, Lref, parameters);
  return alpha0_of_K(K, L, parameters);
}

double energy_ref(double alpha0, double energy_mev, double L,
                  const Parameters& parameters) {
  const double Lref = parameters.Lref;
  const double B0 = parameters.B0;
  const double rest_energy = parameters.rest_energy_mev;

  if (std::abs(L - Lref) < 1.0e-12) return energy_mev;

  const double p = sayram::physics::momentum(energy_mev, rest_energy, 1.0);
  const double p2 = p * p;

  // At alpha0 = 0 both sin(alpha0) and sin(alpha0_ref_rad) vanish. Use the
  // small-angle limit sin(alpha0_ref_rad)/sin(alpha0) = sqrt(L/Lref).
  if (alpha0 == 0.0) {
    const double p_ref2 = p2 * std::pow(L / Lref, 2);
    // Use natural unit c = 1.
    const double e_ref =
        p_ref2 / (std::sqrt(p_ref2 + rest_energy * rest_energy) + rest_energy);
    return e_ref;
  }

  const double B_eq = B0 / (L * L * L);
  // mu = c^2 p_perp^2 / (2 E0 B).
  const double mu =
      p2 * std::pow(std::sin(alpha0), 2) / (2.0 * rest_energy * B_eq);

  const double alpha0_ref_rad = alpha0_ref(alpha0, L, parameters);
  const double sin_alpha0_ref = std::sin(alpha0_ref_rad);
  const double B_eq_ref = B0 / (Lref * Lref * Lref);

  // p^2 = 2 E0 B mu / (c^2 sin^2(alpha0)).
  const double p_ref2 =
      2.0 * rest_energy * B_eq_ref * mu / (sin_alpha0_ref * sin_alpha0_ref);
  return sayram::physics::kinetic_energy(std::sqrt(p_ref2), rest_energy, 1.0);
}

double energy_from_ref(double alpha0_ref_rad, double energy_ref_mev, double L,
                       const Parameters& parameters) {
  const double Lref = parameters.Lref;
  const double B0 = parameters.B0;
  const double rest_energy = parameters.rest_energy_mev;

  if (std::abs(L - Lref) < 1.0e-12) return energy_ref_mev;

  const double e_ref = energy_ref_mev;
  const double p_ref = sayram::physics::momentum(e_ref, rest_energy, 1.0);
  const double p_ref2 = p_ref * p_ref;

  // Continuous alpha0 = alpha0_ref_rad = 0 limit; avoid the otherwise undefined
  // 0/0 when sampling the q2 Dirichlet boundary at its alpha0_ref_rad = 0
  // corner.
  if (alpha0_ref_rad == 0.0) {
    const double p2 = p_ref2 * std::pow(Lref / L, 2);
    return p2 / (std::sqrt(p2 + rest_energy * rest_energy) + rest_energy);
  }

  const double B_eq_ref = B0 / (Lref * Lref * Lref);
  const double sin_alpha0_ref = std::sin(alpha0_ref_rad);
  const double mu =
      p_ref2 * sin_alpha0_ref * sin_alpha0_ref / (2.0 * rest_energy * B_eq_ref);

  const double alpha0 = alpha0_from_ref(alpha0_ref_rad, L, parameters);
  const double sin_a = std::sin(alpha0);
  const double B_eq = B0 / (L * L * L);

  const double p2 = 2.0 * rest_energy * B_eq * mu / (sin_a * sin_a);
  return sayram::physics::kinetic_energy(std::sqrt(p2), rest_energy, 1.0);
}

double dK_dalpha0(double alpha0, double L, const Parameters& parameters) {
  const double B0 = parameters.B0;
  const double y = std::sin(std::clamp(alpha0, 0.0, 0.5 * std::numbers::pi));
  return std::sqrt(B0 / L) * table().h_prime(y) *
         std::cos(std::clamp(alpha0, 0.0, 0.5 * std::numbers::pi));
}

Jacobian jacobian(double alpha0, double energy_mev, double L,
                  const Parameters& parameters) {
  const double Lref = parameters.Lref;
  const double B0 = parameters.B0;
  const double rest_energy = parameters.rest_energy_mev;
  if (std::abs(L - Lref) < 1.0e-12) return Jacobian{1.0, 0.0, 1.0};
  if (!(alpha0 > 0.0 && alpha0 < 0.5 * std::numbers::pi) ||
      !(energy_mev > 0.0) || !std::isfinite(energy_mev) || !(L > 0.0) ||
      !std::isfinite(L)) {
    throw std::invalid_argument(
        "Reference-invariant Jacobian: require an interior pitch angle, "
        "positive energy and shell");
  }

  const double alpha0_ref_rad = alpha0_ref(alpha0, L, parameters);
  const double B_eq_ref = B0 / (Lref * Lref * Lref);
  const double B_eq = B0 / (L * L * L);

  const double p = sayram::physics::momentum(energy_mev, rest_energy, 1.0);
  const double p2 = p * p;
  const double mu =
      p2 * std::pow(std::sin(alpha0), 2) / (2.0 * rest_energy * B_eq);
  const double sin_alpha0_ref = std::sin(alpha0_ref_rad);
  const double p_ref2 =
      2.0 * rest_energy * B_eq_ref * mu / (sin_alpha0_ref * sin_alpha0_ref);
  const double e_ref =
      sayram::physics::kinetic_energy(std::sqrt(p_ref2), rest_energy, 1.0);

  const double Kprime_L = dK_dalpha0(alpha0, L, parameters);
  const double Kprime_ref = dK_dalpha0(alpha0_ref_rad, Lref, parameters);

  Jacobian A;
  A.A11 = Kprime_L / Kprime_ref;
  A.A21 = (2.0 * rest_energy * B_eq_ref * mu) /
          (std::numbers::ln10 * e_ref * (e_ref + rest_energy)) *
          (1.0 / std::tan(alpha0) / (sin_alpha0_ref * sin_alpha0_ref) -
           std::cos(alpha0_ref_rad) * Kprime_L /
               (std::pow(sin_alpha0_ref, 3) * Kprime_ref));
  A.A22 = (B_eq_ref / B_eq) *
          (std::pow(std::sin(alpha0), 2) / (sin_alpha0_ref * sin_alpha0_ref)) *
          (energy_mev * (energy_mev + rest_energy) /
           (e_ref * (e_ref + rest_energy)));
  return A;
}

namespace {

double phase_space_measure(double alpha0, double p, double L,
                           double dp_dcoordinate) {
  const double sin_alpha0 = std::sin(alpha0);
  const double bounce_factor =
      1.3802 - (1.3802 - 0.7405) * (sin_alpha0 + sin_alpha0 * sin_alpha0) / 2.0;
  return dp_dcoordinate * p * p * L * L * sin_alpha0 * std::cos(alpha0) *
         bounce_factor;
}

}  // namespace

double G_q_from_alpha0_energy(double alpha0, double energy_mev, double L,
                              const Jacobian& A, const Parameters& parameters) {
  const double rest_energy = parameters.rest_energy_mev;
  if (!(energy_mev > 0.0) || !std::isfinite(energy_mev)) {
    throw std::invalid_argument("Dipole G: require positive finite energy");
  }

  const double p = sayram::physics::momentum(energy_mev, rest_energy, 1.0);
  const double dp_dlog10_energy =
      std::numbers::ln10 * energy_mev * (energy_mev + rest_energy) / p;
  const double G = phase_space_measure(alpha0, p, L, dp_dlog10_energy);

  return transform_G(G, A);
}

double q1(double alpha0, double L, const Parameters& parameters) {
  return alpha0_ref(alpha0, L, parameters);
}

double q2(double alpha0, double energy_mev, double L,
          const Parameters& parameters) {
  return std::log10(energy_ref(alpha0, energy_mev, L, parameters));
}

double alpha0(double q1, double L, const Parameters& parameters) {
  return alpha0_from_ref(q1, L, parameters);
}

double energy_mev(double q1, double q2, double L,
                  const Parameters& parameters) {
  return energy_from_ref(q1, std::pow(10.0, q2), L, parameters);
}

}  // namespace sayram::coordinates::dipole
