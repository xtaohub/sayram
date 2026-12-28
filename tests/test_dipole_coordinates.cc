#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <iostream>
#include <stdexcept>

#include "coordinates/dipole.h"

namespace dipole = sayram::coordinates::dipole;

namespace {
using namespace dipole;

void require(bool condition, const char* message) {
  if (!condition) throw std::runtime_error(message);
}

double self_test() {
  double worst = 0.0;
  auto check = [&](double got, double want, double tol, const char* name) {
    const double err = std::abs(got - want);
    worst = std::max(worst, err);
    if (err > tol) {
      throw std::runtime_error(
          std::string("Reference-invariant self-test failed: ") + name +
          " got " + std::to_string(got) + " want " + std::to_string(want));
    }
  };

  require(std::isfinite(h_of_y(0.0)) && h_of_y(0.0) > 0.0,
          "h(0) must be a positive finite capped value");
  require(std::isfinite(K_of_alpha0(0.0, 2.0)) &&
              K_of_alpha0(0.0, 2.0) > 0.0,
          "K(0) must be a positive finite capped value");

  const double a45 = 0.25 * std::numbers::pi;
  check(180.0 / std::numbers::pi * q1(a45, 2.0), 38.6508, 2e-3,
        "q1(45,2)");
  check(180.0 / std::numbers::pi * q1(a45, 7.0), 48.3972, 2e-3,
        "q1(45,7)");
  check(q2(a45, 1.0, 2.0), -0.725978, 2e-5, "q2(45,1,2)");
  check(q2(a45, 1.0, 7.0), 0.331986, 2e-5, "q2(45,1,7)");
  check(jacobian(a45, 1.0, 2.0).A11, 1.009514, 1e-4, "A11(45,2)");
  check(jacobian(a45, 1.0, 7.0).A11, 0.978320, 1e-4, "A11(45,7)");
  check(jacobian(a45, 1.0, Parameters{}.Lref).A11, 1.0, 1e-6,
        "A11 at Parameters{}.Lref");
  check(jacobian(a45, 1.0, Parameters{}.Lref).A21, 0.0, 1e-6,
        "A21 at Parameters{}.Lref");
  check(jacobian(a45, 1.0, Parameters{}.Lref).A22, 1.0, 1e-6,
        "A22 at Parameters{}.Lref");

  // Round trip through the full map at L = 2 and 7.
  for (double L : {2.0, 7.0}) {
    const double q1_coord = q1(a45, L);
    const double q2_coord = q2(a45, 1.0, L);
    const double alpha0_value = alpha0(q1_coord, L);
    const double e = energy_mev(q1_coord, q2_coord, L);
    check(180.0 / std::numbers::pi * alpha0_value, 45.0, 1e-4,
          "alpha0 round trip");
    check(e, 1.0, 1e-6, "e round trip");
  }
  return worst;
}

void close(double got, double want, double tol, const char* label) {
  if (!std::isfinite(got) || !std::isfinite(want) ||
      std::abs(got - want) > tol * std::max(1e-12, std::abs(want))) {
    std::cerr << label << ": got " << got << ", want " << want << '\n';
    throw std::runtime_error(label);
  }
}
}  // namespace

int main() try {
  self_test();
  double worst_a11 = 0.0;
  double worst_a21 = 0.0;
  double worst_a22 = 0.0;

  for (double L : {2.5, 4.25, 4.5, 6.0}) {
    for (double q2 : {-0.25, 0.3, 0.8}) {
      const double e = dipole::energy_from_ref(0.0, std::pow(10.0, q2), L);
      close(e, dipole::energy_from_ref(1e-8, std::pow(10.0, q2), L), 1e-8,
            "zero-angle energy limit");
      close(std::log10(dipole::energy_ref(0.0, e, L)), q2, 1e-10,
            "zero-angle energy round trip");
    }

    for (double degrees : {0.5625, 5.0, 30.0, 60.0, 81.0, 88.0, 89.4375}) {
      const double q1 = degrees * std::numbers::pi / 180.0;
      const double q2 = 0.3;
      const double a = dipole::alpha0_from_ref(q1, L);
      const double e = dipole::energy_from_ref(q1, std::pow(10.0, q2), L);
      const sayram::coordinates::Jacobian jacobian = dipole::jacobian(a, e, L);

      // a must be the finite-difference Jacobian of the q map.
      const double da = 2e-6;
      const double dl = 2e-6;
      const double a11 =
          (dipole::alpha0_ref(a + da, L) - dipole::alpha0_ref(a - da, L)) /
          (2 * da);
      const double a21 = (std::log10(dipole::energy_ref(a + da, e, L)) -
                          std::log10(dipole::energy_ref(a - da, e, L))) /
                         (2 * da);
      const double a22 =
          (std::log10(dipole::energy_ref(a, e * std::exp(dl), L)) -
           std::log10(dipole::energy_ref(a, e * std::exp(-dl), L))) /
          (2 * dl) * std::numbers::ln10;
      const double a11err = std::abs(jacobian.A11 / a11 - 1.0);
      const double a21err =
          std::abs(jacobian.A21 - a21) / std::max(0.02, std::abs(a21));
      const double a22err = std::abs(jacobian.A22 / a22 - 1.0);
      if (!(a11err < 2e-5 && a21err < 2e-5 && a22err < 2e-5)) {
        std::cerr << "a mismatch at L=" << L << " q1=" << degrees << ": "
                  << a11err << ' ' << a21err << ' ' << a22err << '\n';
        throw std::runtime_error("a Jacobian");
      }
      worst_a11 = std::max(worst_a11, a11err);
      worst_a21 = std::max(worst_a21, a21err);
      worst_a22 = std::max(worst_a22, a22err);
    }
  }
  // Physical reference values retain their units; only the solver's q2 is
  // logarithmic. At the reference shell the map is exactly the identity.
  const dipole::Parameters defaults;
  close(dipole::alpha0_ref(0.7, defaults.Lref), 0.7, 1e-14,
        "reference angle in radians");
  close(dipole::energy_ref(0.7, 2.3, defaults.Lref), 2.3, 1e-14,
        "reference energy in MeV");
  for (double L : {2.0, 4.5, 7.0}) {
    const double alpha0_ref = dipole::alpha0_ref(0.7, L);
    const double energy_ref = dipole::energy_ref(0.7, 2.3, L);
    close(dipole::alpha0_from_ref(alpha0_ref, L), 0.7, 2e-9,
          "physical reference-angle round trip");
    close(dipole::energy_from_ref(alpha0_ref, energy_ref, L), 2.3, 2e-9,
          "physical reference-energy round trip");
  }

  // The same dipole map must work with another field strength, reference
  // shell, and rest energy; no Earth-specific model is needed by the core.
  const dipole::Parameters parameters{12.0, 4.28, 0.938};
  for (double L : {7.0, 12.0, 18.0}) {
    for (double alpha0 : {0.0, 0.1, 0.7, 1.4}) {
      const double energy = 2.3;
      const double q1 = dipole::alpha0_ref(alpha0, L, parameters);
      const double q2 =
          std::log10(dipole::energy_ref(alpha0, energy, L, parameters));
      close(dipole::alpha0_from_ref(q1, L, parameters), alpha0, 2e-9,
            "parameterized angle round trip");
      close(dipole::energy_from_ref(q1, std::pow(10.0, q2), L, parameters),
            energy, 2e-9, "parameterized energy round trip");
      if (alpha0 > 0.0) {
        const auto a = dipole::jacobian(alpha0, energy, L, parameters);
        const double da = 2e-6;
        const double fd11 = (dipole::alpha0_ref(alpha0 + da, L, parameters) -
                             dipole::alpha0_ref(alpha0 - da, L, parameters)) /
                            (2 * da);
        const double fd21 = (std::log10(dipole::energy_ref(alpha0 + da, energy,
                                                           L, parameters)) -
                             std::log10(dipole::energy_ref(alpha0 - da, energy,
                                                           L, parameters))) /
                            (2 * da);
        const double fd22 =
            (std::log10(dipole::energy_ref(alpha0, energy * std::exp(da), L,
                                           parameters)) -
             std::log10(dipole::energy_ref(alpha0, energy * std::exp(-da), L,
                                           parameters))) /
            (2 * da) * std::numbers::ln10;
        close(a.A11, fd11, 2e-5, "parameterized Jacobian 11");
        if (L != parameters.Lref) {
          close(a.A21, fd21, 2e-5, "parameterized Jacobian 21");
        }
        close(a.A22, fd22, 2e-5, "parameterized Jacobian 22");
      }
    }
  }

  for (double alpha0 : {0.0, std::numbers::pi / 2}) {
    bool rejected = false;
    try {
      (void)dipole::jacobian(alpha0, 1.0, 3.0);
    } catch (const std::invalid_argument&) {
      rejected = true;
    }
    if (!rejected) throw std::runtime_error("singular Jacobian not rejected");
  }

  std::cout << "dipole coordinate checks passed; a errors " << worst_a11 << ' '
            << worst_a21 << ' ' << worst_a22 << '\n';
} catch (const std::exception& e) {
  std::cerr << "reference-invariant coordinate check failed: " << e.what()
            << '\n';
  return 1;
}
