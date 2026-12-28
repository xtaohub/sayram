// Small regression test for the radial Dirichlet / zero-flux boundary types.

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

#include "array3d.h"
#include "mesh3d.h"
#include "radial_solver.h"

namespace {

using sayram::Array3D;
using sayram::BCType;
using sayram::Mesh3D;
using sayram::RadialSolver;

Array3D<double> run(std::size_t n, BCType low, BCType high,
                    const std::vector<double>& initial, double dt, int steps) {
  std::vector<double> q1{0.0, 0.5, 1.0};
  std::vector<double> q2{0.0, 0.5, 1.0};
  std::vector<double> q3(n);
  for (std::size_t k = 0; k < n; ++k) {
    q3[k] = static_cast<double>(k) / static_cast<double>(n - 1);
  }
  Mesh3D mesh(q1, q2, q3);
  Array3D<double> f(1, 1, n, 0.0);
  Array3D<double> G(1, 1, n, 1.0);
  Array3D<double> d(1, 1, n, 1.0);
  for (std::size_t k = 0; k < n; ++k) f(0, 0, k) = initial[k];

  RadialSolver solver(mesh, low, high);
  for (int it = 0; it < steps; ++it) solver.solve(f, G, d, dt);
  return f;
}

double max_error(const Array3D<double>& f, const std::vector<double>& exact) {
  double e = 0.0;
  for (std::size_t k = 0; k < exact.size(); ++k) {
    e = std::max(e, std::abs(f(0, 0, k) - exact[k]));
  }
  return e;
}

double weighted_sum(const Array3D<double>& f) {
  const std::size_t n = f.extent3();
  double s = 0.0;
  for (std::size_t k = 0; k < n; ++k) {
    const double w = (k == 0 || k + 1 == n) ? 0.5 : 1.0;
    s += w * f(0, 0, k);
  }
  return s;
}

bool ok = true;

void check(bool condition, const char* message) {
  if (!condition) {
    std::cerr << "FAIL: " << message << "\n";
    ok = false;
  }
}

}  // namespace

int main() {
  {
    // Direct RadialSolver calls must reject non-finite inputs.
    Mesh3D mesh({0.0, 0.5, 1.0}, {0.0, 0.5, 1.0}, {0.0, 0.5, 1.0});
    Array3D<double> f(1, 1, 3, 1.0);
    Array3D<double> G(1, 1, 3, 1.0);
    Array3D<double> d(1, 1, 3, 1.0);
    RadialSolver solver(mesh);
    bool threw = false;
    try {
      solver.solve(f, G, d, std::numeric_limits<double>::quiet_NaN());
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    check(threw, "RadialSolver accepted a non-finite dt");

    threw = false;
    f(0, 0, 1) = std::numeric_limits<double>::quiet_NaN();
    try {
      solver.solve(f, G, d, 0.1);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    check(threw, "RadialSolver accepted a non-finite field value");

    f(0, 0, 1) = 1.0;
    G(0, 0, 1) = std::numeric_limits<double>::infinity();
    threw = false;
    try {
      solver.solve(f, G, d, 0.1);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    check(threw, "RadialSolver accepted infinite G");

    G(0, 0, 1) = 1.0;
    d(0, 0, 1) = std::numeric_limits<double>::infinity();
    threw = false;
    try {
      solver.solve(f, G, d, 0.1);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    check(threw, "RadialSolver accepted infinite d33");

    threw = false;
    try {
      Array3D<double> too_large(
          std::numeric_limits<std::size_t>::max(), 2, 2);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    check(threw, "Array3D accepted an overflowing extent product");
  }
  {
    Mesh3D mesh({0.0, 0.5, 1.0}, {0.0, 0.5, 1.0}, {0.0, 0.5, 1.0});
    RadialSolver default_solver(mesh);
    check(default_solver.low_boundary() == BCType::Dirichlet,
          "default low radial boundary is Dirichlet");
    check(default_solver.high_boundary() == BCType::Dirichlet,
          "default high radial boundary is Dirichlet");
  }

  const std::vector<double> linear{0.0, 1.0, 2.0, 3.0, 4.0};
  const std::vector<double> one(5, 1.0);
  const std::vector<double> bump{0.0, 1.0, 2.0, 1.0, 0.0};

  // a linear profile is steady with Dirichlet ends.
  const auto d = run(5, BCType::Dirichlet, BCType::Dirichlet, linear, 0.1, 10);
  check(max_error(d, linear) < 1e-12, "Dirichlet linear profile is steady");

  // a constant is steady with zero-flux ends, even at a huge dt.
  const auto z = run(5, BCType::ZeroFlux, BCType::ZeroFlux, one, 1.0e3, 20);
  check(max_error(z, one) < 1e-9, "zero-flux constant profile is steady");

  // Zero-flux ends conserve the trapezoidal-weighted integral and positivity.
  const auto zc = run(5, BCType::ZeroFlux, BCType::ZeroFlux, bump, 0.1, 50);
  const double before = weighted_sum(zc);
  check(std::abs(before - 4.0) < 1e-10,
        "zero-flux weighted integral is conserved");
  check(*std::min_element(zc.data(), zc.data() + zc.size()) >= 0.0,
        "zero-flux remains nonnegative");

  // Mixed ends: the Dirichlet node is fixed; the zero-flux node evolves.
  const auto mixed_low = run(5, BCType::Dirichlet, BCType::ZeroFlux,
                             {0.0, 1.0, 1.0, 1.0, 1.0}, 0.1, 10);
  check(std::abs(mixed_low(0, 0, 0)) < 1e-14, "low Dirichlet node is fixed");
  check(mixed_low(0, 0, 4) > 0.0 && mixed_low(0, 0, 4) < 1.0,
        "high zero-flux node evolves");

  const auto mixed_high =
      run(5, BCType::ZeroFlux, BCType::Dirichlet, bump, 0.1, 10);
  check(std::abs(mixed_high(0, 0, 4)) < 1e-14, "high Dirichlet node is fixed");
  check(mixed_high(0, 0, 0) > 0.0, "low zero-flux node evolves");

  // A uniform radial loss decays the zero-flux solution as
  // (1 + dt*inv_tau_L)^(-steps), independent of the node widths.
  {
    Mesh3D mesh({0.0, 0.5, 1.0}, {0.0, 0.5, 1.0}, {0.0, 0.25, 0.5, 0.75, 1.0});
    Array3D<double> f(1, 1, 5, 1.0);
    Array3D<double> G(1, 1, 5, 1.0);
    Array3D<double> d33(1, 1, 5, 0.0);
    Array3D<double> inv_tau_L(1, 1, 5, 1.0);
    RadialSolver solver(mesh, BCType::ZeroFlux, BCType::ZeroFlux);
    for (int it = 0; it < 10; ++it) {
      solver.solve(f, G, d33, 0.1, inv_tau_L);
    }
    const double exact = std::pow(1.1, -10.0);
    check(max_error(f, std::vector<double>(5, exact)) < 1e-12,
          "uniform radial loss decays correctly");
  }

  // Negative radial loss is rejected.
  {
    Mesh3D mesh({0.0, 1.0}, {0.0, 1.0}, {0.0, 0.5, 1.0});
    Array3D<double> f(1, 1, 3, 1.0);
    Array3D<double> G(1, 1, 3, 1.0);
    Array3D<double> d33(1, 1, 3, 1.0);
    Array3D<double> inv_tau_L(1, 1, 3, -1.0);
    RadialSolver solver(mesh);
    bool threw = false;
    try {
      solver.solve(f, G, d33, 0.1, inv_tau_L);
    } catch (const std::invalid_argument&) {
      threw = true;
    }
    check(threw, "negative inv_tau_L is rejected");
  }

  // The minimal n=2 mesh still works with zero-flux ends.
  const auto two =
      run(2, BCType::ZeroFlux, BCType::ZeroFlux, {1.0, 1.0}, 1.0e3, 10);
  check(max_error(two, {1.0, 1.0}) < 1e-9,
        "two-node zero-flux constant is steady");

  if (ok) std::cout << "radial boundary tests passed\n";
  return ok ? 0 : 1;
}
