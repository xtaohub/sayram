#include "radial_solver.h"

#include <cmath>
#include <stdexcept>

namespace sayram {

RadialSolver::RadialSolver(const Mesh3D& mesh, BCType low_boundary,
                           BCType high_boundary)
    : mesh_(mesh), low_bc_(low_boundary), high_bc_(high_boundary) {
  const std::size_t n = mesh_.n3();
  tface_.resize(n > 1 ? n - 1 : 0);
  a_.resize(n);
  b_.resize(n);
  c_.resize(n);
  r_.resize(n);
  x_.resize(n);
  cp_.resize(n);
  dp_.resize(n);
}

void RadialSolver::solve(Array3D<double>& f, const Array3D<double>& G,
                         const Array3D<double>& d33, double dt) {
  solve_impl(f, G, d33, dt, 0, f.extent2(), nullptr);
}

void RadialSolver::solve(Array3D<double>& f, const Array3D<double>& G,
                         const Array3D<double>& d33, double dt,
                         const Array3D<double>& inv_tau_L) {
  solve_impl(f, G, d33, dt, 0, f.extent2(), &inv_tau_L);
}

void RadialSolver::solve(Array3D<double>& f, const Array3D<double>& G,
                         const Array3D<double>& d33, double dt,
                         std::size_t j_begin, std::size_t j_end) {
  solve_impl(f, G, d33, dt, j_begin, j_end, nullptr);
}

void RadialSolver::solve(Array3D<double>& f, const Array3D<double>& G,
                         const Array3D<double>& d33, double dt,
                         std::size_t j_begin, std::size_t j_end,
                         const Array3D<double>& inv_tau_L) {
  solve_impl(f, G, d33, dt, j_begin, j_end, &inv_tau_L);
}

void RadialSolver::solve_impl(Array3D<double>& f, const Array3D<double>& G,
                              const Array3D<double>& d33, double dt,
                              std::size_t j_begin, std::size_t j_end,
                              const Array3D<double>* inv_tau_L) {
  if (!(dt > 0.0) || !std::isfinite(dt)) {
    throw std::invalid_argument(
        "RadialSolver: dt must be positive and finite");
  }
  if (f.extent1() != G.extent1() || f.extent2() != G.extent2() ||
      f.extent3() != G.extent3() || f.extent1() != d33.extent1() ||
      f.extent2() != d33.extent2() || f.extent3() != d33.extent3()) {
    throw std::invalid_argument("RadialSolver: field extents do not match");
  }
  if (f.extent3() != mesh_.n3()) {
    throw std::invalid_argument("RadialSolver: field does not match the mesh");
  }
  if (inv_tau_L != nullptr && (f.extent1() != inv_tau_L->extent1() ||
                               f.extent2() != inv_tau_L->extent2() ||
                               f.extent3() != inv_tau_L->extent3())) {
    throw std::invalid_argument(
        "RadialSolver: inv_tau_L extents do not match the field");
  }
  if (j_begin > j_end || j_end > f.extent2()) {
    throw std::invalid_argument("RadialSolver: invalid column range");
  }

  const std::size_t n3 = mesh_.n3();
  if (n3 < 2) return;

  const bool low_dirichlet = low_bc_ == BCType::Dirichlet;
  const bool high_dirichlet = high_bc_ == BCType::Dirichlet;
  const std::size_t first = low_dirichlet ? 1 : 0;
  const std::size_t last = high_dirichlet ? n3 - 2 : n3 - 1;
  if (first > last) return;  // both ends Dirichlet and no interior nodes

  const std::size_t n = last - first + 1;

  for (std::size_t j = j_begin; j < j_end; ++j) {
    for (std::size_t i = 0; i < f.extent1(); ++i) {
      auto fcol = f.column(i, j);
      auto gcol = G.column(i, j);
      auto dcol = d33.column(i, j);

      for (std::size_t k = 0; k < n3; ++k) {
        if (!std::isfinite(fcol(k)) || fcol(k) < 0.0) {
          throw std::invalid_argument(
              "RadialSolver: field values must be finite and nonnegative");
        }
      }

      // G and d33 are needed at every node, including a fixed Dirichlet end
      // whose coefficients still enter the adjacent radial interval.
      for (std::size_t k = 0; k < n3; ++k) {
        const double g = gcol(k);
        const double d = dcol(k);
        if (!std::isfinite(g) || !(g > 0.0) || !std::isfinite(d) ||
            !(d >= 0.0) || !std::isfinite(g * d)) {
          throw std::invalid_argument(
              "RadialSolver: G must be positive and finite, and d33 finite, "
              "nonnegative, and finite when multiplied by G");
        }
        if (inv_tau_L != nullptr) {
          const double loss = (*inv_tau_L)(i, j, k);
          if (!std::isfinite(loss) || loss < 0.0) {
            throw std::invalid_argument(
                "RadialSolver: inv_tau_L must be finite and nonnegative");
          }
        }
      }

      // Face transmissibility T(f) between nodes f and f+1.
      for (std::size_t m = 0; m + 1 < n3; ++m) {
        const double kappa0 = gcol(m) * dcol(m);
        const double kappa1 = gcol(m + 1) * dcol(m + 1);
        const double average_kappa = 0.5 * (kappa0 + kappa1);
        if (!std::isfinite(average_kappa)) {
          throw std::invalid_argument(
              "RadialSolver: coefficient product overflowed");
        }
        tface_[m] = average_kappa / mesh_.dq3(m);
      }

      for (std::size_t q = 0; q < n; ++q) {
        const std::size_t k = first + q;
        const double gk = gcol(k);

        // Node-centred control width; dq3(k) is the face spacing.
        const double alpha = mesh_.radial_width(k);

        const double fk = fcol(k);
        const double weight = gk * alpha / dt;

        double diag = weight;
        double lower = 0.0;
        double upper = 0.0;
        double rhs = weight * fk;

        if (inv_tau_L != nullptr) {
          diag += gk * alpha * (*inv_tau_L)(i, j, k);
        }

        // Left face. a Dirichlet end is eliminated into the diagonal and
        // right-hand side; otherwise the neighbour is an unknown, including a
        // zero-flux end node.
        if (k > 0) {
          const double t = tface_[k - 1];
          diag += t;
          if (k == 1 && low_dirichlet) {
            rhs += t * fcol(0);
          } else {
            lower = -t;
          }
        }

        // Right face, analogous to the left.
        if (k + 1 < n3) {
          const double t = tface_[k];
          diag += t;
          if (k + 1 == n3 - 1 && high_dirichlet) {
            rhs += t * fcol(n3 - 1);
          } else {
            upper = -t;
          }
        }

        a_[q] = lower;
        b_[q] = diag;
        c_[q] = upper;
        r_[q] = rhs;
      }

      // Thomas algorithm (no pivoting; the matrix is strictly diagonally
      // dominant because the mass term is positive).
      cp_[0] = c_[0] / b_[0];
      dp_[0] = r_[0] / b_[0];
      for (std::size_t q = 1; q < n; ++q) {
        const double denom = b_[q] - a_[q] * cp_[q - 1];
        cp_[q] = (q + 1 < n) ? c_[q] / denom : 0.0;
        dp_[q] = (r_[q] - a_[q] * dp_[q - 1]) / denom;
      }
      x_[n - 1] = dp_[n - 1];
      for (std::size_t q = n - 1; q-- > 0;) {
        x_[q] = dp_[q] - cp_[q] * x_[q + 1];
      }

      for (std::size_t q = 0; q < n; ++q) {
        fcol(first + q) = x_[q];
      }
    }
  }
}

}  // namespace sayram
