#pragma once

#include <cstddef>
#include <vector>

#include "array3d.h"
#include "bc_type.h"
#include "mesh3d.h"

namespace sayram {

// Implicit (backward Euler) 1D radial diffusion on the q3 nodes.
//
// Both ends default to Dirichlet. A Dirichlet end keeps its prescribed value
// in f, and a zero-flux end is advanced as an unknown. Interior nodes use the
// full central spacing, while end nodes use half the adjacent spacing.
// See Appendix A of docs/numerical_design.md.
//
// An optional inv_tau_L field adds the radial loss -f*inv_tau_L. It must be
// finite and nonnegative and must use the same inverse-time unit as dt. The
// term enters the diagonal as G*width*inv_tau_L, so the M-matrix structure and
// positivity are preserved. Without this field the solver is pure diffusion.

class RadialSolver {
 public:
  explicit RadialSolver(const Mesh3D& mesh,
                        BCType low_boundary = BCType::Dirichlet,
                        BCType high_boundary = BCType::Dirichlet);

  BCType low_boundary() const noexcept { return low_bc_; }
  BCType high_boundary() const noexcept { return high_bc_; }

  // Radial diffusion only.
  void solve(Array3D<double>& f, const Array3D<double>& G,
             const Array3D<double>& d33, double dt);

  // Radial diffusion plus a radial loss term -f * inv_tau_L.
  void solve(Array3D<double>& f, const Array3D<double>& G,
             const Array3D<double>& d33, double dt,
             const Array3D<double>& inv_tau_L);

  // Solve only the columns j in [j_begin, j_end). Each instance owns its
  // scratch arrays, so different ranges can be solved concurrently by
  // different RadialSolver instances.
  void solve(Array3D<double>& f, const Array3D<double>& G,
             const Array3D<double>& d33, double dt, std::size_t j_begin,
             std::size_t j_end);
  void solve(Array3D<double>& f, const Array3D<double>& G,
             const Array3D<double>& d33, double dt, std::size_t j_begin,
             std::size_t j_end, const Array3D<double>& inv_tau_L);

 private:
  void solve_impl(Array3D<double>& f, const Array3D<double>& G,
                  const Array3D<double>& d33, double dt, std::size_t j_begin,
                  std::size_t j_end, const Array3D<double>* inv_tau_L);

  const Mesh3D& mesh_;
  const BCType low_bc_;
  const BCType high_bc_;

  // Thomas workspace (see docs/numerical_design.md, Appendix A.5):
  //   a_, b_, c_ = subdiagonal, diagonal, superdiagonal
  //   r_ = right-hand side, x_ = solution
  //   cp_, dp_ = modified superdiagonal and modified right-hand side
  std::vector<double> tface_;
  std::vector<double> a_;
  std::vector<double> b_;
  std::vector<double> c_;
  std::vector<double> r_;
  std::vector<double> x_;
  std::vector<double> cp_;
  std::vector<double> dp_;
};

}  // namespace sayram
