// Minimal Sayram application.
//
// This file is intentionally self-contained and hard-coded. It shows how to
// build the mesh, set boundary values, fill the coefficients, and run the
// radial / local 2D / radial Strang sequence.
//
//   df/dt = div(d grad f),   d = [[1, 0.8], [0.8, 1]] in (q1,q2),
//                                  d33 = 1 in q3,
//   f0 = exp(-y/0.02 - z/0.02) sin(pi x / 2),
//   x, y, z in [0,1], Dirichlet data as set below.

#include <chrono>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <iostream>
#include <numbers>
#include <string>
#include <vector>

#include "app/diagnostics.h"
#include "app/grid.h"
#include "app/io.h"
#include "solver2d/boundary_conditions.h"
#include "solver2d/equation.h"
#include "array3d.h"
#include "coefficients3d.h"
#include "mesh3d.h"
#include "radial_solver.h"
#include "solver2d/solver.h"

namespace {

double initial(double x, double y, double z) {
  return std::exp(-y / 0.02 - z / 0.02) * std::sin(0.5 * std::numbers::pi * x);
}

}  // namespace

int main() {
  using namespace sayram;
  using namespace sayram::app;

  // 1. Geometry: 20 x 20 cells in (q1,q2), 20 q3 nodes on [0,1]^3.
  constexpr std::size_t n1 = 20;
  constexpr std::size_t n2 = 20;
  constexpr std::size_t n3 = 20;
  constexpr double dt = 5.0e-6;
  constexpr std::size_t nsteps = 2000;

  std::vector<double> q1_edges = uniform_edges(0.0, 1.0, n1);
  std::vector<double> q2_edges = uniform_edges(0.0, 1.0, n2);
  std::vector<double> q3_nodes = uniform_grid(0.0, 1.0, n3);
  Mesh3D mesh(q1_edges, q2_edges, q3_nodes);

  // 2. Initialize f, including both fixed q3 Dirichlet planes. The lower
  // end uses the initial profile at q3 = 0. The upper end stays zero.
  Array3D<double> f(mesh.n1(), mesh.n2(), mesh.n3(), 0.0);
  for (std::size_t k = 0; k + 1 < mesh.n3(); ++k) {
    for (std::size_t j = 0; j < mesh.n2(); ++j) {
      for (std::size_t i = 0; i < mesh.n1(); ++i) {
        f(i, j, k) =
            initial(mesh.q1_center(i), mesh.q2_center(j), mesh.q3_node(k));
      }
    }
  }

  // 3. Constant coefficients. Both operators use the same G here.
  Coefficients3D coeffs3d(mesh);
  coeffs3d.G.fill(1.0);
  coeffs3d.D11.fill(1.0);
  coeffs3d.D12.fill(0.8);
  coeffs3d.D22.fill(1.0);
  coeffs3d.D33.fill(1.0);

  RadialSolver radial(mesh);  // Dirichlet at both q3 ends by default.
  sayram::solver2d::Solver local(mesh.mesh2d());
  std::vector<double> q2min(mesh.n1() + 1, 0.0);
  sayram::solver2d::BoundaryConditions bc;
  using sayram::Side2D;
  bc.set_dirichlet(Side2D::Q1Min, 0.0);
  bc.set_dirichlet(Side2D::Q1Max, 0.0);
  // q2min is the Q2Min boundary. bc keeps a non-owning view of this
  // vector, so later in-place updates are seen by the boundary descriptor.
  bc.set_dirichlet(Side2D::Q2Min, q2min);
  bc.set_dirichlet(Side2D::Q2Max, 0.0);

  // 4. Radial half step, local full step, radial half step.
  auto range = check_nonnegative(f);
  const auto start = std::chrono::steady_clock::now();
  for (std::size_t step = 1; step <= nsteps; ++step) {
    radial.solve(f, coeffs3d.G, coeffs3d.D33, 0.5 * dt);
    check_nonnegative(f);

    // The local loop updates only interior q3 planes. The two Dirichlet
    // end planes (k=0 and k=n3-1) are skipped and remain prescribed.
    for (std::size_t k = 1; k + 1 < mesh.n3(); ++k) {
      const double z = mesh.q3_node(k);
      // Update the q2min vertices in place, leaving both corners at zero.
      // bc's non-owning Q2Min view sees these updates; no rebinding is needed.
      for (std::size_t e = 1; e < mesh.n1(); ++e) {
        q2min[e] = initial(mesh.q1_edge(e), 0.0, z);
      }
      sayram::solver2d::Equation eq2d(
          coeffs3d.G.plane(k), coeffs3d.D11.plane(k), coeffs3d.D12.plane(k),
          coeffs3d.D22.plane(k), bc);
      auto fk = f.plane(k);
      local.solve(eq2d, fk, fk, dt);
    }
    check_nonnegative(f);

    radial.solve(f, coeffs3d.G, coeffs3d.D33, 0.5 * dt);
    range = check_nonnegative(f);

    if (step % 500 == 0 || step == nsteps) {
      const auto now = std::chrono::steady_clock::now();
      const double elapsed = std::chrono::duration<double>(now - start).count();
      std::cout << "step " << step << "/" << nsteps << "  t=" << step * dt
                << "  min=" << range.min << "  max=" << range.max
                << "  elapsed=" << elapsed << " s\n";
    }
  }

  // 5. Output: coordinates plus the final field, row-major in the file.
  const std::string out = "examples/output/basic3d/basic3d_data.h5";
  std::filesystem::create_directories("examples/output/basic3d");
  write_snapshot(out, q1_edges, q2_edges, q3_nodes, f, nsteps * dt, dt);

  std::cout << "wrote " << out << "\n"
            << "final min=" << range.min << "  max=" << range.max << "\n";
  return 0;
}
