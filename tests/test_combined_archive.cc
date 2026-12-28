#include "array2d.h"
#include "array3d.h"
#include "coordinates/dipole.h"
#include "mesh2d.h"
#include "mesh3d.h"
#include "radial_solver.h"
#include "solver2d/boundary_conditions.h"
#include "solver2d/equation.h"
#include "solver2d/solver.h"

int main() {
  sayram::Mesh2D mesh2d({0.0, 1.0}, {0.0, 1.0});
  sayram::Array2D<double> G(1, 1, 1.0);
  sayram::Array2D<double> D11(1, 1, 1.0);
  sayram::Array2D<double> D12(1, 1, 0.0);
  sayram::Array2D<double> D22(1, 1, 1.0);
  sayram::solver2d::BoundaryConditions bc;
  bc.set_zero_flux(sayram::Side2D::Q1Min);
  bc.set_zero_flux(sayram::Side2D::Q1Max);
  bc.set_zero_flux(sayram::Side2D::Q2Min);
  bc.set_zero_flux(sayram::Side2D::Q2Max);
  sayram::solver2d::Equation equation(G.view(), D11.view(), D12.view(),
                                      D22.view(), bc);
  sayram::solver2d::Solver solver2d(mesh2d);
  (void)equation;

  sayram::Mesh3D mesh3d({0.0, 1.0}, {0.0, 1.0}, {0.0, 0.5, 1.0});
  sayram::RadialSolver radial(mesh3d);
  (void)solver2d;
  (void)radial;

  const auto jacobian = sayram::coordinates::dipole::jacobian(0.7, 1.0, 4.25);
  return jacobian.A11 > 0.0 ? 0 : 1;
}
