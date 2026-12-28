#pragma once

#include "physics.h"

namespace sayram::coordinates {

// A = d(q1,q2)/d(x1,x2), evaluated at fixed shell. The source basis is chosen
// by the field module, e.g. (alpha0,log10 E) or (alpha0,p). q1 = alpha0_ref is
// independent of energy or momentum, so A12 = 0.
struct Jacobian {
  double A11 = 1.0;
  double A21 = 0.0;
  double A22 = 1.0;
};

// Symmetric 2x2 diffusion tensor. Its basis must match the input basis of
// the Jacobian passed to transform_D.
struct D {
  double D11 = 0.0;
  double D12 = 0.0;
  double D22 = 0.0;
};

// Transform Ds (tensor in the Jacobian's input basis) to (q1,q2):
// D^q = A Ds A^T.
D transform_D(const D& Ds, const Jacobian& A);

// Transform Gs (measure in the Jacobian's input basis) to (q1,q2):
// G_q = Gs / |det A|.
double transform_G(double Gs, const Jacobian& A);

// Bounce-averaged, momentum-normalized rates D_a0a0, D_a0p/p and D_pp/p^2,
// sampled at (alpha0,E). a0 is the equatorial pitch angle and p is computed
// from E. The explicit p powers distinguish these from dimensional
// coefficients.
struct DiffusionRates {
  double Da0a0 = 0.0;
  double Da0p_over_p = 0.0;
  double Dpp_over_p2 = 0.0;
};

// d log10(E) / dp, built from Sayram2D's d log(E)/dp helper.
double dlog10_energy_dp(
    double energy_mev,
    double rest_energy_mev = sayram::physics::electron_rest_energy_mev);

// Convert the p-normalized rate components D_a0a0, D_a0p/p and D_pp/p^2
// sampled at (alpha0,E) to the tensor in (alpha0,log10E), where
// log10E = log10(E/1 MeV). With r = p d(log10E)/dp, the output entries are the
// input entries multiplied by 1, r and r^2. Apply transform_D to map this
// tensor to (q1,q2).
D p_rates_to_log10_energy(
    const DiffusionRates& rates, double energy_mev,
    double rest_energy_mev = sayram::physics::electron_rest_energy_mev);

}  // namespace sayram::coordinates
