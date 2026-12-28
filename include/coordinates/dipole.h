#pragma once

#include "coordinates/coordinate_transform.h"
#include "physics.h"

namespace sayram::coordinates::dipole {

// Dipole magnetic-field model.
//
// This module supplies the field-dependent part of the coordinate map:
// q1 = alpha0_ref, q2 = log10(energy_ref / 1 MeV), q3 = L, together with the
// adiabatic invariants, inverse maps, Jacobians and physical phase-space
// measure. It does not transform D to (q1,q2); the tensor algebra lives in
// coordinate_transform. Pass the returned Jacobian A and input G to
// coordinates::transform_D / transform_G. G_q_from_alpha0_energy is a
// convenience wrapper that delegates the measure transform to transform_G.
//
// A different field supplies a sibling module with the same physical
// map/Jacobian contract.
//
// Angles are radians, energies MeV, fields gauss, lengths planetary radii.
// Natural units are used for the magnetic-moment conversion: momenta are in
// MeV/c and rest_energy_mev is E0 = m c^2. The relations
//   mu = c^2 p_perp^2 / (2 E0 B),
//   p^2 = 2 E0 B mu / (c^2 sin^2 alpha0)
// are evaluated with c = 1, including in the physics momentum/kinetic-energy
// helpers.
// Pitch-angle convention:
//   alpha0      = equatorial pitch angle at shell L;
//   alpha0_ref  = q1, equatorial pitch angle mapped to the reference shell.
// K = sqrt(B0/L) h(sin(alpha0)) is the full-bounce adiabatic invariant.

// Value object for the magnetic-field and particle configuration. Its fields
// are public so an application can select another reference shell, equatorial
// field B0, or rest energy before passing the object to any map/Jacobian call.
// The functions only read it and never mutate it.
struct Parameters {
  double Lref = 4.5;
  double B0 = 0.31;  // equatorial surface field, gauss
  double rest_energy_mev = sayram::physics::electron_rest_energy_mev;
};

// Universal h(y) = Y(y)/y and its inverse. Here h is the value of the
// normalized bounce integral, not a separate invariant. Mathematically h
// decreases from infinity at y = 0 to zero at y = 1; the tabulated
// implementation caps y at its smallest tabulated value, about 1e-6, so h(0)
// and K_of_alpha0(0) return a large finite value rather than infinity.
// y_of_h(h) returns the corresponding y = sin(alpha0).
double h_of_y(double y);
double y_of_h(double h);

// K in gauss^1/2 planetary radii and its inverse at a fixed shell. alpha0 is
// the equatorial pitch angle. K = sqrt(B0/L) h(y), so h = K sqrt(L/B0).
double K_of_alpha0(double alpha0, double L, const Parameters& parameters = {});
double alpha0_of_K(double K, double L, const Parameters& parameters = {});

// Physical reference-shell values and their inverses: angles in radians,
// energies in MeV. These functions do not take or return logarithmic energy.
// alpha0_ref is q1; alpha0 is the equatorial pitch angle at the current L.
// The reference values preserve the first and second adiabatic invariants.
double alpha0_ref(double alpha0, double L, const Parameters& parameters = {});
double alpha0_from_ref(double alpha0_ref_rad, double L,
                       const Parameters& parameters = {});
double energy_ref(double alpha0, double energy_mev, double L,
                  const Parameters& parameters = {});
double energy_from_ref(double alpha0_ref_rad, double energy_ref_mev, double L,
                       const Parameters& parameters = {});

// Simplified public coordinate API. These are the same maps as the
// reference-shell functions above:
//
//   q1(alpha0,L)        = alpha0_ref(alpha0,L)
//   q2(alpha0,E,L)      = log10(energy_ref(alpha0,E,L))
//   alpha0(q1,L)        = alpha0_from_ref(q1,L)
//   energy_mev(q1,q2,L) = energy_from_ref(q1, 10^q2, L)
double q1(double alpha0, double L, const Parameters& parameters = {});
double q2(double alpha0, double energy_mev, double L,
          const Parameters& parameters = {});
double alpha0(double q1, double L, const Parameters& parameters = {});
double energy_mev(double q1, double q2, double L,
                  const Parameters& parameters = {});

// dK/dalpha0 at fixed L, per radian.
double dK_dalpha0(double alpha0, double L, const Parameters& parameters = {});

// A = d(q1,q2)/d(alpha0, log10 E), with equatorial alpha0 and A12 = 0. Away
// from the reference shell, the tabulated Jacobian requires 0 < alpha0 < pi/2
// and throws at singular endpoints. Scalar maps include the zero-angle limit.
Jacobian jacobian(double alpha0, double energy_mev, double L,
                  const Parameters& parameters = {});

// Full dipole phase-space measure in q-space, using a physical point and a
// previously computed Jacobian d(q1,q2)/d(alpha0,log10 E).
double G_q_from_alpha0_energy(double alpha0, double energy_mev, double L,
                              const Jacobian& A,
                              const Parameters& parameters = {});

}  // namespace sayram::coordinates::dipole
