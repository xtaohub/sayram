# Reference-shell coordinates

Sayram uses the reference-shell coordinates

$$
q_1=\alpha_{0,\rm ref},\qquad
q_2=\log_{10}\!\left(\frac{E_{\rm ref}}{1\,{\rm MeV}}\right),
\qquad q_3=L.
$$

The default reference shell is:

$$
L_{\rm ref}=4.5.
$$

## What the coordinates mean

At a physical shell $L$, a particle is described by:

- its equatorial pitch angle $\alpha_0$;
- its kinetic energy $E$.

Sayram maps that point to the reference shell:

$$
(\alpha_0,E,L)
\longrightarrow
(\alpha_{0,\rm ref},E_{\rm ref}).
$$

The first two solver coordinates are then:

```text
q1 = alpha0_ref
q2 = log10(E_ref / 1 MeV)
```

The radial coordinate is the shell itself:

```text
q3 = L
```

The reference-shell map is constructed so that the local and radial diffusion
operators use the same coordinate system. No interpolation between a
pitch-angle/energy representation and a radial representation is required.

## Why use reference-shell coordinates?

The reference-shell map removes much of the shell dependence of the local
pitch-angle and energy grid:

- `q1 = alpha0_ref` is independent of energy or momentum;
- `q2` is logarithmic in reference-shell energy, which resolves the
  order-of-magnitude range of radiation-belt energies;
- the same `(q1,q2)` mesh can be used on every `L` shell;
- the local 2D operator and radial operator share the same phase-space
  representation.

Compared with using $(\mu,K)$ coordinates directly, this generally gives more
uniform cell coverage in the invariant quantities. It also avoids remapping or
interpolating the local field between different $(\alpha_0,E)$ grids as the
shell changes, because every shell uses the same $(q_1,q_2)$ mesh. Radial
coefficient interpolation in $L$ is a separate model/input concern.

## API

The coordinate API is in:

```cpp
#include <coordinates/dipole.h>
#include <coordinates/coordinate_transform.h>

namespace dipole = sayram::coordinates::dipole;
namespace coords = sayram::coordinates;
```

Angles are radians, energies are MeV, magnetic fields are gauss, and lengths
are in planetary radii.

### Configure the field model

```cpp
dipole::Parameters parameters;
parameters.Lref = 4.5;
parameters.B0 = 0.31;  // equatorial surface field, gauss
parameters.rest_energy_mev = 0.511875;
```

The defaults provide these same values. Pass the same parameter object to all
coordinate and Jacobian calls for a given model.

### Physical coordinates to solver coordinates

Given an equatorial pitch angle `alpha0` and kinetic energy `energy_mev` at
shell `L`:

```cpp
const double q1 = dipole::q1(alpha0, L, parameters);
const double q2 = dipole::q2(alpha0, energy_mev, L, parameters);
```

### Solver coordinates to physical coordinates

```cpp
const double alpha0 = dipole::alpha0(q1, L, parameters);
const double energy_mev = dipole::energy_mev(q1, q2, L, parameters);
```

The lower-level reference-shell functions remain available when physical
reference-shell values are needed:

```cpp
dipole::alpha0_ref(alpha0, L, parameters);
dipole::energy_ref(alpha0, energy_mev, L, parameters);
dipole::alpha0_from_ref(q1, L, parameters);
dipole::energy_from_ref(q1, energy_ref_mev, L, parameters);
```

### Jacobian

The fixed-shell Jacobian is:

```cpp
const coords::Jacobian A =
    dipole::jacobian(alpha0, energy_mev, L, parameters);
```

`A` is the Jacobian of `(q1,q2)` with respect to
`(alpha0, log10(E))`:

$$
A =
\frac{\partial(q_1,q_2)}
     {\partial(\alpha_0,\log_{10}E)}.
$$

Because $q_1$ is independent of energy, $A_{12}=0$.

Away from the reference shell, `jacobian()` requires an interior pitch angle:

```text
0 < alpha0 < pi/2
```

and rejects singular endpoints. The scalar coordinate maps include the
zero-angle limit through a dedicated small-angle branch.

The lower-level `h_of_y` and `K_of_alpha0` helpers have their own endpoint
behavior. Mathematically `h` and `K` diverge as `alpha0 -> 0`, but the
tabulated implementation caps the argument at its smallest tabulated value,
`sin(alpha0) ~= 1e-6`. Consequently `h(0)` and `K(0)` return a large finite
value rather than infinity. The higher-level coordinate maps avoid relying on
this capped value at zero pitch by switching to a small-angle branch.

## Transforming diffusion coefficients

The normal application input is the bounce-averaged, momentum-normalized rate
set sampled at a physical point `(alpha0, E, L)`:

```text
Da0a0
Da0p_over_p
Dpp_over_p2
```

Convert that set to the tensor in `(alpha0, log10 E)`:

```cpp
const coords::DiffusionRates rates = ...;
const coords::D D_alpha_loge =
    coords::p_rates_to_log10_energy(rates, energy_mev);
```

`p_rates_to_log10_energy` uses:

```text
r = p d(log10 E)/dp
```

and multiplies the tensor components by `1`, `r`, and `r^2`.

Then transform the tensor to `(q1,q2)` with the shell Jacobian:

```cpp
const coords::D D_q = coords::transform_D(D_alpha_loge, A);
```

The tensor rule is:

$$
D^q = A\,D\,A^{\mathsf T}.
$$

`transform_D` is a lower-level operation for callers that already have a tensor
in `(alpha0, log10 E)`. Most Sayram cases should start from the
momentum-normalized rates above.

## Transforming the phase-space measure

Given a measure `G_source` in the Jacobian input basis, use:

```cpp
const double G_q = coords::transform_G(G_source, A);
```

The rule is:

$$
G_q = \frac{G_{\rm source}}{|\det A|}.
$$

For the dipole model, there is a convenience function that computes the full
measure at a physical point:

```cpp
const double G_q = dipole::G_q_from_alpha0_energy(
    alpha0, energy_mev, L, A, parameters);
```

## What is not transformed

The fixed-shell conversion transforms only the local 2×2 tensor and the
phase-space measure:

- `D11`, `D12`, `D22` are transformed;
- `D33` is not transformed because it belongs to the radial operator;

## Relationship to the mesh

`Mesh3D` stores the `(q1,q2)` mesh described by `Mesh2D` and the radial `q3`
nodes. A typical setup is:

```text
q1 edges: alpha0_ref, usually in radians
q2 edges: log10(E_ref / 1 MeV)
q3 nodes: L
```

The local solver sees `(q1,q2)` values through `Mesh3D::mesh2d()`. The radial
solver sees `q3` through `Mesh3D::q3_nodes()` and the radial width accessors.
