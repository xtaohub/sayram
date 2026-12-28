# Sayram core library

Sayram is organized as a small numerical core plus optional application and
example code. The library archive is:

```text
<prefix>/lib/libsayram.a
```

With the default `PREFIX=./local`, the source-build/install path is
`local/lib/libsayram.a`.

It contains the 3D core and the bundled Sayram2D objects.

## Public headers

The 3D headers are under `include/`:

| Header | Contents |
|---|---|
| `array3d.h` | Owning contiguous 3D array and plane/column views |
| `mesh3d.h` | 3D mesh built from a shared 2D mesh and q3 nodes |
| `coefficients3d.h` | Owning `G`, `D11`, `D12`, `D22`, and `D33` arrays |
| `radial_solver.h` | Implicit radial diffusion solver |
| `coordinates/dipole.h` | Dipole forward/inverse maps and Jacobians |
| `coordinates/coordinate_transform.h` | Rate, tensor, and measure transforms |

The installed 2D headers are available from the same include root:

```text
array2d.h
array_view.h
bc_type.h
index.h
ini.h
mesh2d.h
physics.h
radiation_belt.h
solver2d/boundary_conditions.h
solver2d/equation.h
solver2d/solver.h
```

In the source tree these headers live under `libraries/include/`; install them
with `make install`, or add both `-Iinclude -Ilibraries/include` for a source
build.

## Data model

All fields have shape `(n1, n2, n3)`, with q1 and q2 cell-centred and q3
represented by nodes. The linear index is:

```cpp
i + j * n1 + k * n1 * n2
```

`Mesh3D` owns a `Mesh2D` used for the local planes and a vector of q3 nodes.
It is immutable after construction and must outlive all solvers and views that
refer to it.

`Array3D<T>` owns its storage and provides:

```cpp
f(i, j, k);
f.plane(k);       // ArrayView2D for a fixed q3 plane
f.column(i, j);   // ArrayView1D along q3
```

`Coefficients3D` owns the phase-space measure and coefficient arrays:

```cpp
sayram::Coefficients3D coefficients(mesh);

coefficients.G;    // phase-space measure
coefficients.D11;
coefficients.D12;
coefficients.D22;
coefficients.D33;
```

`G` and the local tensor are supplied in the solver coordinates. The local
tensor must be positive definite; `G` must be positive.

## Local 2D step

The local operator is the bundled Sayram2D solver. For each q3 plane:

```cpp
sayram::solver2d::BoundaryConditions bc;
sayram::solver2d::Solver solver(mesh.mesh2d());
sayram::solver2d::Equation equation(
    coefficients.G.plane(k),
    coefficients.D11.plane(k),
    coefficients.D12.plane(k),
    coefficients.D22.plane(k),
    bc);

solver.solve(equation, f.plane(k), f.plane(k), dt);
```

The bundled solver defaults to Picard mode with `max_iterations=1000`,
`relative_tolerance=1e-6`, and `relaxation=1.0`; the call above therefore
performs the nonlinear backward-Euler step with those defaults. Use
`SolveMode::linearized` explicitly for the original single frozen-coefficient
solve. Picard is typically several times more expensive per time step.

Create one `Solver` per concurrently executed plane. The coefficient views and
boundary values must remain valid while the equation is in use.

## Radial step

`RadialSolver` advances each radial column implicitly:

```cpp
sayram::RadialSolver radial(mesh);

radial.solve(f, coefficients.G, coefficients.D33, dt);
```

Both ends default to Dirichlet. Pass `sayram::BCType::ZeroFlux` at construction
to use a zero-flux boundary. An optional `inv_tau_L` array adds radial loss:

```cpp
radial.solve(f, coefficients.G, coefficients.D33, dt, inv_tau_L);
```

Dirichlet values are stored directly in the end planes of `f`; zero-flux ends
are treated as unknowns. Radial columns are independent, so separate
`RadialSolver` instances can process disjoint column ranges concurrently.

## Loss terms

The library provides two optional loss channels:

- **Local loss**: call `Equation::set_loss(inv_tau_local.plane(k))` before the
  local 2D solve. This applies `-f * inv_tau_local` and is used for loss-cone
  or other local losses.
- **Radial/L loss**: pass an `inv_tau_L` array to `RadialSolver::solve()`. This
  applies `-f * inv_tau_L` in the radial solve and is used for magnetopause
  shadowing.

Both loss rates are inverse timescales in the units of the caller's time step.
They must be finite and nonnegative.

## Coordinates

The dipole module provides the reference-shell map and its Jacobian:

```cpp
namespace dipole = sayram::coordinates::dipole;

const dipole::Parameters parameters{};
const double q1 = dipole::q1(alpha0, L, parameters);
const double q2 = dipole::q2(alpha0, energy_mev, L, parameters);

const double alpha0 = dipole::alpha0(q1, L, parameters);
const double energy_mev = dipole::energy_mev(q1, q2, L, parameters);

const auto jacobian = dipole::jacobian(alpha0, energy_mev, L, parameters);
```

`transform_D` maps a local 2×2 diffusion tensor to `(q1,q2)`, and
`transform_G` maps the phase-space measure. The conversion is fixed-shell;
`D33` is not transformed by these functions. Full formulas and examples are in
[reference_coordinates.md](reference_coordinates.md).

## Threading and lifetimes

- A `Mesh3D` must outlive all dependent solvers and views.
- A `Solver` or `RadialSolver` instance must not be used concurrently.
- Local plane work can be parallelized across independent solver instances.
- Coefficient and boundary arrays must remain alive while views reference
  them.
- The application owns time splitting, coefficient updates, and I/O.

## Examples

A complete worked example is:

```text
examples/basic3d.cc
```

The minimal example build is:

```bash
cd examples
make -C .. install
make
```

See [using_sayram.md](using_sayram.md) for installation and linking details.
The numerical scheme is described in [numerical_design.md](numerical_design.md).
