# Using the Sayram library

Sayram is a C++20 library for 2+1D radiation-belt diffusion:

- a local 2D diffusion operator provided by the bundled Sayram2D solver;
- radial diffusion in the third coordinate;
- shared mesh, coefficient, boundary, coordinate, and output types.

This guide describes the installed 3D library.

## Requirements

For the library itself:

- C++20 compiler
- Eigen 3.4 or later
- GNU Make
- `ar`

The bundled example additionally requires HDF5. The Makefile variables
`EIGEN_INCLUDE`, `HDF5_INCLUDE`, and `HDF5_LIBDIR` override the default
dependency paths.

## Build and install

From the repository root:

```bash
make
```

This produces:

```text
local/lib/libsayram.a
```

Install the public headers and archive:

```bash
make install
```

The default installation prefix is:

```text
./local
```

Override it with:

```bash
make install PREFIX=/path/to/prefix
```

The installed layout is:

```text
<prefix>/include/
<prefix>/include/coordinates/
<prefix>/include/solver2d/
<prefix>/lib/libsayram.a
```

`libsayram.a` contains both the 3D core and the 2D solver objects. A 3D
consumer should link only this archive.

## Link a downstream program

A 3D program using the installed library needs one Sayram include path, the
Eigen include path, and the combined archive:

```bash
c++ -std=c++20 \
  -I"$PREFIX/include" \
  -I/path/to/eigen \
  my_program.cc \
  "$PREFIX/lib/libsayram.a" \
  -o my_program
```

The public 3D headers are:

```text
include/array3d.h
include/coefficients3d.h
include/mesh3d.h
include/radial_solver.h
include/coordinates/dipole.h
include/coordinates/coordinate_transform.h
```

The 3D install includes the public bundled 2D headers under the same include
root:

```text
include/array2d.h
include/array_view.h
include/bc_type.h
include/index.h
include/ini.h
include/mesh2d.h
include/physics.h
include/radiation_belt.h
include/solver2d/boundary_conditions.h
include/solver2d/equation.h
include/solver2d/solver.h
```

## Main API

The core 3D types are:

```cpp
sayram::Mesh3D
sayram::Array3D<T>
sayram::Coefficients3D
sayram::RadialSolver
sayram::BCType
```

The bundled 2D solver is available under:

```cpp
sayram::Mesh2D
sayram::Array2D<T>
sayram::solver2d::Equation
sayram::solver2d::Solver
sayram::solver2d::BoundaryConditions
```

`Solver::solve` defaults to Picard with the default `PicardOptions`
(`max_iterations=1000`, `relative_tolerance=1e-6`, `relaxation=1.0`). Pass a
`SolveOptions` with `SolveMode::linearized` to use the original
frozen-coefficient solve.

The loss terms are optional:

```cpp
// Local loss: -f * inv_tau_local
eq2d.set_loss(inv_tau_local.plane(k));

// Radial/L loss: -f * inv_tau_L
radial.solve(f, G, D33, dt, inv_tau_L);
```

The local loss is used for loss-cone physics; the radial/L loss is used for
magnetopause shadowing. No source-term API is provided.

The dipole coordinate conversion is under:

```cpp
sayram::coordinates::dipole
sayram::coordinates::transform_D
sayram::coordinates::transform_G
```

See [reference_coordinates.md](reference_coordinates.md) for the coordinate
definition and mapping examples.

See [core_library.md](core_library.md) for the detailed ownership and API
contract. The governing equations are in [sayram.md](sayram.md), and the
numerical design is in [numerical_design.md](numerical_design.md).

## Examples

The minimal standalone example build is:

```bash
cd examples
make -C .. install
make
cd ..
./examples/build/basic3d
```

`examples/Makefile` links against the installed archive. It defaults to
`SAYRAM=../local`; use `SAYRAM=<prefix>` for another install prefix. See
[examples/Makefile](../examples/Makefile) for the exact flags.
