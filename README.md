# Sayram

Sayram is a C++20 library for 2+1D radiation-belt diffusion. The local 2D
operator is the bundled Sayram2D positivity-preserving finite-volume solver;
Sayram provides the 3D mesh, radial operator, coordinate conversions,
coefficient containers, and application support.

The solver uses the reference-shell coordinates

$$
q_1=\alpha_{0,\rm ref},\qquad
q_2=\log_{10}\left(\frac{E_{\rm ref}}{1\ {\rm MeV}}\right),
\qquad q_3=L,\qquad L_{\rm ref}=4.5.
$$

## Authors and citation

The redesign of Sayram was led and reviewed by Xin Tao, and implemented by
DeepSeek V4.1 Flash using DeepSeek Harness.

For questions about using Sayram, bug reports, or potential collaborations,
please contact Xin Tao at xtao@ustc.edu.cn.

If you use Sayram in your research, coauthorship with Xin Tao or any other
Sayram developer is not required. However, please cite the following reference:

Peng, P., Tao, X., Albert, J. M., & Chan, A. A. (2025). Sayram: A
positivity-preserving open source 3D radiation belt modeling code. *Journal of
Geophysical Research: Space Physics*, 130, e2025JA033991.
https://doi.org/10.1029/2025JA033991

Tao, X. (2027). New adiabatic invariant coordinates for 3D radiation belt
modeling. To be submitted to *Journal of Geophysical Research: Space Physics*.

## Documentation

- [Using the Sayram library](docs/using_sayram.md) — installation, headers,
  linking, API overview, and examples.
- [Core library and API](docs/core_library.md) — public headers, data model,
  ownership, and interface details.
- [Reference coordinates](docs/reference_coordinates.md) — mapping between physical `(alpha0,E,L)` and reference-shell `(q1,q2)` coordinates.
- [Governing equations](docs/sayram.md) — the 2+1D diffusion model.
- [Numerical design](docs/numerical_design.md) — grid, splitting, and operator
  coupling.

## Build

The library requires a C++20 compiler, Eigen, GNU Make, and `ar`. HDF5 is
needed only for the example driver. The Makefiles expose `EIGEN_INCLUDE`,
`HDF5_INCLUDE`, and `HDF5_LIBDIR` for non-default installations.

```bash
make                 # build local/lib/libsayram.a
make install         # install headers and <prefix>/lib/libsayram.a
make test            # run the library regression tests
```

The installed include root is:

```text
<prefix>/include/
```

It contains the 3D public headers and the bundled 2D headers, so an installed
consumer needs only that one include path.

The default source-build archive is:

```text
local/lib/libsayram.a
```

An install with `PREFIX=<prefix>` places it at:

```text
<prefix>/lib/libsayram.a
```

Build and install details, including `PREFIX` overrides, are in
[using_sayram.md](docs/using_sayram.md).

## Examples

```bash
make examples
./examples/basic3d
```

`examples/Makefile` is a minimal standalone consumer that links the installed
archive. It defaults to `../local`; set `SAYRAM=<prefix>` when using another
install prefix.

## Layout

```text
include/                 public 3D headers
include/coordinates/     dipole and coordinate-transform headers
libraries/include/       bundled 2D public headers
src/                     library implementations
src/coordinates/         dipole and transform implementations
tests/                   library regression tests
examples/                example drivers, data, plots, and build files
libraries/               standalone Sayram2D subtree
local/                   generated install prefix (ignored)
docs/                    user and design documentation
```

## License

See the repository license file and the bundled Sayram2D license under
`libraries/LICENSE`.
