Sayram 2.0.0 introduces a major update to the numerical framework for three-dimensional radiation belt simulations.

Major changes
- Reference invariant coordinates. Adopt equatorial pitch angle and logarithmic kinetic energy evaluated at a reference drift shell as adiabatic invariant coordinates. These coordinates provide nearly uniform pitch-angle resolution across drift shells and allow a numerical boundary directly at zero pitch angle.
- 2+1D diffusion solver. Separate three-dimensional diffusion into two-dimensional local diffusion and one-dimensional radial diffusion using Strang splitting on a single numerical grid.
- Positivity-preserving numerical scheme. Integrate the Sayram2D finite-volume solver for local diffusion.
- Parallel computation. Support OpenMP parallelization of independent local diffusion solves across drift shells.
- Modernized codebase. Provide a modular C++20 library with updated documentation, regression tests, and example applications.
