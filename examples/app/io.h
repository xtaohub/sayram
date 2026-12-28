#pragma once

#include <string>
#include <vector>

#include "array3d.h"

namespace sayram::app {

// Minimal HDF5 snapshot: coordinates plus one 3D field.
// Array3D is column-major in (q1,q2,q3), so q1 varies fastest. The field is
// written as HDF5 C-order {n3,n2,n1} to preserve that on-disk ordering.
void write_snapshot(const std::string& path,
                    const std::vector<double>& q1_edges,
                    const std::vector<double>& q2_edges,
                    const std::vector<double>& q3_nodes,
                    const Array3D<double>& f, double t, double dt);

// Auxiliary file with the physical (alpha0, E) values at every grid point,
// useful for comparing a reference-invariant run with data on a physical grid.
void write_physical_grid(const std::string& path,
                         const Array3D<double>& alpha0_deg,
                         const Array3D<double>& energy_mev);

}  // namespace sayram::app
