#pragma once

#include "array3d.h"
#include "mesh3d.h"

namespace sayram {

// Owning phase-space measure and transport coefficients in the
// (q1,q2,q3) solver coordinates.
struct Coefficients3D {
  explicit Coefficients3D(const Mesh3D& mesh)
      : G(mesh.n1(), mesh.n2(), mesh.n3(), 1.0),
        D11(mesh.n1(), mesh.n2(), mesh.n3()),
        D12(mesh.n1(), mesh.n2(), mesh.n3()),
        D22(mesh.n1(), mesh.n2(), mesh.n3()),
        D33(mesh.n1(), mesh.n2(), mesh.n3()) {}

  Array3D<double> G;
  Array3D<double> D11;
  Array3D<double> D12;
  Array3D<double> D22;
  Array3D<double> D33;
};

}  // namespace sayram
