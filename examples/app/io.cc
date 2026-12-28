#include "app/io.h"

#include <hdf5.h>

#include <stdexcept>
#include <string>
#include <vector>

namespace sayram::app {
namespace {

void write_dataset(hid_t file, const char* name,
                   const std::vector<hsize_t>& dims, const double* data) {
  const hid_t space =
      H5Screate_simple(static_cast<int>(dims.size()), dims.data(), nullptr);
  if (space < 0) throw std::runtime_error("HDF5: cannot create dataspace");

  const hid_t set = H5Dcreate2(file, name, H5T_NATIVE_DOUBLE, space,
                               H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT);
  if (set < 0) {
    H5Sclose(space);
    throw std::runtime_error(std::string("HDF5: cannot create dataset ") +
                             name);
  }
  if (H5Dwrite(set, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, data) <
      0) {
    H5Dclose(set);
    H5Sclose(space);
    throw std::runtime_error(std::string("HDF5: cannot write dataset ") + name);
  }
  H5Dclose(set);
  H5Sclose(space);
}

}  // namespace

void write_physical_grid(const std::string& path,
                         const Array3D<double>& alpha0_deg,
                         const Array3D<double>& energy_mev) {
  if (alpha0_deg.extent1() != energy_mev.extent1() ||
      alpha0_deg.extent2() != energy_mev.extent2() ||
      alpha0_deg.extent3() != energy_mev.extent3()) {
    throw std::invalid_argument("write_physical_grid: extent mismatch");
  }
  const hid_t file =
      H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  if (file < 0) {
    throw std::runtime_error("HDF5: cannot create file " + path);
  }
  try {
    const std::size_t n1 = alpha0_deg.extent1();
    const std::size_t n2 = alpha0_deg.extent2();
    const std::size_t n3 = alpha0_deg.extent3();
    std::vector<double> alpha0(n1 * n2 * n3);
    std::vector<double> energy(n1 * n2 * n3);
    for (std::size_t k = 0; k < n3; ++k) {
      for (std::size_t j = 0; j < n2; ++j) {
        for (std::size_t i = 0; i < n1; ++i) {
          const std::size_t q = (k * n2 + j) * n1 + i;
          alpha0[q] = alpha0_deg(i, j, k);
          energy[q] = energy_mev(i, j, k);
        }
      }
    }
    write_dataset(file, "alpha0_deg", {n3, n2, n1}, alpha0.data());
    write_dataset(file, "energy_mev", {n3, n2, n1}, energy.data());
  } catch (...) {
    H5Fclose(file);
    throw;
  }
  H5Fclose(file);
}

void write_snapshot(const std::string& path,
                    const std::vector<double>& q1_edges,
                    const std::vector<double>& q2_edges,
                    const std::vector<double>& q3_nodes,
                    const Array3D<double>& f, double t, double dt) {
  const hid_t file =
      H5Fcreate(path.c_str(), H5F_ACC_TRUNC, H5P_DEFAULT, H5P_DEFAULT);
  if (file < 0) {
    throw std::runtime_error("HDF5: cannot create file " + path);
  }

  try {
    write_dataset(file, "q1_edges", {q1_edges.size()}, q1_edges.data());
    write_dataset(file, "q2_edges", {q2_edges.size()}, q2_edges.data());
    write_dataset(file, "q3_nodes", {q3_nodes.size()}, q3_nodes.data());

    const std::size_t n1 = f.extent1();
    const std::size_t n2 = f.extent2();
    const std::size_t n3 = f.extent3();
    std::vector<double> buffer(n1 * n2 * n3);
    for (std::size_t k = 0; k < n3; ++k) {
      for (std::size_t j = 0; j < n2; ++j) {
        for (std::size_t i = 0; i < n1; ++i) {
          buffer[(k * n2 + j) * n1 + i] = f(i, j, k);
        }
      }
    }
    write_dataset(file, "f", {n3, n2, n1}, buffer.data());

    const double scalars[2] = {t, dt};
    write_dataset(file, "t", {1}, &scalars[0]);
    write_dataset(file, "dt", {1}, &scalars[1]);
  } catch (...) {
    H5Fclose(file);
    throw;
  }

  H5Fclose(file);
}

}  // namespace sayram::app
