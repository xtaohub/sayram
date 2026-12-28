#pragma once

#include <cstddef>
#include <vector>

#include "mesh2d.h"

namespace sayram {

// Geometry of the 3D problem: the (q1,q2) Sayram2D mesh plus the q3 nodes.
//
// The q3 nodes are the radial solve points; the first and last nodes are the
// domain boundaries. A q3 node is a node-centred unknown; its radial control
// width is radial_width(k) (half the end spacing, central interior spacing).
// dq3(k) is the distance between neighbouring nodes and is used for face
// transmissibilities.
class Mesh3D {
 public:
  Mesh3D(std::vector<double> q1_edges, std::vector<double> q2_edges,
         std::vector<double> q3_nodes);

  Mesh3D(const Mesh3D&) = delete;
  Mesh3D& operator=(const Mesh3D&) = delete;
  Mesh3D(Mesh3D&&) = delete;
  Mesh3D& operator=(Mesh3D&&) = delete;

  const sayram::Mesh2D& mesh2d() const noexcept { return mesh2d_; }

  // Number of q1 & q2 cells, not edge points.
  std::size_t n1() const noexcept { return mesh2d_.n1(); }
  std::size_t n2() const noexcept { return mesh2d_.n2(); }

  // Number of q3 nodes. No cells in the radial direction.
  std::size_t n3() const noexcept { return q3_nodes_.size(); }

  std::size_t n_intervals3() const noexcept {
    return q3_nodes_.empty() ? 0 : q3_nodes_.size() - 1;
  }

  double q1_edge(std::size_t i) const noexcept { return mesh2d_.q1_edge(i); }
  double q2_edge(std::size_t j) const noexcept { return mesh2d_.q2_edge(j); }

  double q1_center(std::size_t i) const noexcept {
    return mesh2d_.q1_center(i);
  }

  double q2_center(std::size_t j) const noexcept {
    return mesh2d_.q2_center(j);
  }

  double q3_node(std::size_t k) const noexcept { return q3_nodes_[k]; }
  double dq3(std::size_t k) const noexcept { return dq3_[k]; }

  double radial_width(std::size_t k) const noexcept {
    if (k == 0) return 0.5 * dq3_[0];
    if (k + 1 == q3_nodes_.size()) return 0.5 * dq3_[q3_nodes_.size() - 2];
    return 0.5 * (dq3_[k - 1] + dq3_[k]);
  }

  double q1q2_cell_area(std::size_t i, std::size_t j) const noexcept {
    return mesh2d_.dq1(i) * mesh2d_.dq2(j);
  }

  const std::vector<double>& q3_nodes() const noexcept { return q3_nodes_; }

 private:
  sayram::Mesh2D mesh2d_;
  std::vector<double> q3_nodes_;
  std::vector<double> dq3_;
};

}  // namespace sayram
