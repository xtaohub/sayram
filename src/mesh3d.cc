#include "mesh3d.h"

#include <cmath>
#include <stdexcept>
#include <utility>

namespace sayram {

Mesh3D::Mesh3D(std::vector<double> q1_edges, std::vector<double> q2_edges,
               std::vector<double> q3_nodes)
    : mesh2d_(std::move(q1_edges), std::move(q2_edges)),
      q3_nodes_(std::move(q3_nodes)) {
  if (q3_nodes_.size() < 2) {
    throw std::invalid_argument("Mesh3D: need at least two radial nodes");
  }
  for (std::size_t k = 0; k < q3_nodes_.size(); ++k) {
    if (!std::isfinite(q3_nodes_[k])) {
      throw std::invalid_argument("Mesh3D: non-finite radial node");
    }
    if (k > 0 && !(q3_nodes_[k] > q3_nodes_[k - 1])) {
      throw std::invalid_argument("Mesh3D: radial nodes must be increasing");
    }
  }
  dq3_.resize(q3_nodes_.size() - 1);
  for (std::size_t k = 0; k + 1 < q3_nodes_.size(); ++k) {
    dq3_[k] = q3_nodes_[k + 1] - q3_nodes_[k];
  }
}

}  // namespace sayram
