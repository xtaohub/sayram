#pragma once

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include "array_view.h"

namespace sayram {

// Owning, contiguous, column-major 3D array:
//
//   value(i, j, k) == storage[i + j*n1 + k*n1*n2]
//
// This layout makes each fixed-k plane contiguous (strides 1, n1), which is
// what sayram::ArrayView2D expects, and each fixed-(i,j) column a strided
// vector with stride n1*n2.
template <typename T>
class Array3D {
 public:
  using value_type = T;
  using size_type = std::size_t;

  Array3D() = default;

  Array3D(size_type n1, size_type n2, size_type n3, T value = T{})
      : n1_(n1), n2_(n2), n3_(n3), values_(checked_size(n1, n2, n3), value) {}

  size_type extent1() const noexcept { return n1_; }
  size_type extent2() const noexcept { return n2_; }
  size_type extent3() const noexcept { return n3_; }
  size_type size() const noexcept { return values_.size(); }
  size_type plane_size() const noexcept { return n1_ * n2_; }
  bool empty() const noexcept { return values_.empty(); }

  T& operator()(size_type i, size_type j, size_type k) noexcept {
    assert(i < n1_ && j < n2_ && k < n3_);
    return values_[index(i, j, k)];
  }

  const T& operator()(size_type i, size_type j, size_type k) const noexcept {
    assert(i < n1_ && j < n2_ && k < n3_);
    return values_[index(i, j, k)];
  }

  T* data() noexcept { return values_.data(); }
  const T* data() const noexcept { return values_.data(); }

  void fill(const T& value) {
    std::fill(values_.begin(), values_.end(), value);
  }

  auto begin() noexcept { return values_.begin(); }
  auto end() noexcept { return values_.end(); }
  auto begin() const noexcept { return values_.begin(); }
  auto end() const noexcept { return values_.end(); }

  // Contiguous plane k as a 2D view with strides (1, n1).
  sayram::ArrayView2D<T> plane(size_type k) & noexcept {
    return sayram::ArrayView2D<T>(values_.data() + k * plane_size(), n1_, n2_);
  }

  sayram::ArrayView2D<const T> plane(size_type k) const& noexcept {
    return sayram::ArrayView2D<const T>(values_.data() + k * plane_size(), n1_,
                                        n2_);
  }

  sayram::ArrayView2D<T> plane(size_type k) && = delete;
  sayram::ArrayView2D<const T> plane(size_type k) const&& = delete;

  // Strided view of the radial column at fixed (i,j). Requires i < n1 and
  // j < n2.
  sayram::ArrayView1D<T> column(size_type i, size_type j) noexcept {
    assert(i < n1_ && j < n2_);
    return sayram::ArrayView1D<T>(values_.data() + i + j * n1_, n3_, n1_ * n2_);
  }

  sayram::ArrayView1D<const T> column(size_type i, size_type j) const noexcept {
    assert(i < n1_ && j < n2_);
    return sayram::ArrayView1D<const T>(values_.data() + i + j * n1_, n3_,
                                        n1_ * n2_);
  }

 private:
  static size_type checked_size(size_type n1, size_type n2, size_type n3) {
    const size_type max = std::numeric_limits<size_type>::max();
    if (n1 != 0 && n2 > max / n1) {
      throw std::invalid_argument("Array3D: extent product overflows");
    }
    const size_type n12 = n1 * n2;
    if (n3 != 0 && n12 > max / n3) {
      throw std::invalid_argument("Array3D: extent product overflows");
    }
    return n12 * n3;
  }

  size_type index(size_type i, size_type j, size_type k) const noexcept {
    return i + j * n1_ + k * n1_ * n2_;
  }

  size_type n1_ = 0;
  size_type n2_ = 0;
  size_type n3_ = 0;
  std::vector<T> values_;
};

}  // namespace sayram
