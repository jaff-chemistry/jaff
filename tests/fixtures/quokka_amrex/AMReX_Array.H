// ABOUTME: Stand-in for AMReX's header of the same name: the GpuArray aggregate, whose
// ABOUTME: zero-size form is allowed (a network without radiation bands)
#pragma once
namespace amrex {
template <class T, unsigned int N> struct GpuArray {
  constexpr T &operator[](int i) { return arr[i]; }
  constexpr const T &operator[](int i) const { return arr[i]; }
  T arr[N > 0 ? N : 1];
};
}  // namespace amrex
