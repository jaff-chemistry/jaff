// ABOUTME: Stand-in for AMReX's header of the same name: the device-safe max
#pragma once
namespace amrex {
template <class T> constexpr T max(const T &a, const T &b) { return a < b ? b : a; }
}  // namespace amrex
