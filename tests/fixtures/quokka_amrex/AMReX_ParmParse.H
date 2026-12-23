// ABOUTME: Stand-in for AMReX's header of the same name: parameters come from the static
// ABOUTME: table; get() throws on a missing name, where AMReX aborts
#pragma once
#include <map>
#include <stdexcept>
#include <string>
namespace amrex {
struct ParmParse {
  explicit ParmParse(std::string p) : prefix(std::move(p)) {}
  bool query(const std::string &name, double &value) const {
    const auto it = table.find(prefix + "." + name);
    if (it == table.end()) { return false; }
    value = it->second;
    return true;
  }
  void get(const std::string &name, double &value) const {
    if (!query(name, value)) { throw std::runtime_error(prefix + "." + name + " not set"); }
  }
  std::string prefix;
  inline static std::map<std::string, double> table;
};
}  // namespace amrex
