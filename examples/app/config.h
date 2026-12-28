#pragma once

#include <cstddef>
#include <filesystem>
#include <string>

#include "ini.h"

namespace sayram::app {

// CommonConfig and load_common() are optional convenience layers. An
// application may use Ini directly and read only the keys it needs:
//
//   const Ini ini = Ini::load("case.ini");
//   const std::size_t n1 = ini.get<std::size_t>("grid", "n1");
//   const double dt = ini.get<double>("time", "dt");
//
// Using load_common() is recommended when the application wants the standard
// [run], [grid], and [time] fields together, but it is not required.

// Grid dimensions and bounds read from [grid]. The member initializers are
// placeholders; load_common() requires every one of these keys in the INI.
struct GridConfig {
  std::size_t n1 = 0;
  std::size_t n2 = 0;
  std::size_t n3 = 0;
  double q1min = 0.0;
  double q1max = 1.0;
  double q2min = 0.0;
  double q2max = 1.0;
  double q3min = 0.0;
  double q3max = 1.0;
};

// Configuration shared by every Sayram application.
//
// The common configuration keys are:
//
//   [run]
//   run_id     = required, letters/digits/_/-
//   output_dir = optional, default "output"
//   threads    = optional, default 0 (0 means the runtime default)
//
//   [grid]
//   n1, n2, n3, q1min, q1max, q2min, q2max, q3min, q3max = all required
//
//   [time]
//   dt, nsteps = required
//
// load_common(ini) reads the common keys and ignores any other sections or
// keys. Case-specific values are read directly from the same Ini object:
//
//   const Ini ini = Ini::load("case.ini");
//   const CommonConfig cfg = load_common(ini);
//   const std::string data_file = ini.get("model", "data_file");
//
// The member initializers below are defaults for an unconfigured object, not
// fallbacks for missing INI keys. Use the Ini getters directly when a
// case-specific key should fall back to a default.
struct CommonConfig {
  std::string run_id;
  std::filesystem::path output_dir = "output";
  GridConfig grid;
  double dt = 0.0;
  std::size_t nsteps = 0;
  int threads = 0;

  std::filesystem::path output_file() const;
};

// Parse the common sections [run], [grid], and [time]. Unknown sections and
// keys are ignored.
CommonConfig load_common(const Ini& ini);

}  // namespace sayram::app
