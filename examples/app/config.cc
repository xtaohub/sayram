#include "app/config.h"

#include <algorithm>
#include <cctype>
#include <stdexcept>
#include <string>

namespace sayram::app {
namespace {

bool valid_run_id(const std::string& run_id) {
  if (run_id.empty()) return false;
  return std::all_of(run_id.begin(), run_id.end(), [](unsigned char c) {
    return std::isalnum(c) != 0 || c == '_' || c == '-';
  });
}

}  // namespace

std::filesystem::path CommonConfig::output_file() const {
  return output_dir / run_id / (run_id + "_data.h5");
}

CommonConfig load_common(const Ini& ini) {
  CommonConfig config;
  config.run_id = ini.get<std::string>("run", "run_id");
  if (!valid_run_id(config.run_id)) {
    throw std::runtime_error(
        ini.path().string() +
        ": run_id must contain only letters, digits, '_' or '-'");
  }
  config.output_dir = ini.get<std::string>("run", "output_dir", "output");
  config.threads = ini.get<int>("run", "threads", 0);
  if (config.threads < 0) {
    throw std::runtime_error(ini.path().string() +
                             ": run.threads must be nonnegative");
  }

  config.grid.n1 = ini.get<std::size_t>("grid", "n1");
  config.grid.n2 = ini.get<std::size_t>("grid", "n2");
  config.grid.n3 = ini.get<std::size_t>("grid", "n3");
  config.grid.q1min = ini.get<double>("grid", "q1min");
  config.grid.q1max = ini.get<double>("grid", "q1max");
  config.grid.q2min = ini.get<double>("grid", "q2min");
  config.grid.q2max = ini.get<double>("grid", "q2max");
  config.grid.q3min = ini.get<double>("grid", "q3min");
  config.grid.q3max = ini.get<double>("grid", "q3max");

  if (config.grid.n1 < 2 || config.grid.n2 < 2 || config.grid.n3 < 2) {
    throw std::runtime_error(ini.path().string() +
                             ": grid needs n1,n2 >= 2 and n3 >= 2");
  }
  if (!(config.grid.q1max > config.grid.q1min) ||
      !(config.grid.q2max > config.grid.q2min) ||
      !(config.grid.q3max > config.grid.q3min)) {
    throw std::runtime_error(ini.path().string() +
                             ": grid ranges must be increasing");
  }

  config.dt = ini.get<double>("time", "dt");
  config.nsteps = ini.get<std::size_t>("time", "nsteps");
  if (!(config.dt > 0.0)) {
    throw std::runtime_error(ini.path().string() +
                             ": time.dt must be positive");
  }
  if (config.nsteps == 0) {
    throw std::runtime_error(ini.path().string() +
                             ": time.nsteps must be positive");
  }
  return config;
}

}  // namespace sayram::app
