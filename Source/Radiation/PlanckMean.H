#ifndef PLANCK_MEAN_H
#define PLANCK_MEAN_H

#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

#include <AMReX.H>
#include <AMReX_Gpu.H>
#include <AMReX_REAL.H>

#include <PlanckMeanFits.H>

namespace PeleRad {

// Tables of the Planck-mean absorption coefficients kp(T) that
// SpectralModels.H interpolates: 126 entries from 300 K to 2800 K, every
// 20 K. The gases' are per unit partial pressure, 1/(cm bar); soot's is per
// unit soot volume fraction, 1/cm.
//
// By default they hold the fits of PlanckMeanFits.H (ExoMol for the gases,
// a soot model; see Support/Radiation). load() replaces those of the
// species that have a kpl_<species>.dat file in a directory.
class PlanckMean
{
public:
  static constexpr int nT = 126;
  using Table = amrex::GpuArray<amrex::Real, 126UL>;

private:
  Table kpco2_{};
  Table kph2o_{};
  Table kpco_{};
  Table kpch4_{};
  Table kpc2h4_{};
  Table kpsoot_{};
  // The species whose tables come from files
  std::vector<std::string> from_files_;

  struct Entry
  {
    const char* name; // as in kpl_<name>.dat
    int fit;          // PlanckMeanFits::Species
    Table PlanckMean::* table;
  };

  static std::vector<Entry> entries()
  {
    namespace F = PlanckMeanFits;
    return {
      {"co2", F::CO2, &PlanckMean::kpco2_},
      {"h2o", F::H2O, &PlanckMean::kph2o_},
      {"co", F::CO, &PlanckMean::kpco_},
      {"ch4", F::CH4, &PlanckMean::kpch4_},
      {"c2h4", F::C2H4, &PlanckMean::kpc2h4_},
      {"soot", F::Soot, &PlanckMean::kpsoot_}};
  }

  AMREX_GPU_HOST
  static amrex::Real node(int idx)
  {
    using namespace amrex::literals;
    return 300.0_rt + 20.0_rt * static_cast<amrex::Real>(idx);
  }

  AMREX_GPU_HOST
  static void read_kp_file(const std::string& file_path, Table& file_data)
  {
    std::ifstream datastream(file_path);
    if (!datastream.is_open()) {
      amrex::Abort("PeleRad: Failed to open data file: " + file_path);
    }

    int idx = 0;
    for (amrex::Real T_temp, kp_temp; datastream >> T_temp >> kp_temp;) {
      if (idx > nT - 1) {
        amrex::Abort(
          "PeleRad: Invalid number of entries in data file, must have 126: " +
          file_path);
      }
      if (!amrex::almostEqual(T_temp, node(idx))) {
        amrex::Abort(
          "PeleRad: Invalid temperatures in data file: " + file_path);
      }
      file_data[idx] = kp_temp;
      idx++;
    }
    if (idx < nT) {
      amrex::Abort(
        "PeleRad: Invalid number of entries in data file, must have 126: " +
        file_path);
    }
  }

public:
  // The fits of PlanckMeanFits.H
  AMREX_GPU_HOST
  PlanckMean()
  {
    for (auto const& e : entries()) {
      for (int idx = 0; idx < nT; ++idx) {
        (this->*e.table)[idx] = PlanckMeanFits::kp(e.fit, node(idx));
      }
    }
  }

  // The fits, with the tables of data_path in place of theirs
  AMREX_GPU_HOST
  PlanckMean(const std::string& data_path) : PlanckMean() { load(data_path); }

  AMREX_GPU_HOST
  PlanckMean(PlanckMean const&) = delete;

  AMREX_GPU_HOST
  PlanckMean& operator=(PlanckMean const&) = delete;

  PlanckMean(PlanckMean&&) = delete;
  PlanckMean& operator=(PlanckMean&&) = delete;

  ~PlanckMean() = default;

  // Replaces the table of each species with a kpl_<species>.dat file in
  // data_path (co2, h2o, co, ch4, c2h4, soot): two columns, T in K from
  // 300 to 2800 every 20 K, and kp. A directory without any is an error.
  AMREX_GPU_HOST
  void load(const std::string& data_path)
  {
    for (auto const& e : entries()) {
      std::string const file = data_path + "/kpl_" + e.name + ".dat";
      if (std::filesystem::exists(file)) {
        read_kp_file(file, this->*e.table);
        from_files_.emplace_back(e.name);
      }
    }
    if (from_files_.empty()) {
      amrex::Abort(
        "PeleRad: no kpl_<species>.dat file in the kp path " + data_path);
    }
  }

  // The species whose tables come from files, as in their names
  AMREX_GPU_HOST
  const std::vector<std::string>& from_files() const { return from_files_; }

  AMREX_GPU_HOST_DEVICE
  const Table& kpco2() const { return kpco2_; }

  AMREX_GPU_HOST_DEVICE
  const Table& kph2o() const { return kph2o_; }

  AMREX_GPU_HOST_DEVICE
  const Table& kpco() const { return kpco_; }

  AMREX_GPU_HOST_DEVICE
  const Table& kpch4() const { return kpch4_; }

  AMREX_GPU_HOST_DEVICE
  const Table& kpc2h4() const { return kpc2h4_; }

  AMREX_GPU_HOST_DEVICE
  const Table& kpsoot() const { return kpsoot_; }
};

} // namespace PeleRad

#endif
