#ifndef DIAGAVERAGE_H
#define DIAGAVERAGE_H

#include "DiagBase.H"

#include <limits>

// Running time averages of a set of fields, optionally reduced in space
// when they are written.
//
// Every `sample_int` steps (from `begin_time` on) the fields are sampled:
// the AMR hierarchy is averaged down (weighted by the fluid volume, so 2D-RZ
// and EB cells count by their volume) onto the averaging levels, and each
// field f, and f^2 for the rms fields, is added to the running sums weighted
// by the time since the previous sample (the first sample only starts the
// clock). The running sums live on the averaging levels: for now only the
// base level (level 0); see m_nAvgLevels.
//
// Every `int` steps (or `per` time) the averages are written:
//
//   none (default)        a plotfile of the base level, mean_<f> and rms_<f>
//   average_directions=d  averaged along direction d as well: a 2D plotfile
//                         (3D runs; a .dat profile in 2D runs)
//   average_directions=d e averaged along two directions: a .dat profile
//                         along the third (3D runs)
//   azimuthal_axis=a      averaged about the axis through `center` along
//                         direction a: a 2D (r, axial) plotfile with RZ
//                         coordinates (3D runs), `nr` radial bins up to
//                         `rmax`; each cell counts in every ring its
//                         cross-section overlaps, by the overlap area (exact,
//                         so no supersampling is needed for smooth profiles)
//
// rms_<f> = sqrt(<f^2> - <f>^2), where <.> is the time average, and also
// the space average when reduced: it then holds both the temporal and the
// spatial fluctuations. A plotfile holds a file AverageInfo with the
// averaging window; a .dat file the same as comments.
//
// Restart: the base-level plotfile (the output with no reduction, or the one
// written every `checkpoint_int` steps) can be given as `restart_file` to
// carry on the averages.
//
// Options, after the usual int (or per) and file:
//   field_names = <field>...      time-averaged fields ("(*)" for each species)
//   rms_field_names = <field>...  [OPT] fields whose rms is also wanted
//   sample_int = n                [OPT, DEF=1] steps between samples
//   begin_time = t                [OPT, DEF=-inf] first sample time
//   average_directions = d...     [OPT] see above
//   azimuthal_axis = a            [OPT] see above, with
//   center = x y z                  a point of the axis
//   rmax = r                        [OPT, DEF=farthest domain corner]
//   nr = n                          [OPT, DEF=rmax / smallest cell size]
//   checkpoint_int = n            [OPT] steps between base-level plotfiles
//                                 (for a restart) when reducing
//   restart_file = <plotfile>     [OPT] carry on the averages of this file
class DiagAverage : public DiagBase::Register<DiagAverage>
{
public:
  static std::string identifier() { return "DiagAverage"; }

  void init(const std::string& a_prefix, std::string_view a_diagName) override;

  bool doDiag(const amrex::Real& a_time, int a_nstep) override;

  void processDiag(
    int a_nstep,
    const amrex::Real& a_time,
    const amrex::Vector<const amrex::MultiFab*>& a_state,
    const amrex::Vector<std::string>& a_stateVar) override;

  void addVars(amrex::Vector<std::string>& a_varList) override;

  void close() override {}

  enum class Reduction { None, Plane, Line, Azimuthal };

  // Averages reduced to (at most) two dimensions: na x nb bins, the first
  // index fastest, mean_<f> then rms_<f> per bin. coordsA (coordsB) are the
  // bin centres; a bin with no volume holds NaN.
  struct Reduced
  {
    int na{0};
    int nb{1};
    amrex::Vector<amrex::Real> coordsA;
    amrex::Vector<amrex::Real> coordsB;
    amrex::Vector<std::string> names;
    amrex::Vector<amrex::Real> values; // [comp][ib][ia]
    amrex::Vector<amrex::Real> volume; // [ib][ia]: fluid volume of each bin
  };

  // Add a sample (needs DiagBase::prepare)
  void sample(
    amrex::Real a_time,
    const amrex::Vector<const amrex::MultiFab*>& a_state,
    const amrex::Vector<std::string>& a_stateVar);

  // The base-level averages: mean_<f> for each field, then rms_<f> for each
  // rms field
  amrex::MultiFab baseAverages() const;
  amrex::Vector<std::string> baseNames() const;

  // The averages reduced as asked (needs a sample)
  Reduced reduce() const;

  amrex::Real windowStart() const { return m_tStart; }
  amrex::Real windowLength() const { return m_tSum; }
  int numSamples() const { return m_nSamples; }

  // Average the hierarchy a_data (fields only, each level's components
  // 0..a_ncomp-1) down onto level a_lastLevel, weighted by the fluid volume
  // of the fine cells: a_data[a_lastLevel] then also holds the finer levels'
  // values where they cover it. Ghost cells are left as they are.
  void averageDown(
    amrex::Vector<amrex::MultiFab>& a_data, int a_lastLevel, int a_ncomp) const;

  // Fill the running sums from a_plotfile (written by this diagnostic)
  void restart(const std::string& a_plotfile);

private:
  void
  writeBase(const std::string& a_name, int a_nstep, amrex::Real a_time) const;
  void writeReduced(
    const std::string& a_name, int a_nstep, amrex::Real a_time) const;
  void writeInfo(std::ostream& a_os, const std::string& a_comment) const;

  // Running sums on the averaging levels, made for (and remapped to) the
  // layout of a_state's levels
  void defineSums(const amrex::Vector<const amrex::MultiFab*>& a_state);

  // The first direction not averaged along
  int kept0() const;

  bool outputDue(amrex::Real a_time, int a_nstep) const;
  bool sampleDue(amrex::Real a_time, int a_nstep) const;

  amrex::Vector<std::string> m_fields;
  amrex::Vector<std::string> m_rmsFields;
  amrex::Vector<int> m_rmsIdx; // index in m_fields of each rms field
  int m_sampleInt{1};
  int m_checkpointInt{-1};
  amrex::Real m_beginTime{std::numeric_limits<amrex::Real>::lowest()};
  std::string m_restartFile;

  Reduction m_reduction{Reduction::None};
  amrex::Vector<int> m_avgDirs;
  int m_axis{-1};
  amrex::Vector<amrex::Real> m_center;
  amrex::Real m_rmax{-1.0};
  int m_nr{-1};

  // Levels the running sums are kept on: the hierarchy is averaged down onto
  // the last one. Only the base level for now; keeping finer levels (the
  // sums then follow the regrids) changes this and defineSums only.
  int m_nAvgLevels{1};
  // Per averaging level: sum of f dt (one component per field) then of
  // f^2 dt (one per rms field)
  amrex::Vector<amrex::MultiFab> m_sums;

  amrex::Real m_tStart{0.0}; // start of the averaging window
  amrex::Real m_tLast{0.0};  // time of the last sample
  amrex::Real m_tSum{0.0};   // window length: sum of the sample weights
  int m_nSamples{0};
  bool m_started{false};
  bool m_restarted{false};
  amrex::Real m_lastOutputTime{0.0};
  bool m_haveOutputTime{false};
};

#endif
