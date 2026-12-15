#ifndef DIAGAVERAGE_H
#define DIAGAVERAGE_H

#include "DiagBase.H"

#include <limits>

// Running time averages of a set of fields, optionally reduced in space
// when they are written.
//
// Every `sample_int` steps (from `begin_time` on) the fields are sampled:
// each field f, and each product f g of the second moments, is formed on
// every level (times the density with favre), averaged down (weighted by
// the fluid volume, so 2D-RZ and EB cells count by their volume) onto the
// averaging levels, and added to the running sums weighted by the time
// since the previous sample (the first sample only starts the clock). A
// covered cell thus holds the fine cells' average of each moment: its
// second moments include the fluctuations between the fine cells under it,
// not the product of its averaged-down fields. The running sums live on the
// averaging levels: for now only the base level (level 0); see
// m_nAvgLevels.
//
// Statistics, with <.> the time average (and the space average when
// reduced, so that the second moments then hold the spatial fluctuations
// too):
//
//   mean_<f>     <f>
//   rms_<f>      sqrt(<f f> - <f><f>)          rms_field_names
//   cov_<f>_<g>  <f g> - <f><g>                covariances = f:g
//
// reynolds_stress_fields = u v w asks for the rms of each and the
// covariance of each pair: the Reynolds stresses. With favre = 1 the
// averages are density weighted, {f} = <rho f> / <rho>, and the statistics
// are favre_<f>, favre_rms_<f> and favre_cov_<f>_<g> (the Favre stresses
// {f'' g''} = {f g} - {f}{g}), with mean_<density> (Reynolds).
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
// A plotfile holds a file AverageInfo with the averaging window; a .dat
// file the same as comments.
//
// Restart: the base-level plotfile (the output with no reduction, or the one
// written every `checkpoint_int` steps) can be given as `restart_file` to
// carry on the averages.
//
// Options, after the usual int (or per) and file:
//   field_names = <field>...      time-averaged fields ("(*)" for each species)
//   rms_field_names = <field>...  [OPT] fields whose rms is also wanted
//   covariances = <f>:<g>...      [OPT] pairs whose covariance is wanted
//   reynolds_stress_fields = u... [OPT] rms of each, covariance of each pair
//   favre = 0|1                   [OPT, DEF=0] density-weighted averages
//   density_name = <field>        [OPT, DEF=density] the density (favre)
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
  // index fastest, the statistics (baseNames) per bin. coordsA (coordsB) are
  // the bin centres; a bin with no volume holds NaN.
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

  // The base-level statistics, named by baseNames: the mean density
  // (favre), the means, then the second moments (rms or covariance)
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

  // Second moment of fields a and b (indices in m_fields): its rms when
  // rms (a == b), else its covariance
  struct Pair
  {
    int a;
    int b;
    bool rms;
  };

  // Pair p's indices, on the device (with host-side copies in m_pairs)
  struct DevicePairs
  {
    amrex::Gpu::DeviceVector<int> a;
    amrex::Gpu::DeviceVector<int> b;
    amrex::Gpu::DeviceVector<int> rms;
  };

  int fieldSlot(const std::string& a_field);
  void addPair(const std::string& a_f, const std::string& a_g, bool a_rms);

  // Components of the running sums: the density weight (favre), the means,
  // then the second moments
  int meanComp() const { return m_favre ? 1 : 0; }
  int pairComp() const
  {
    return meanComp() + static_cast<int>(m_fields.size());
  }
  int numComps() const { return pairComp() + static_cast<int>(m_pairs.size()); }

  amrex::Vector<std::string> m_fields;
  amrex::Vector<Pair> m_pairs;
  DevicePairs m_pairsD;
  bool m_favre{false};
  std::string m_densityName{"density"};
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
  // Per averaging level, sums over the samples of w, w f (each field) and
  // w f g (each pair), with w = dt (dt rho with favre): see numComps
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
