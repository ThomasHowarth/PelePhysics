#ifndef DIAGAVERAGE_H
#define DIAGAVERAGE_H

#include "DiagBase.H"

#include <cmath>
#include <limits>

// Running time averages of a set of fields, optionally reduced in space
// when they are written.
//
// Every `sample_int` steps (from `begin_time` on) the fields are sampled:
// each field f, and each product f g of the second moments, is formed on
// every level (times the density with favre), averaged down level by level
// (weighted by the fluid volume, so 2D-RZ and EB cells count by their
// volume), and added to the running sums weighted by the time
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

  // Second moment of fields a and b (indices in the fields averaged): its
  // rms when rms (a == b), else its covariance
  struct Pair
  {
    int a;
    int b;
    bool rms;
  };

  // The layout of the running sums: the density weight (favre), the nF
  // means, then the nP second moments (pairs, on the host or the device)
  struct Moments
  {
    int nF{0};
    int nP{0};
    bool favre{false};
    const Pair* pairs{nullptr};

    AMREX_GPU_HOST_DEVICE int meanComp() const noexcept
    {
      return favre ? 1 : 0;
    }
    AMREX_GPU_HOST_DEVICE int pairComp() const noexcept
    {
      return meanComp() + nF;
    }
    AMREX_GPU_HOST_DEVICE int numComps() const noexcept
    {
      return pairComp() + nP;
    }

    // The terms of the sums in one cell, w, w f and w f g (w = a_rho with
    // favre, else 1), from its fields a_f(n): written by a_out(c, value)
    template <typename F, typename O>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
    terms(const F& a_f, amrex::Real a_rho, const O& a_out) const noexcept
    {
      const amrex::Real w = favre ? a_rho : amrex::Real(1.0);
      if (favre) {
        a_out(0, w);
      }
      for (int n = 0; n < nF; ++n) {
        a_out(meanComp() + n, w * a_f(n));
      }
      for (int p = 0; p < nP; ++p) {
        a_out(pairComp() + p, w * a_f(pairs[p].a) * a_f(pairs[p].b));
      }
    }

    // The statistics (in the order of baseNames) from the time-averaged
    // sums a_s(c) (sum c / T), over a volume a_vol: 1 for a cell, whose a_s
    // are then per unit volume, or a bin's, whose a_s are its volume
    // integrals. Written by a_out(c, value).
    template <typename S, typename O>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
    stats(amrex::Real a_vol, const S& a_s, const O& a_out) const noexcept
    {
      const int m0 = meanComp();
      const int p0 = pairComp();
      // The weight: the volume (Reynolds) or the mass (Favre)
      const amrex::Real w = favre ? a_s(0) : a_vol;
      if (favre) {
        a_out(0, a_s(0) / a_vol);
      }
      for (int n = 0; n < nF; ++n) {
        a_out(m0 + n, a_s(m0 + n) / w);
      }
      for (int p = 0; p < nP; ++p) {
        const Pair& pr = pairs[p];
        const amrex::Real c =
          a_s(p0 + p) / w - a_s(m0 + pr.a) / w * a_s(m0 + pr.b) / w;
        // 0 where round-off makes a variance negative
        a_out(p0 + p, pr.rms ? std::sqrt(amrex::max(c, amrex::Real(0.0))) : c);
      }
    }

    // The inverse of stats for a cell, over a window a_T: the statistics
    // a_s(c) (a reference) replaced by the running sums
    template <typename S>
    AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE void
    unstats(amrex::Real a_T, const S& a_s) const noexcept
    {
      const int m0 = meanComp();
      const int p0 = pairComp();
      // Sum of the weights: T <rho> (Favre) or T
      const amrex::Real w = favre ? a_s(0) * a_T : a_T;
      // The second moments first: they need the means
      for (int p = 0; p < nP; ++p) {
        const Pair& pr = pairs[p];
        const amrex::Real v = a_s(p0 + p);
        const amrex::Real c = pr.rms ? v * v : v;
        a_s(p0 + p) = (c + a_s(m0 + pr.a) * a_s(m0 + pr.b)) * w;
      }
      for (int n = 0; n < nF; ++n) {
        a_s(m0 + n) *= w;
      }
      if (favre) {
        a_s(0) = w;
      }
    }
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

  // Fill the running sums and the window from a_plotfile (written by this
  // diagnostic): public, as it launches device code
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

  // Fluid volume of level a_lev's cells on a layout, kept between calls
  const amrex::MultiFab& volume(
    int a_lev,
    const amrex::BoxArray& a_grids,
    const amrex::DistributionMapping& a_dmap) const;

  // The directions not averaged along
  amrex::Vector<int> keptDirs() const;

  bool outputDue(amrex::Real a_time, int a_nstep) const;
  bool sampleDue(amrex::Real a_time, int a_nstep) const;

  int fieldSlot(const std::string& a_field);
  void addPair(const std::string& a_f, const std::string& a_g, bool a_rms);

  // The layout, with the pairs read from a_pairs (m_pairs on the host,
  // m_pairsD on the device)
  Moments moments(const Pair* a_pairs) const
  {
    return {
      static_cast<int>(m_fields.size()), static_cast<int>(m_pairs.size()),
      m_favre, a_pairs};
  }
  int numComps() const { return moments(nullptr).numComps(); }

  amrex::Vector<std::string> m_fields;
  amrex::Vector<Pair> m_pairs;
  amrex::Gpu::DeviceVector<Pair> m_pairsD;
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
  // them. Only the base level for now; keeping finer levels (the sums then
  // follow the regrids) changes this and defineSums only.
  int m_nAvgLevels{1};
  // Per averaging level, sums over the samples of w, w f (each field) and
  // w f g (each pair), with w = dt (dt rho with favre): see Moments
  amrex::Vector<amrex::MultiFab> m_sums;
  // Per level, the fluid volume of the cells (see volume)
  mutable amrex::Vector<amrex::MultiFab> m_volumes;

  amrex::Real m_tStart{0.0}; // start of the averaging window
  amrex::Real m_tLast{0.0};  // time of the last sample
  amrex::Real m_tSum{0.0};   // window length: sum of the sample weights
  int m_nSamples{0};
  bool m_started{false};
  amrex::Real m_lastOutputTime{0.0};
  bool m_haveOutputTime{false};
};

#endif
