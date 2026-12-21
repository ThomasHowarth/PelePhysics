#include <TurbForcing.H>

#include <AMReX_Math.H>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <vector>

namespace pele::physics::turbforcing {

#if AMREX_SPACEDIM == 3

namespace {

constexpr amrex::Real Pi = amrex::Math::pi<amrex::Real>();
constexpr amrex::Real TwoPi = 2 * Pi;

// The random numbers that set the modes: std::mt19937 (MT19937, whose
// sequence the standard fixes) with this seed, each draw divided by 2^32 - 1
// (in double, whatever amrex::Real is). The forcing is very sensitive to
// them: the seed, the conversion and the order and number of draws in
// TurbForcing::init() set the whole field (Testing/Exec/TurbForcing checks
// it against reference values).
constexpr std::uint32_t turbforcing_seed = 111397U;

constexpr double
uniform01(const std::uint32_t u)
{
  return static_cast<double>(u) * (1.0 / 4294967295.0);
}

// Andrew Aspden's reference values for the forcing scales
constexpr amrex::Real flr = 2.64e-2;
constexpr amrex::Real fvr = 3.27;
constexpr amrex::Real fts_min = 1.21e-3;
constexpr amrex::Real fts_max = 2.42e-3;

// Mode::sinFP and cosFP: the phase in direction b of the term of amplitude a
constexpr int XX = 0;
constexpr int XY = 1;
constexpr int XZ = 2;
constexpr int YX = 3;
constexpr int YY = 4;
constexpr int YZ = 5;
constexpr int ZX = 6;
constexpr int ZY = 7;
constexpr int ZZ = 8;

// sin(a + p) and cos(a + p) from sin(a), cos(a) and the mode's sin(p), cos(p)
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
sin_plus(const amrex::Real s, const amrex::Real c, const Mode& m, const int p)
{
  return s * m.cosFP[p] + c * m.sinFP[p];
}

AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE amrex::Real
cos_plus(const amrex::Real s, const amrex::Real c, const Mode& m, const int p)
{
  return c * m.cosFP[p] - s * m.sinFP[p];
}

} // namespace

void
TurbForcing::init(amrex::GeometryData const& geomdata)
{
  const amrex::Real* problo = geomdata.ProbLo();
  const amrex::Real* probhi = geomdata.ProbHi();

  const amrex::Real Lx = probhi[0] - problo[0];
  const amrex::Real Ly = probhi[1] - problo[1];
  // Lengths of directions d1 and d2 equal to rounding, which scales with the
  // coordinates' magnitude, not the lengths' (so not amrex::almostEqual)
  auto same_length =
    [=](const int d1, const int d2, const amrex::Real a, const amrex::Real b) {
      const amrex::Real scale = std::max(
        {std::abs(problo[d1]), std::abs(probhi[d1]), std::abs(problo[d2]),
         std::abs(probhi[d2])});
      return std::abs(a - b) <=
             100 * std::numeric_limits<amrex::Real>::epsilon() * scale;
    };
  // Forcing requires that Lx==Ly, Lz can be longer
  AMREX_ALWAYS_ASSERT(same_length(0, 1, Lx, Ly));

  // parse in variables
  amrex::ParmParse pp("turbforce");
  int verbose = 0;
  pp.query("v", verbose);
  // fine scale tuning of the forcing
  amrex::Real force_scale_fudge = 1.0;
  pp.query("force_scale_fudge", force_scale_fudge);
  // target velocity fluctuation
  amrex::Real urms = 1.0;
  pp.query("urms", urms);
  // time offset (e.g. for starting from precursor turb sim)
  pp.query("time_offset", m_time_offset);
  // allow peridodic reproduction in z
  // can be used as a flag i.e. =1 for a factor 2
  // or as the factor itself
  int hack_lz = 0;
  pp.query("hack_lz", hack_lz);

  // The force was once evaluated on a grid coarser by ff_factor and
  // interpolated; it is now exact at the cell centres. (Queried so that it
  // does not count as an unused input.)
  if (pp.contains("ff_factor")) {
    int ff_factor = 0;
    pp.query("ff_factor", ff_factor);
    amrex::Print() << "WARNING: turbforce.ff_factor is no longer used: the "
                      "turbulent forcing is evaluated exactly at the cell "
                      "centres\n";
  }

  // Tuned by Andrew Aspden, change at own risk!
  // largest mode to force
  int nmodes = 4;
  pp.query("nmodes", nmodes);
  // reduce amplitude of modes used for breaking symmetry
  amrex::Real forcing_epsilon = 0.1;
  pp.query("forcing_epsilon", forcing_epsilon);
  // shape the spectrum of the forcing
  int spectrum_type = 2;
  pp.query("spectrum_type", spectrum_type);
  // reduce the impact of any zero mode
  int moderate_zero_modes = 1;
  pp.query("moderate_zero_modes", moderate_zero_modes);
  int mode_start = 0;
  pp.query("mode_start", mode_start);

  const amrex::Real Lz =
    (probhi[2] - problo[2]) / ((hack_lz > 0) ? std::max(hack_lz, 2) : 1);
  m_Lx = Lx;
  m_Ly = Ly;
  m_Lz = Lz;

  //
  // calculate turbulent forcing scales (using AJA's reference values)
  //
  // cubic and non-cubic reference values
  const amrex::Real fsr = same_length(0, 2, Lx, Lz) ? 1.47e7 : 1.41e7;
  const amrex::Real force_scale =
    force_scale_fudge * fsr * std::pow(urms / fvr, 2) * std::pow(flr / Lx, 3);
  const amrex::Real forcing_time_scale_min =
    fts_min * (fvr / flr) * (Lx / urms);
  const amrex::Real forcing_time_scale_max =
    fts_max * (fvr / flr) * (Lx / urms);

  const amrex::Real Lmin = std::min({Lx, Ly, Lz});
  const amrex::Real kappaMax = static_cast<amrex::Real>(nmodes) / Lmin + 1.0e-8;
  const auto xstep = static_cast<int>(std::lround(Lx / Lmin));
  const auto ystep = static_cast<int>(std::lround(Ly / Lmin));
  const auto zstep = static_cast<int>(std::lround(Lz / Lmin));
  const int nxmodes = nmodes * xstep;
  const int nymodes = nmodes * ystep;
  const int nzmodes = nmodes * zstep;

  const amrex::Real freqMin = 1.0 / forcing_time_scale_max;
  const amrex::Real freqMax = 1.0 / forcing_time_scale_min;
  const amrex::Real freqDiff = freqMax - freqMin;

  if (verbose > 0) {
    amrex::Print()
      << "================ Init Turbulent Forcing ================\n"
      << "Lx = " << Lx << "\n"
      << "Ly = " << Ly << "\n"
      << "Lz = " << Lz << "\n"
      << "Lmin = " << Lmin << "\n"
      << "kappaMax = " << kappaMax << "\n"
      << "nxmodes = " << nxmodes << "\n"
      << "nymodes = " << nymodes << "\n"
      << "nzmodes = " << nzmodes << "\n"
      << "force_scale = " << force_scale << "\n"
      << "forcing_time_scale_min = " << forcing_time_scale_min << "\n"
      << "forcing_time_scale_max = " << forcing_time_scale_max << "\n"
      << "freqMin = " << freqMin << "\n"
      << "freqMax = " << freqMax << "\n"
      << "freqDiff = " << freqDiff << "\n"
      << "Mode step = " << xstep << " " << ystep << " " << zstep << "\n";
  }

  // The modes. Each mode within kappaMax draws its frequency, angles, phases
  // and amplitude direction, in this order (see uniform01); a zero mode
  // draws them too, but is not forced. The amplitudes are scaled by `scale`.
  // Returns whether the mode is forced.
  std::mt19937 gen(turbforcing_seed);
  auto random = [&gen]() { return uniform01(gen()); };
  amrex::Vector<Mode> modes;
  auto add = [&](
               const int kx, const int ky, const int kz,
               const amrex::Real scale) {
    const auto kxd = static_cast<amrex::Real>(kx);
    const auto kyd = static_cast<amrex::Real>(ky);
    const auto kzd = static_cast<amrex::Real>(kz);
    const amrex::Real kappa = std::sqrt(
      (kxd * kxd) / (Lx * Lx) + (kyd * kyd) / (Ly * Ly) +
      (kzd * kzd) / (Lz * Lz));
    if (kappa > kappaMax) {
      return false;
    }

    Mode m{};
    m.kx = kx;
    m.ky = ky;
    m.kz = kz;
    m.FTX = (freqMin + freqDiff * random()) * TwoPi;
    random(); // dummy FTY (don't remove)
    random(); // dummy FTZ (don't remove)
    // Translation angles, theta=0..2Pi and phi=0..Pi
    m.TAT = random() * TwoPi;
    random(); // dummy TAP (don't remove)
    // Phases: FPX, FPY and FPZ are drawn but not used (don't remove)
    random();
    random();
    random();
    // then FPXX, FPYX, FPZX, FPXY, ..., FPZZ
    amrex::GpuArray<amrex::Real, 9> FP{};
    for (int b = 0; b < 3; ++b) {
      for (int a = 0; a < 3; ++a) {
        FP[3 * a + b] = random() * TwoPi;
      }
    }
    for (int p = 0; p < 9; ++p) {
      m.sinFP[p] = std::sin(FP[p]);
      m.cosFP[p] = std::cos(FP[p]);
    }

    // Amplitudes (alpha)
    const amrex::Real thetaTmp = random() * TwoPi;
    const amrex::Real cosThetaTmp = std::cos(thetaTmp);
    const amrex::Real sinThetaTmp = std::sin(thetaTmp);

    const amrex::Real phiTmp = random() * Pi;
    const amrex::Real cosPhiTmp = std::cos(phiTmp);
    const amrex::Real sinPhiTmp = std::sin(phiTmp);

    const amrex::Real px = cosThetaTmp * sinPhiTmp;
    const amrex::Real py = sinThetaTmp * sinPhiTmp;
    const amrex::Real pz = cosPhiTmp;

    const amrex::Real mp2 = px * px + py * py + pz * pz;
    if (kappa < 0.000001) {
      if (verbose > 0) {
        amrex::Print() << "   ZERO AMPLITUDE MODE " << kx << ky << kz << "\n";
      }
      return false;
    }
    // Set amplitudes
    amrex::Real Ekh;
    if (spectrum_type == 1) {
      Ekh = 1.0 / kappa;
    } else if (spectrum_type == 2) {
      Ekh = 1.0 / (kappa * kappa);
    } else {
      Ekh = 1.0;
    }
    // div_free_forcing (assumed) needs another
    Ekh /= kappa;

    if (moderate_zero_modes == 1) {
      if (kx == 0) {
        Ekh /= 2.;
      }
      if (ky == 0) {
        Ekh /= 2.;
      }
      if (kz == 0) {
        Ekh /= 2.;
      }
    }
    const amrex::Real s = scale * ((force_scale > 0.0) ? force_scale : 1.0);
    m.FAX = s * px * Ekh / mp2;
    m.FAY = s * py * Ekh / mp2;
    m.FAZ = s * pz * Ekh / mp2;

    if (verbose > 1) {
      amrex::Print() << "   Mode   kappa = " << kx << " " << ky << " " << kz
                     << " " << kappa << " "
                     << std::sqrt(m.FAX * m.FAX + m.FAY * m.FAY + m.FAZ * m.FAZ)
                     << "\n   Amplitudes - A\n"
                     << m.FAX << " " << m.FAY << " " << m.FAZ
                     << "\n   Frequencies\n"
                     << m.FTX << "\n   TAT\n"
                     << m.TAT << "\n   Amplitudes - AA\n";
      for (int b = 0; b < 3; ++b) {
        amrex::Print() << FP[b] << " " << FP[3 + b] << " " << FP[6 + b] << "\n";
      }
    }
    modes.push_back(m);
    return true;
  };

  int mode_count = 0;
  for (int kz = mode_start * zstep; kz <= nzmodes; kz += zstep) {
    for (int ky = mode_start * ystep; ky <= nymodes; ky += ystep) {
      for (int kx = mode_start * xstep; kx <= nxmodes; kx += xstep) {
        mode_count += static_cast<int>(add(kx, ky, kz, 1.0));
      }
    }
  }

  // Now break symmetry: the modes between those above in z, at a reduced
  // amplitude. (zstep > 1 only when Lz is the longest, so with Lx == Ly
  // xstep = ystep = 1.)
  int reduced_mode_count = 0;
  for (int kz = 1; kz < zstep; ++kz) {
    for (int ky = mode_start; ky <= nymodes; ky += ystep) {
      for (int kx = mode_start; kx <= nxmodes; kx += xstep) {
        reduced_mode_count +=
          static_cast<int>(add(kx, ky, kz, forcing_epsilon));
      }
    }
  }

  if (verbose > 0) {
    amrex::Print() << "mode_count = " << mode_count << "\n"
                   << "reduced_mode_count = " << reduced_mode_count << "\n";
    if (spectrum_type == 1) {
      amrex::Print() << "Spectrum type 1\n";
    } else if (spectrum_type == 2) {
      amrex::Print() << "Spectrum type 2\n";
    } else {
      amrex::Print() << "Spectrum type OTHER\n";
    }
  }

  m_modes.resize(modes.size());
  amrex::Gpu::copyAsync(
    amrex::Gpu::hostToDevice, modes.begin(), modes.end(), m_modes.begin());
  amrex::Gpu::streamSynchronize();

  if (verbose > 0) {
    amrex::Print()
      << "========================================================\n";
  }
  m_turbforcing_initialized = true;
}

// The force at the cell centres of bx, exactly: each mode's factor in a
// direction (a sin or cos of k x + phase) depends on that coordinate only,
// so they are tabulated on the box's lines (X: 5 per mode; Y and Z: one per
// product term, 6 per mode, Z with the amplitudes and the time factor), the
// y and z factors are multiplied once per (j, k) (P), and a cell sums 6
// products per mode.
void
TurbForcing::addTurbVelForces(
  amrex::GeometryData const& geomdata,
  const amrex::Box& bx,
  const amrex::Real& time,
  amrex::Array4<amrex::Real> const& force,
  amrex::Array4<const amrex::Real> const& rho,
  const int a_incompressible,
  const amrex::Real a_rho_incompressible)
{
  AMREX_ALWAYS_ASSERT(m_turbforcing_initialized);

  if (a_incompressible != 0 && a_rho_incompressible <= 0.0) {
    amrex::Abort(
      "rho_incompressible must be greater than 0 when "
      "incompressible\n");
  }

  const Mode* modes = m_modes.data();
  const auto nm = static_cast<int>(m_modes.size());
  if (nm == 0) {
    return;
  }
  const amrex::Real Lx = m_Lx;
  const amrex::Real Ly = m_Ly;
  const amrex::Real Lz = m_Lz;
  const amrex::Real forcetime = time + m_time_offset;
  const amrex::Real* problo = geomdata.ProbLo();
  const amrex::Real* dx = geomdata.CellSize();
  const amrex::Real x0 = problo[0];
  const amrex::Real y0 = problo[1];
  const amrex::Real z0 = problo[2];
  const amrex::Real hx = dx[0];
  const amrex::Real hy = dx[1];
  const amrex::Real hz = dx[2];
  const amrex::IntVect lo = bx.smallEnd();
  const amrex::IntVect hi = bx.bigEnd();

  // the factors on the lines: X(i, 5 m + c), Y(j, 6 m + c), Z(k, 6 m + c)
  amrex::FArrayBox xfab(
    amrex::Box({lo[0], 0, 0}, {hi[0], 5 * nm - 1, 0}), 1,
    amrex::The_Async_Arena());
  amrex::FArrayBox yfab(
    amrex::Box({lo[1], 0, 0}, {hi[1], 6 * nm - 1, 0}), 1,
    amrex::The_Async_Arena());
  amrex::FArrayBox zfab(
    amrex::Box({lo[2], 0, 0}, {hi[2], 6 * nm - 1, 0}), 1,
    amrex::The_Async_Arena());
  const auto X = xfab.array();
  const auto Y = yfab.array();
  const auto Z = zfab.array();
  // f0 = SxZX P0 - SxYX P1, f1 = SxXX P2 - CxZX P3, f2 = CxYX P4 - SxXX P5
  amrex::ParallelFor(
    amrex::Box({lo[0], 0, 0}, {hi[0], nm - 1, 0}),
    amrex::Box({lo[1], 0, 0}, {hi[1], nm - 1, 0}),
    amrex::Box({lo[2], 0, 0}, {hi[2], nm - 1, 0}),
    [=] AMREX_GPU_DEVICE(int i, int m, int) noexcept {
      const Mode& md = modes[m];
      const amrex::Real x = x0 + (i + 0.5) * hx;
      const auto [s, c] = amrex::Math::sincos(TwoPi * md.kx * x / Lx);
      X(i, 5 * m + 0, 0) = sin_plus(s, c, md, XX);
      X(i, 5 * m + 1, 0) = sin_plus(s, c, md, YX);
      X(i, 5 * m + 2, 0) = cos_plus(s, c, md, YX);
      X(i, 5 * m + 3, 0) = sin_plus(s, c, md, ZX);
      X(i, 5 * m + 4, 0) = cos_plus(s, c, md, ZX);
    },
    [=] AMREX_GPU_DEVICE(int j, int m, int) noexcept {
      const Mode& md = modes[m];
      const amrex::Real y = y0 + (j + 0.5) * hy;
      const auto [s, c] = amrex::Math::sincos(TwoPi * md.ky * y / Ly);
      const amrex::Real SyYY = sin_plus(s, c, md, YY);
      Y(j, 6 * m + 0, 0) = cos_plus(s, c, md, ZY);
      Y(j, 6 * m + 1, 0) = SyYY;
      Y(j, 6 * m + 2, 0) = sin_plus(s, c, md, XY);
      Y(j, 6 * m + 3, 0) = sin_plus(s, c, md, ZY);
      Y(j, 6 * m + 4, 0) = SyYY;
      Y(j, 6 * m + 5, 0) = cos_plus(s, c, md, XY);
    },
    [=] AMREX_GPU_DEVICE(int k, int m, int) noexcept {
      const Mode& md = modes[m];
      const amrex::Real z = z0 + (k + 0.5) * hz;
      const auto [s, c] = amrex::Math::sincos(TwoPi * md.kz * z / Lz);
      const amrex::Real xT = std::cos(md.FTX * forcetime + md.TAT);
      const amrex::Real ax = xT * md.FAX * TwoPi;
      const amrex::Real ay = xT * md.FAY * TwoPi;
      const amrex::Real az = xT * md.FAZ * TwoPi;
      const amrex::Real SzZZ = sin_plus(s, c, md, ZZ);
      Z(k, 6 * m + 0, 0) = az * (md.ky / Ly) * SzZZ;
      Z(k, 6 * m + 1, 0) = ay * (md.kz / Lz) * cos_plus(s, c, md, YZ);
      Z(k, 6 * m + 2, 0) = ax * (md.kz / Lz) * cos_plus(s, c, md, XZ);
      Z(k, 6 * m + 3, 0) = az * (md.kx / Lx) * SzZZ;
      Z(k, 6 * m + 4, 0) = ay * (md.kx / Lx) * sin_plus(s, c, md, YZ);
      Z(k, 6 * m + 5, 0) = ax * (md.ky / Ly) * sin_plus(s, c, md, XZ);
    });

  // the y-z products: P(6 m + c, j, k), a mode's 6 values contiguous
  amrex::FArrayBox pfab(
    amrex::Box({0, lo[1], lo[2]}, {6 * nm - 1, hi[1], hi[2]}), 1,
    amrex::The_Async_Arena());
  const auto P = pfab.array();
  amrex::ParallelFor(
    pfab.box(), [=] AMREX_GPU_DEVICE(int q, int j, int k) noexcept {
      P(q, j, k) = Y(j, q, 0) * Z(k, q, 0);
    });

  const amrex::Real rho_incompressible =
    (a_incompressible != 0) ? a_rho_incompressible : 0.0;
  if (!amrex::Gpu::inLaunchRegion()) {
    // On CPU, the modes outside and the cells along x inside, which
    // vectorizes; each cell sums the modes in the same order
    const int nx = bx.length(0);
    std::vector<amrex::Real> acc(3 * static_cast<std::size_t>(nx));
    amrex::Real* a0 = acc.data();
    amrex::Real* a1 = a0 + nx;
    amrex::Real* a2 = a1 + nx;
    for (int k = lo[2]; k <= hi[2]; ++k) {
      for (int j = lo[1]; j <= hi[1]; ++j) {
        std::fill(acc.begin(), acc.end(), 0.0);
        for (int m = 0; m < nm; ++m) {
          const amrex::Real p0 = P(6 * m + 0, j, k);
          const amrex::Real p1 = P(6 * m + 1, j, k);
          const amrex::Real p2 = P(6 * m + 2, j, k);
          const amrex::Real p3 = P(6 * m + 3, j, k);
          const amrex::Real p4 = P(6 * m + 4, j, k);
          const amrex::Real p5 = P(6 * m + 5, j, k);
          const amrex::Real* SxXX = &X(lo[0], 5 * m + 0, 0);
          const amrex::Real* SxYX = &X(lo[0], 5 * m + 1, 0);
          const amrex::Real* CxYX = &X(lo[0], 5 * m + 2, 0);
          const amrex::Real* SxZX = &X(lo[0], 5 * m + 3, 0);
          const amrex::Real* CxZX = &X(lo[0], 5 * m + 4, 0);
          AMREX_PRAGMA_SIMD
          for (int ii = 0; ii < nx; ++ii) {
            a0[ii] += SxZX[ii] * p0 - SxYX[ii] * p1;
            a1[ii] += SxXX[ii] * p2 - CxZX[ii] * p3;
            a2[ii] += CxYX[ii] * p4 - SxXX[ii] * p5;
          }
        }
        for (int ii = 0; ii < nx; ++ii) {
          const int i = lo[0] + ii;
          const amrex::Real r =
            (rho_incompressible > 0.0) ? rho_incompressible : rho(i, j, k);
          force(i, j, k, 0) += r * a0[ii];
          force(i, j, k, 1) += r * a1[ii];
          force(i, j, k, 2) += r * a2[ii];
        }
      }
    }
    return;
  }
  amrex::ParallelFor(bx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    amrex::Real f0 = 0.0;
    amrex::Real f1 = 0.0;
    amrex::Real f2 = 0.0;
    for (int m = 0; m < nm; ++m) {
      const amrex::Real SxXX = X(i, 5 * m + 0, 0);
      const amrex::Real SxYX = X(i, 5 * m + 1, 0);
      const amrex::Real CxYX = X(i, 5 * m + 2, 0);
      const amrex::Real SxZX = X(i, 5 * m + 3, 0);
      const amrex::Real CxZX = X(i, 5 * m + 4, 0);
      f0 += SxZX * P(6 * m + 0, j, k) - SxYX * P(6 * m + 1, j, k);
      f1 += SxXX * P(6 * m + 2, j, k) - CxZX * P(6 * m + 3, j, k);
      f2 += CxYX * P(6 * m + 4, j, k) - SxXX * P(6 * m + 5, j, k);
    }
    const amrex::Real r =
      (rho_incompressible > 0.0) ? rho_incompressible : rho(i, j, k);
    force(i, j, k, 0) += r * f0;
    force(i, j, k, 1) += r * f1;
    force(i, j, k, 2) += r * f2;
  });
}

#else

// TurbForcing is 3D only; it is compiled in the codes' 2D builds too
void
TurbForcing::init(amrex::GeometryData const& /*geomdata*/)
{
  amrex::Abort("TurbForcing is 3D only");
}

void
TurbForcing::addTurbVelForces(
  amrex::GeometryData const& /*geomdata*/,
  const amrex::Box& /*bx*/,
  const amrex::Real& /*time*/,
  amrex::Array4<amrex::Real> const& /*force*/,
  amrex::Array4<const amrex::Real> const& /*rho*/,
  const int /*a_incompressible*/,
  const amrex::Real /*a_rho_incompressible*/)
{
  amrex::Abort("TurbForcing is 3D only");
}

#endif

} // namespace pele::physics::turbforcing
