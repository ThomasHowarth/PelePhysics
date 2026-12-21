#include <TurbForcing.H>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <vector>

namespace pele::physics::turbforcing {

namespace {

constexpr amrex::Real Pi = 3.14159265358979323846264338327950288;
constexpr amrex::Real TwoPi = 2.0 * Pi;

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

} // namespace

void
TurbForcing::init(amrex::GeometryData const& geomdata)
{

  // Forcing only in 3D only.
  AMREX_ALWAYS_ASSERT(AMREX_SPACEDIM == 3);

  const amrex::Real* problo = geomdata.ProbLo();
  const amrex::Real* probhi = geomdata.ProbHi();

  const amrex::Real Lx = probhi[0] - problo[0];
  const amrex::Real Ly = probhi[1] - problo[1];
  amrex::Real Lz = probhi[2] - problo[2];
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
  pp.query("v", m_tfp.m_verbose);
  // fine scale tuning of the forcing
  pp.query("force_scale_fudge", m_tfp.m_force_scale_fudge);
  // target velocity fluctuation
  pp.query("urms", m_tfp.m_urms);
  // time offset (e.g. for starting from precursor turb sim)
  pp.query("time_offset", m_tfp.m_time_offset);
  // allow peridodic reproduction in z
  // can be used as a flag i.e. =1 for a factor 2
  // or as the factor itself
  pp.query("hack_lz", m_tfp.m_hack_lz);

  // The force was once evaluated on a grid coarser by ff_factor and
  // interpolated; it is now exact at the cell centres, for less
  if (pp.contains("ff_factor")) {
    int ff_factor = 0;
    pp.query("ff_factor", ff_factor);
    amrex::Print() << "WARNING: turbforce.ff_factor is no longer used: the "
                      "turbulent forcing is evaluated exactly at the cell "
                      "centres\n";
  }

  // Tuned by Andrew Aspden, change at own risk!
  // largest mode to force
  pp.query("nmodes", m_tfp.m_nmodes);
  // reduce amplitude of modes used for breaking symmetry
  pp.query("forcing_epsilon", m_tfp.m_forcing_epsilon);
  // shape the spectrum of the forcing
  pp.query("spectrum_type", m_tfp.m_spectrum_type);
  // reduce the impact of any zero mode
  pp.query("moderate_zero_modes", m_tfp.m_moderate_zero_modes);
  pp.query("mode_start", m_tfp.m_mode_start);

  if (m_tfp.m_hack_lz > 0) {
    if (m_tfp.m_hack_lz == 1) {
      Lz = Lz / 2.0;
    } else {
      Lz = Lz / m_tfp.m_hack_lz;
    }
  }

  if (m_tfp.m_verbose > 0) {
    amrex::Print()
      << "================ Init Turbulent Forcing ================\n";
    amrex::Print() << "Lx = " << Lx << "\n";
    amrex::Print() << "Ly = " << Ly << "\n";
    amrex::Print() << "Lz = " << Lz << "\n";
  }

  //
  // calculate turbulent forcing scales (using AJA's reference values)
  //
  if (same_length(0, 2, Lx, Lz)) {
    m_tfp.m_fsr = 1.47e7; // cubic reference value
  } else {
    m_tfp.m_fsr = 1.41e7; // non-cubic reference value
  }
  m_tfp.m_force_scale = m_tfp.m_force_scale_fudge * m_tfp.m_fsr *
                        pow(m_tfp.m_urms / TurbForcingParm::m_fvr, 2) *
                        pow(TurbForcingParm::m_flr / Lx, 3);
  m_tfp.m_forcing_time_scale_min =
    TurbForcingParm::m_fts_min *
    (TurbForcingParm::m_fvr / TurbForcingParm::m_flr) * (Lx / m_tfp.m_urms);
  m_tfp.m_forcing_time_scale_max =
    TurbForcingParm::m_fts_max *
    (TurbForcingParm::m_fvr / TurbForcingParm::m_flr) * (Lx / m_tfp.m_urms);

  m_tfp.m_Lmin = amrex::min<amrex::Real>(Lx, amrex::min<amrex::Real>(Ly, Lz));
  m_tfp.m_kappaMax =
    static_cast<amrex::Real>(m_tfp.m_nmodes) / m_tfp.m_Lmin + 1.0e-8;
  m_tfp.m_nxmodes =
    m_tfp.m_nmodes * static_cast<int>(std::lround(Lx / m_tfp.m_Lmin));
  m_tfp.m_nymodes =
    m_tfp.m_nmodes * static_cast<int>(std::lround(Ly / m_tfp.m_Lmin));
  m_tfp.m_nzmodes =
    m_tfp.m_nmodes * static_cast<int>(std::lround(Lz / m_tfp.m_Lmin));

  if (m_tfp.m_verbose > 0) {
    amrex::Print() << "Lmin = " << m_tfp.m_Lmin << "\n";
    amrex::Print() << "kappaMax = " << m_tfp.m_kappaMax << "\n";
    amrex::Print() << "nxmodes = " << m_tfp.m_nxmodes << "\n";
    amrex::Print() << "nymodes = " << m_tfp.m_nymodes << "\n";
    amrex::Print() << "nzmodes = " << m_tfp.m_nzmodes << "\n";
  }

  m_tfp.m_freqMin = 1.0 / m_tfp.m_forcing_time_scale_max;
  m_tfp.m_freqMax = 1.0 / m_tfp.m_forcing_time_scale_min;
  m_tfp.m_freqDiff = m_tfp.m_freqMax - m_tfp.m_freqMin;

  if (m_tfp.m_verbose > 0) {
    amrex::Print() << "force_scale = " << m_tfp.m_force_scale << "\n";
    amrex::Print() << "forcing_time_scale_min = "
                   << m_tfp.m_forcing_time_scale_min << "\n";
    amrex::Print() << "forcing_time_scale_max = "
                   << m_tfp.m_forcing_time_scale_max << "\n";
    amrex::Print() << "freqMin = " << m_tfp.m_freqMin << "\n";
    amrex::Print() << "freqMax = " << m_tfp.m_freqMax << "\n";
    amrex::Print() << "freqDiff = " << m_tfp.m_freqDiff << "\n";
  }

  m_tfp.m_Lx = Lx;
  m_tfp.m_Ly = Ly;
  m_tfp.m_Lz = Lz;

  const auto xstep = static_cast<int>(std::lround(Lx / m_tfp.m_Lmin));
  const auto ystep = static_cast<int>(std::lround(Ly / m_tfp.m_Lmin));
  const auto zstep = static_cast<int>(std::lround(Lz / m_tfp.m_Lmin));

  if (m_tfp.m_verbose > 0) {
    amrex::Print() << "Mode step = " << xstep << " " << ystep << " " << zstep
                   << "\n";
  }

  // The modes. Each mode within kappaMax draws its frequency, angles, phases
  // and amplitude direction, in this order (see uniform01); a zero mode
  // draws them too, but is not forced. The amplitudes are scaled by `scale`.
  std::mt19937 gen(turbforcing_seed);
  auto random = [&gen]() { return uniform01(gen()); };
  amrex::Vector<Mode> modes;
  auto add = [&](
               const int kx, const int ky, const int kz,
               const amrex::Real scale, int& count) {
    const auto kxd = static_cast<amrex::Real>(kx);
    const auto kyd = static_cast<amrex::Real>(ky);
    const auto kzd = static_cast<amrex::Real>(kz);
    const amrex::Real kappa = std::sqrt(
      (kxd * kxd) / (Lx * Lx) + (kyd * kyd) / (Ly * Ly) +
      (kzd * kzd) / (Lz * Lz));
    if (kappa > m_tfp.m_kappaMax) {
      return;
    }

    Mode m{};
    m.kx = kx;
    m.ky = ky;
    m.kz = kz;
    m.FTX = (m_tfp.m_freqMin + m_tfp.m_freqDiff * random()) * TwoPi;
    random(); // dummy FTY (don't remove)
    random(); // dummy FTZ (don't remove)
    // Translation angles, theta=0..2Pi and phi=0..Pi
    m.TAT = random() * TwoPi;
    random(); // dummy TAP (don't remove)
    // Phases: FPX, FPY and FPZ are drawn but not used (don't remove)
    random();
    random();
    random();
    m.FPXX = random() * TwoPi;
    m.FPYX = random() * TwoPi;
    m.FPZX = random() * TwoPi;
    m.FPXY = random() * TwoPi;
    m.FPYY = random() * TwoPi;
    m.FPZY = random() * TwoPi;
    m.FPXZ = random() * TwoPi;
    m.FPYZ = random() * TwoPi;
    m.FPZZ = random() * TwoPi;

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
      if (m_tfp.m_verbose > 0) {
        amrex::Print() << "   ZERO AMPLITUDE MODE " << kx << ky << kz << "\n";
      }
      return;
    }
    // Count modes that contribute
    count++;
    // Set amplitudes
    amrex::Real Ekh;
    if (m_tfp.m_spectrum_type == 1) {
      Ekh = 1.0 / kappa;
    } else if (m_tfp.m_spectrum_type == 2) {
      Ekh = 1.0 / (kappa * kappa);
    } else {
      Ekh = 1.0;
    }
    // div_free_forcing (assumed) needs another
    Ekh /= kappa;

    if (m_tfp.m_moderate_zero_modes == 1) {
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
    if (m_tfp.m_force_scale > 0.0) {
      m.FAX = scale * m_tfp.m_force_scale * px * Ekh / mp2;
      m.FAY = scale * m_tfp.m_force_scale * py * Ekh / mp2;
      m.FAZ = scale * m_tfp.m_force_scale * pz * Ekh / mp2;
    } else {
      m.FAX = scale * px * Ekh / mp2;
      m.FAY = scale * py * Ekh / mp2;
      m.FAZ = scale * pz * Ekh / mp2;
    }

    if (m_tfp.m_verbose > 1) {
      amrex::Print() << "   Mode";
      amrex::Print() << "   kappa = " << kx << " " << ky << " " << kz << " "
                     << kappa << " "
                     << std::sqrt(m.FAX * m.FAX + m.FAY * m.FAY + m.FAZ * m.FAZ)
                     << "\n";
      amrex::Print() << "   Amplitudes - A\n";
      amrex::Print() << m.FAX << " " << m.FAY << " " << m.FAZ << "\n";
      amrex::Print() << "   Frequencies\n";
      amrex::Print() << m.FTX << "\n";
      amrex::Print() << "   TAT\n";
      amrex::Print() << m.TAT << "\n";
      amrex::Print() << "   Amplitudes - AA\n";
      amrex::Print() << m.FPXX << " " << m.FPYX << " " << m.FPZX << "\n";
      amrex::Print() << m.FPXY << " " << m.FPYY << " " << m.FPZY << "\n";
      amrex::Print() << m.FPXZ << " " << m.FPYZ << " " << m.FPZZ << "\n";
    }
    modes.push_back(m);
  };

  int mode_count = 0;
  for (int kz = m_tfp.m_mode_start * zstep; kz <= m_tfp.m_nzmodes;
       kz += zstep) {
    for (int ky = m_tfp.m_mode_start * ystep; ky <= m_tfp.m_nymodes;
         ky += ystep) {
      for (int kx = m_tfp.m_mode_start * xstep; kx <= m_tfp.m_nxmodes;
           kx += xstep) {
        add(kx, ky, kz, 1.0, mode_count);
      }
    }
  }

  // Now let's break symmetry, have to assume high aspect ratio in z for now:
  // the modes between those above in z (zstep > 1 only when Lz is the
  // longest, so xstep = ystep = 1), at a reduced amplitude
  int reduced_mode_count = 0;
  for (int kz = 1; kz < zstep; ++kz) {
    for (int ky = m_tfp.m_mode_start; ky <= m_tfp.m_nymodes; ky += ystep) {
      for (int kx = m_tfp.m_mode_start; kx <= m_tfp.m_nxmodes; kx += xstep) {
        add(kx, ky, kz, m_tfp.m_forcing_epsilon, reduced_mode_count);
      }
    }
  }

  if (m_tfp.m_verbose > 0) {
    amrex::Print() << "mode_count = " << mode_count << "\n";
    amrex::Print() << "reduced_mode_count = " << reduced_mode_count << "\n";
    if (m_tfp.m_spectrum_type == 1) {
      amrex::Print() << "Spectrum type 1\n";
    } else if (m_tfp.m_spectrum_type == 2) {
      amrex::Print() << "Spectrum type 2\n";
    } else {
      amrex::Print() << "Spectrum type OTHER\n";
    }
  }

  m_modes.resize(modes.size());
  amrex::Gpu::copyAsync(
    amrex::Gpu::hostToDevice, modes.begin(), modes.end(), m_modes.begin());
  amrex::Gpu::streamSynchronize();

  if (m_tfp.m_verbose > 0) {
    amrex::Print()
      << "========================================================\n";
  }
  m_turbforcing_initialized = true;
}

// The force at the cell centres of bx, exactly: each mode's factor in a
// direction (a sin or cos of k x + phase) depends on that coordinate only,
// so the trig functions are evaluated on the box's lines (X, Y and Z: 5
// factors per mode each), the y and z factors are multiplied once per (j, k)
// with the amplitudes and the time factor (P: 6 per mode), and a cell sums
// 6 products per mode.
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

#if AMREX_SPACEDIM != 3
  // 3D only (init() asserts it); compiled in the codes' 2D builds too
  amrex::ignore_unused(geomdata, bx, time, force, rho);
  amrex::Abort("TurbForcing is 3D only");
#else
  const amrex::Real Lx = m_tfp.m_Lx;
  const amrex::Real Ly = m_tfp.m_Ly;
  const amrex::Real Lz = m_tfp.m_Lz;
  const amrex::Real forcetime = time + m_tfp.m_time_offset;
  const amrex::Real* problo = geomdata.ProbLo();
  const amrex::Real* dx = geomdata.CellSize();
  const amrex::Real x0 = problo[0];
  const amrex::Real y0 = problo[1];
  const amrex::Real z0 = problo[2];
  const amrex::Real hx = dx[0];
  const amrex::Real hy = dx[1];
  const amrex::Real hz = dx[2];

  const Mode* modes = m_modes.data();
  const auto nm = static_cast<int>(m_modes.size());
  if (nm == 0) {
    return;
  }
  const amrex::IntVect lo = bx.smallEnd();
  const amrex::IntVect hi = bx.bigEnd();

  // the factors on the lines: X(i, 5 m + c), Y(j, 5 m + c), Z(k, 5 m + c)
  amrex::FArrayBox xfab(
    amrex::Box({lo[0], 0, 0}, {hi[0], 5 * nm - 1, 0}), 1,
    amrex::The_Async_Arena());
  amrex::FArrayBox yfab(
    amrex::Box({lo[1], 0, 0}, {hi[1], 5 * nm - 1, 0}), 1,
    amrex::The_Async_Arena());
  amrex::FArrayBox zfab(
    amrex::Box({lo[2], 0, 0}, {hi[2], 5 * nm - 1, 0}), 1,
    amrex::The_Async_Arena());
  const auto X = xfab.array();
  const auto Y = yfab.array();
  const auto Z = zfab.array();
  amrex::ParallelFor(
    amrex::Box({lo[0], 0, 0}, {hi[0], nm - 1, 0}),
    [=] AMREX_GPU_DEVICE(int i, int m, int) noexcept {
      const Mode& md = modes[m];
      const amrex::Real x = x0 + (i + 0.5) * hx;
      const amrex::Real a = TwoPi * md.kx * x / Lx;
      X(i, 5 * m + 0, 0) = std::sin(a + md.FPXX);
      X(i, 5 * m + 1, 0) = std::sin(a + md.FPYX);
      X(i, 5 * m + 2, 0) = std::cos(a + md.FPYX);
      X(i, 5 * m + 3, 0) = std::sin(a + md.FPZX);
      X(i, 5 * m + 4, 0) = std::cos(a + md.FPZX);
    });
  amrex::ParallelFor(
    amrex::Box({lo[1], 0, 0}, {hi[1], nm - 1, 0}),
    [=] AMREX_GPU_DEVICE(int j, int m, int) noexcept {
      const Mode& md = modes[m];
      const amrex::Real y = y0 + (j + 0.5) * hy;
      const amrex::Real a = TwoPi * md.ky * y / Ly;
      Y(j, 5 * m + 0, 0) = std::sin(a + md.FPXY);
      Y(j, 5 * m + 1, 0) = std::cos(a + md.FPXY);
      Y(j, 5 * m + 2, 0) = std::sin(a + md.FPYY);
      Y(j, 5 * m + 3, 0) = std::sin(a + md.FPZY);
      Y(j, 5 * m + 4, 0) = std::cos(a + md.FPZY);
    });
  amrex::ParallelFor(
    amrex::Box({lo[2], 0, 0}, {hi[2], nm - 1, 0}),
    [=] AMREX_GPU_DEVICE(int k, int m, int) noexcept {
      const Mode& md = modes[m];
      const amrex::Real z = z0 + (k + 0.5) * hz;
      const amrex::Real a = TwoPi * md.kz * z / Lz;
      Z(k, 5 * m + 0, 0) = std::sin(a + md.FPXZ);
      Z(k, 5 * m + 1, 0) = std::cos(a + md.FPXZ);
      Z(k, 5 * m + 2, 0) = std::sin(a + md.FPYZ);
      Z(k, 5 * m + 3, 0) = std::cos(a + md.FPYZ);
      Z(k, 5 * m + 4, 0) = std::sin(a + md.FPZZ);
    });

  // the y-z products, with the amplitudes and the time factor: P(6 m + c,
  // j, k), a mode's 6 values contiguous
  amrex::FArrayBox pfab(
    amrex::Box({0, lo[1], lo[2]}, {6 * nm - 1, hi[1], hi[2]}), 1,
    amrex::The_Async_Arena());
  const auto P = pfab.array();
  amrex::ParallelFor(
    amrex::Box({0, lo[1], lo[2]}, {nm - 1, hi[1], hi[2]}),
    [=] AMREX_GPU_DEVICE(int m, int j, int k) noexcept {
      const Mode& md = modes[m];
      const amrex::Real xT = std::cos(md.FTX * forcetime + md.TAT);
      const amrex::Real SyXY = Y(j, 5 * m + 0, 0);
      const amrex::Real CyXY = Y(j, 5 * m + 1, 0);
      const amrex::Real SyYY = Y(j, 5 * m + 2, 0);
      const amrex::Real SyZY = Y(j, 5 * m + 3, 0);
      const amrex::Real CyZY = Y(j, 5 * m + 4, 0);
      const amrex::Real CzXZ = Z(k, 5 * m + 1, 0);
      const amrex::Real SzXZ = Z(k, 5 * m + 0, 0);
      const amrex::Real SzYZ = Z(k, 5 * m + 2, 0);
      const amrex::Real CzYZ = Z(k, 5 * m + 3, 0);
      const amrex::Real SzZZ = Z(k, 5 * m + 4, 0);
      const amrex::Real ax = xT * md.FAX * TwoPi;
      const amrex::Real ay = xT * md.FAY * TwoPi;
      const amrex::Real az = xT * md.FAZ * TwoPi;
      // f0 = SxZX A0 - SxYX B0, f1 = SxXX A1 - CxZX B1, f2 = CxYX A2 - SxXX B2
      P(6 * m + 0, j, k) = az * (md.ky / Ly) * CyZY * SzZZ;
      P(6 * m + 1, j, k) = ay * (md.kz / Lz) * SyYY * CzYZ;
      P(6 * m + 2, j, k) = ax * (md.kz / Lz) * SyXY * CzXZ;
      P(6 * m + 3, j, k) = az * (md.kx / Lx) * SyZY * SzZZ;
      P(6 * m + 4, j, k) = ay * (md.kx / Lx) * SyYY * SzYZ;
      P(6 * m + 5, j, k) = ax * (md.ky / Ly) * CyXY * SzXZ;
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
#endif
}

} // namespace pele::physics::turbforcing
