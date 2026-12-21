#include <TurbForcing.H>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>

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

// Mode m's contribution to the force at (x, y, z) at time t, added to f:
// the curl of a vector potential, so divergence-free
AMREX_GPU_DEVICE AMREX_FORCE_INLINE void
add_mode(
  const Mode& m,
  const amrex::Real x,
  const amrex::Real y,
  const amrex::Real z,
  const amrex::Real t,
  const amrex::Real Lx,
  const amrex::Real Ly,
  const amrex::Real Lz,
  amrex::Real* f)
{
  const int kx = m.kx;
  const int ky = m.ky;
  const int kz = m.kz;
  const amrex::Real xT = std::cos(m.FTX * t + m.TAT);

  f[0] +=
    xT * (m.FAZ * TwoPi * (ky / Ly) * std::sin(TwoPi * kx * x / Lx + m.FPZX) *
            std::cos(TwoPi * ky * y / Ly + m.FPZY) *
            std::sin(TwoPi * kz * z / Lz + m.FPZZ) -
          m.FAY * TwoPi * (kz / Lz) * std::sin(TwoPi * kx * x / Lx + m.FPYX) *
            std::sin(TwoPi * ky * y / Ly + m.FPYY) *
            std::cos(TwoPi * kz * z / Lz + m.FPYZ));

  f[1] +=
    xT * (m.FAX * TwoPi * (kz / Lz) * std::sin(TwoPi * kx * x / Lx + m.FPXX) *
            std::sin(TwoPi * ky * y / Ly + m.FPXY) *
            std::cos(TwoPi * kz * z / Lz + m.FPXZ) -
          m.FAZ * TwoPi * (kx / Lx) * std::cos(TwoPi * kx * x / Lx + m.FPZX) *
            std::sin(TwoPi * ky * y / Ly + m.FPZY) *
            std::sin(TwoPi * kz * z / Lz + m.FPZZ));

  f[2] +=
    xT * (m.FAY * TwoPi * (kx / Lx) * std::cos(TwoPi * kx * x / Lx + m.FPYX) *
            std::sin(TwoPi * ky * y / Ly + m.FPYY) *
            std::sin(TwoPi * kz * z / Lz + m.FPYZ) -
          m.FAX * TwoPi * (ky / Ly) * std::sin(TwoPi * kx * x / Lx + m.FPXX) *
            std::cos(TwoPi * ky * y / Ly + m.FPXY) *
            std::sin(TwoPi * kz * z / Lz + m.FPXZ));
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

  // Tuned by Andrew Aspden, change at own risk!
  // fast force coarsening factor
  pp.query("ff_factor", m_tfp.m_ff_factor);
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

  const amrex::Real Lx = m_tfp.m_Lx;
  const amrex::Real Ly = m_tfp.m_Ly;
  const amrex::Real Lz = m_tfp.m_Lz;
  const amrex::Real forcetime = time + m_tfp.m_time_offset;

  const amrex::Real* problo = geomdata.ProbLo();
  auto const& dx = geomdata.CellSize();

  //
  // Construct force at fewer points and then interpolate.
  // This is much faster on CPU.
  //

  const amrex::Real hx = dx[0];
  const amrex::Real hy = dx[1];
  const amrex::Real hz = dx[2];

  // coarse cell size
  const int ff_factor = m_tfp.m_ff_factor;
  const amrex::Real ff_hx = hx * ff_factor;
  const amrex::Real ff_hy = hy * ff_factor;
  const amrex::Real ff_hz = hz * ff_factor;

  // The coarse nodes are every ff_factor-th face of the domain's cells:
  // coarse node I is on the face of fine cell I*ff_factor, whichever box is
  // filled, so that the force does not depend on the box (a tile, a box with
  // ghost cells, ...). A fine cell i lies between the coarse nodes
  // coarsen(i) and coarsen(i)+1 (coarsen rounds down, below index 0 too).
  const amrex::Box ffbx(
    amrex::coarsen(bx.smallEnd(), ff_factor),
    amrex::coarsen(bx.bigEnd(), ff_factor) + 1);
  const amrex::IntVect ff_lo = ffbx.smallEnd();
  const int ff_ilo = ff_lo[0];
  const int ff_jlo = ff_lo[1];
  const int ff_klo = ff_lo[2];
  // the fine cell whose low face is the first coarse node, and its position
  const amrex::IntVect lo = ff_lo * ff_factor;
  const int ilo = lo[0];
  const int jlo = lo[1];
  const int klo = lo[2];
  const amrex::GpuArray<const amrex::Real, AMREX_SPACEDIM> xlo = {AMREX_D_DECL(
    problo[0] + hx * static_cast<amrex::Real>(ilo),
    problo[1] + hy * static_cast<amrex::Real>(jlo),
    problo[2] + hz * static_cast<amrex::Real>(klo))};

  // allocate coarse force array
  amrex::FArrayBox ff_force(ffbx, AMREX_SPACEDIM, amrex::The_Async_Arena());
  const auto& ffarr = ff_force.array();

  // Construct node-based coarse forcing: the sum of the modes
  const Mode* modes = m_modes.data();
  const auto nmodes = static_cast<int>(m_modes.size());
  amrex::ParallelFor(ffbx, [=] AMREX_GPU_DEVICE(int i, int j, int k) noexcept {
    const amrex::Real z = xlo[2] + ff_hz * (k - ff_klo);
    const amrex::Real y = xlo[1] + ff_hy * (j - ff_jlo);
    const amrex::Real x = xlo[0] + ff_hx * (i - ff_ilo);

    amrex::Real f[AMREX_SPACEDIM] = {0.0};
    for (int m = 0; m < nmodes; ++m) {
      add_mode(modes[m], x, y, z, forcetime, Lx, Ly, Lz, f);
    }
    for (int n = 0; n < AMREX_SPACEDIM; ++n) {
      ffarr(i, j, k, n) = f[n];
    }
  });

  // Now interpolate onto fine grid (the same stream: after the coarse force),
  // times the density: rho_incompressible, or (0 when compressible) rho
  const amrex::Real rho_incompressible =
    (a_incompressible != 0) ? a_rho_incompressible : 0.0;
  amrex::ParallelFor(
    bx, AMREX_SPACEDIM,
    [=] AMREX_GPU_DEVICE(int i, int j, int k, int n) noexcept {
      const int ff_k = amrex::coarsen(k, ff_factor);
      const int ff_j = amrex::coarsen(j, ff_factor);
      const int ff_i = amrex::coarsen(i, ff_factor);

      const amrex::Real zd =
        (hz * (k - klo + 0.5) - ff_hz * (ff_k - ff_klo)) / ff_hz;
      const amrex::Real yd =
        (hy * (j - jlo + 0.5) - ff_hy * (ff_j - ff_jlo)) / ff_hy;
      const amrex::Real xd =
        (hx * (i - ilo + 0.5) - ff_hx * (ff_i - ff_ilo)) / ff_hx;

      const amrex::Real ff00 = ffarr(ff_i, ff_j, ff_k, n) * (1. - xd) +
                               ffarr(ff_i + 1, ff_j, ff_k, n) * xd;
      const amrex::Real ff01 = ffarr(ff_i, ff_j, ff_k + 1, n) * (1. - xd) +
                               ffarr(ff_i + 1, ff_j, ff_k + 1, n) * xd;
      const amrex::Real ff10 = ffarr(ff_i, ff_j + 1, ff_k, n) * (1. - xd) +
                               ffarr(ff_i + 1, ff_j + 1, ff_k, n) * xd;
      const amrex::Real ff11 = ffarr(ff_i, ff_j + 1, ff_k + 1, n) * (1. - xd) +
                               ffarr(ff_i + 1, ff_j + 1, ff_k + 1, n) * xd;
      const amrex::Real ff = (ff00 * (1. - yd) + ff10 * yd) * (1. - zd) +
                             (ff01 * (1. - yd) + ff11 * yd) * zd;

      const amrex::Real r =
        (rho_incompressible > 0.0) ? rho_incompressible : rho(i, j, k);
      force(i, j, k, n) += r * ff;
    });
}

} // namespace pele::physics::turbforcing
