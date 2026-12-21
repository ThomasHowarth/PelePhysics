#ifndef TURBFORCING_H
#define TURBFORCING_H

#include <AMReX_ParmParse.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Geometry.H>
#include <AMReX_GpuContainers.H>

namespace pele::physics::turbforcing {

// A forced Fourier mode: its wavenumbers (in periods per length), and the
// frequency, translation angle, amplitudes and phases drawn for it
struct Mode
{
  int kx;
  int ky;
  int kz;
  // frequency and translation angle (time)
  amrex::Real FTX;
  amrex::Real TAT;
  // amplitudes
  amrex::Real FAX;
  amrex::Real FAY;
  amrex::Real FAZ;
  // sin and cos of the phases, at [3 a + b] the phase in direction b of the
  // term of amplitude a (x, y, z = 0, 1, 2)
  amrex::GpuArray<amrex::Real, 9> sinFP;
  amrex::GpuArray<amrex::Real, 9> cosFP;
};

struct TurbForcing
{
public:
  TurbForcing() = default;

  // draws the modes (3D only)
  void init(amrex::GeometryData const& geomdata);

  // builds the forcing term
  // note: a_rho_incompressible is unused if a_incompressible
  // == false.
  void addTurbVelForces(
    amrex::GeometryData const& geomdata,
    const amrex::Box& bx,
    const amrex::Real& a_time,
    amrex::Array4<amrex::Real> const& force,
    amrex::Array4<const amrex::Real> const& rho,
    const int a_incompressible,
    const amrex::Real a_rho_incompressible = -1.0);

private:
  // the forced periods (Lz with hack_lz) and the time offset
  amrex::Real m_Lx = 0.0;
  amrex::Real m_Ly = 0.0;
  amrex::Real m_Lz = 0.0;
  amrex::Real m_time_offset = 0.0;
  // the forced modes, in the order init() drew them, which is the order
  // addTurbVelForces() sums them in
  amrex::Gpu::DeviceVector<Mode> m_modes;
  bool m_turbforcing_initialized = false;
};

} // namespace pele::physics::turbforcing

#endif
