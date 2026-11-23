#ifndef PROB_PARM_H
#define PROB_PARM_H

#include <AMReX_REAL.H>
#include <AMReX_GpuQualifiers.H>
#include <AMReX_GpuMemory.H>

// ZND columns after the distance: rho, T, u, p, then the NUM_SPECIES Y_k
constexpr int znd_rho  = 0;
constexpr int znd_T    = 1;
constexpr int znd_u    = 2;
constexpr int znd_p    = 3;
constexpr int znd_Y0   = 4;
constexpr int znd_ncol = znd_Y0 + NUM_SPECIES;

struct ProbParmDevice
{
  // the leading shock at t = 0, and the upstream (fresh) state: the inflow
  // of the shock-attached frame, entering at u = D_CJ
  amrex::Real x_shock = 0.0;
  amrex::GpuArray<amrex::Real, NVAR> fresh_state = {{0.0}};

  // the ZND table: d_znd_x[i] the distance behind the shock, d_znd_v the
  // znd_ncol columns, column-major (column c of row i at c * znd_N + i)
  int znd_N               = 0;
  amrex::Real* d_znd_x    = nullptr;
  amrex::Real* d_znd_v    = nullptr;

  // the hot spots that disturb the planar front at t = 0: circles of radius
  // hs_r centred at (x_shock, hs_y[n]), at pressure hs_p and temperature hs_T
  // (hs_p_factor p_0, hs_T_factor T_0), with the composition and velocity of
  // the ZND (or fresh) state they replace
  static constexpr int hs_max = 16;
  int hs_n          = 0;
  amrex::Real hs_r  = 0.0;
  amrex::Real hs_p  = 0.0;
  amrex::Real hs_T  = 0.0;
  amrex::GpuArray<amrex::Real, hs_max> hs_y = {{0.0}};
};

struct ProbParmHost
{
  amrex::Vector<amrex::Real> h_znd_x;
  amrex::Vector<amrex::Real> h_znd_v;
  amrex::Gpu::DeviceVector<amrex::Real> znd_x;
  amrex::Gpu::DeviceVector<amrex::Real> znd_v;
  ProbParmHost() : znd_x(0), znd_v(0) {}
};

#endif
