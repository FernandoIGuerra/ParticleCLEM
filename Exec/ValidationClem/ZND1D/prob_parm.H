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
