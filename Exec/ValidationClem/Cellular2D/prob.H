/**
 * Cellular2D: a 2D cellular detonation in the frame of its leading shock.
 *
 * As ZND1D (../ZND1D): the fresh mixture enters through the low-x boundary
 * at u = D_CJ (Inflow, bcnormal), crosses the shock held near x_shock and
 * leaves through the high-x boundary (FOExtrap), between slip walls in y.
 * At t = 0 the ZND solution of znd.py is stacked over the width: the fresh
 * state for x < x_shock, the ZND profile at x - x_shock behind it. Circular
 * hot spots on the shock (prob.hs_*) disturb the planar front, from which the
 * cellular structure develops.
 */
#ifndef PROB_H
#define PROB_H

#include <AMReX_ParmParse.H>
#include <AMReX_Geometry.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_REAL.H>
#include <AMReX_GpuMemory.H>

#include "PeleC.H"
#include "IndexDefines.H"
#include "PelePhysics.H"
#include "Tagging.H"
#include "ProblemSpecificFunctions.H"
#include "prob_parm.H"

// the ZND state at the distance d behind the shock, linear in the table; the
// last row beyond it. v has znd_ncol entries
AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
void
znd_state(const amrex::Real d, const ProbParmDevice& pp, amrex::Real* v)
{
  const int n = pp.znd_N;
  int lo      = 0;
  amrex::Real w = 0.0;
  if (d >= pp.d_znd_x[n - 1]) {
    lo = n - 2;
    w  = 1.0;
  } else if (d > pp.d_znd_x[0]) {
    // bisection: the table is sorted
    int hi = n - 1;
    while (hi - lo > 1) {
      const int mid = (lo + hi) / 2;
      if (pp.d_znd_x[mid] <= d) {
        lo = mid;
      } else {
        hi = mid;
      }
    }
    w = (d - pp.d_znd_x[lo]) / (pp.d_znd_x[lo + 1] - pp.d_znd_x[lo]);
  }
  for (int c = 0; c < znd_ncol; ++c) {
    const amrex::Real a = pp.d_znd_v[c * n + lo];
    const amrex::Real b = pp.d_znd_v[c * n + lo + 1];
    v[c]                = a + w * (b - a);
  }
}

// the conserved state of (rho, T, u along x, Y_k); e from the EOS of the build
AMREX_GPU_HOST_DEVICE
AMREX_FORCE_INLINE
void
znd_conserved(
  const amrex::Real rho,
  const amrex::Real T,
  const amrex::Real u,
  const amrex::Real* Y_in,
  amrex::Real* s)
{
  auto eos = pele::physics::PhysicsType::eos();
  amrex::Real Y[NUM_SPECIES];
  amrex::Real sum = 0.0;
  for (int n = 0; n < NUM_SPECIES; ++n) {
    Y[n] = amrex::max<amrex::Real>(Y_in[n], 0.0);
    sum += Y[n];
  }
  for (amrex::Real& y : Y) {
    y /= sum;
  }
  amrex::Real e = 0.0;
  eos.RTY2E(rho, T, Y, e);
  s[URHO]  = rho;
  s[UMX]   = rho * u;
  s[UMY]   = 0.0;
  s[UMZ]   = 0.0;
  s[UEINT] = rho * e;
  s[UEDEN] = rho * (e + 0.5 * u * u);
  s[UTEMP] = T;
  for (int n = 0; n < NUM_SPECIES; ++n) {
    s[UFS + n] = rho * Y[n];
  }
}

AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void
pc_initdata(
  int i,
  int j,
  int k,
  amrex::Array4<amrex::Real> const& state,
  amrex::GeometryData const& geomdata,
  ProbParmDevice const& prob_parm)
{
  const amrex::Real* prob_lo = geomdata.ProbLo();
  const amrex::Real* dx      = geomdata.CellSize();
  const amrex::Real x        = prob_lo[0] + (i + 0.5) * dx[0];

  const amrex::Real y        = prob_lo[1] + (j + 0.5) * dx[1];

  // the planar ZND state: fresh ahead of the shock, the table behind it
  amrex::Real v[znd_ncol];
  if (x < prob_parm.x_shock) {
    v[znd_rho] = prob_parm.fresh_state[URHO];
    v[znd_T]   = prob_parm.fresh_state[UTEMP];
    v[znd_u]   = prob_parm.fresh_state[UMX] / prob_parm.fresh_state[URHO];
    for (int n = 0; n < NUM_SPECIES; ++n) {
      v[znd_Y0 + n] = prob_parm.fresh_state[UFS + n] / prob_parm.fresh_state[URHO];
    }
  } else {
    znd_state(x - prob_parm.x_shock, prob_parm, v);
  }

  // a hot spot: p and T raised, the composition and velocity kept
  for (int h = 0; h < prob_parm.hs_n; ++h) {
    const amrex::Real rx = x - prob_parm.x_shock;
    const amrex::Real ry = y - prob_parm.hs_y[h];
    if (rx * rx + ry * ry < prob_parm.hs_r * prob_parm.hs_r) {
      auto eos = pele::physics::PhysicsType::eos();
      eos.PYT2R(prob_parm.hs_p, &v[znd_Y0], prob_parm.hs_T, v[znd_rho]);
      v[znd_T] = prob_parm.hs_T;
      break;
    }
  }

  amrex::Real s[NVAR] = {0.0};
  znd_conserved(v[znd_rho], v[znd_T], v[znd_u], &v[znd_Y0], s);
  for (int n = 0; n < NVAR; ++n) {
    state(i, j, k, n) = s[n];
  }
}

// the inflow: the fresh mixture at u = D_CJ through the low-x face. The other
// boundaries are FOExtrap or SlipWall and do not call this
AMREX_GPU_DEVICE
AMREX_FORCE_INLINE
void
bcnormal(
  const amrex::Real* /*x[AMREX_SPACEDIM]*/,
  const amrex::Real s_int[NVAR],
  amrex::Real s_ext[NVAR],
  const int idir,
  const int sgn,
  const amrex::Real /*time*/,
  amrex::GeometryData const& /*geomdata*/,
  ProbParmDevice const& prob_parm,
  const amrex::GpuArray<amrex::Real, AMREX_SPACEDIM>& /*turb_fluc*/)
{
  if (idir == 0 && sgn == 1) {
    for (int n = 0; n < NVAR; ++n) {
      s_ext[n] = prob_parm.fresh_state[n];
    }
  } else {
    for (int n = 0; n < NVAR; ++n) {
      s_ext[n] = s_int[n];
    }
  }
}

void pc_prob_close();

using ProblemSpecificFunctions = DefaultProblemSpecificFunctions;

#endif
