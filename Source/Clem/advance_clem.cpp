/**
 * advance_clem.cpp: the step of the CLEM model inside PeleC.
 *
 *   PeleC::AdvanceClem  called by the CLEM path of the MOL advance
 *                       (PeleC::do_mol_advance), after the corrector
 *
 * The LES solves rho, rho u, rho E; the CLEM solves Y and T on the lines, in
 * a Lagrangian formulation. One step of a level is, in this order:
 *
 *      the halo of the level above is filled          (multiresolution/)
 *      from the lines of this level at the old time
 *   1. ForwardCoupling: isentropic pressure change    (coupling/)
 *   2. DiffusionStirringReactor: diffusion, stirring  (reactor/)
 *      and reaction along the lines
 *   3. Splice: transport of the lines by the LES      (splicing/)
 *      mass flux, in the order of the policy
 *   4. Regrid: n_lem equal-mass elements per line     (regridding/)
 *   5. BackwardCoupling: conserved-delta write-back    (coupling/)
 *   6. AnchorLineEnergy: the lines take the energy    (coupling/)
 *      of their cell
 *
 * The step ends with the regrid, so between steps every line of every level
 * holds n_lem equal-mass elements: what the line operators, the halo and the
 * average down assume.
 *
 * The LES of a CLEM build does not react (I_R = 0, pelec.do_react ignored).
 * On entry the MOL advance has left
 *   S_new = U^n + dt F_AD ,   f_ad = F_AD, the advection-diffusion forcing
 * and AdvanceClem replaces rho Y_k and rho e of S_new by what the lines
 * return: S_new = U^{n+1}. Which processes act along the lines is clem.do_*
 * (definitions/switches.H).
 *
 * Log (pelec.v): 1 prints four lines per level and step, 2 adds a fifth with
 * the secondary numbers. The legend is printed once, at the first step.
 */
#include "PeleC.H"
#include "IndexDefines.H"

#include "kolmogorov_scale.H"
#include "stirring_rate.H"
#include "particle_container.H"
#include "setup.H"
#include "splicer.H"

namespace {

constexpr const char* clem_log_legend =
  "CLEM log, per level and step (pelec.v >= 1):\n"
  "  turb : nu_T of the LES closure [cm^2/s]; smallest Kolmogorov scale eta [cm] and the\n"
  "         largest Delta/eta; cells with stirring, triplet maps applied\n"
  "  lines: sub-steps per line; lines capped at max_substeps; elements with Y < 0 clipped;\n"
  "         dE = relative drift of the energy the line operators conserve (e at constant\n"
  "         volume, h at constant pressure); CVODE RHS evals per element\n"
  "  mass : splice = relative mass balance of the splice; export = largest fraction a cell\n"
  "         sends out; regrid = elements +added/-removed; defect = max |m_line/(rho V) - 1|\n"
  "  back : dV = volume renormalisation |f - 1|; proj = species projection onto rho;\n"
  "         anchor = largest line-energy shift [K]; dT_LES = largest change of the LES T by\n"
  "         the write-back [K] and its cell; gap = max |T_line - T_LES| [K]\n"
  "  more : (pelec.v >= 2) stirring rate Lambda and spacing dt_stir, run-average triplet\n"
  "         maps per line and step, halo of the level above, splice inflow/outflow [g],\n"
  "         energy the anchor moved / energy of the lines [erg]\n";

amrex::Real
Ratio(const amrex::Real a, const amrex::Real b)
{
  return (b > 0.0) ? a / b : 0.0;
}

// the largest |after - before| over the level, and the cell where it is: the
// lowest rank that holds the maximum sends its cell to the others
amrex::Real
LargestChange(const amrex::MultiFab& before, const amrex::MultiFab& after, const int after_comp,
              amrex::IntVect& where)
{
  amrex::Real local = 0.0;
  where             = amrex::IntVect(0);
  for (amrex::MFIter mfi(after); mfi.isValid(); ++mfi) {
    const amrex::Box& bx = mfi.validbox();
    const auto& old_val  = before.const_array(mfi);
    const auto& new_val  = after.const_array(mfi, after_comp);
    for (amrex::IntVect iv = bx.smallEnd(); iv <= bx.bigEnd(); bx.next(iv)) {
      const amrex::Real d = std::abs(new_val(iv) - old_val(iv));
      if (!(d <= local)) { // a NaN is the largest change of all
        local = std::isfinite(d) ? d : 1.0e300;
        where = iv;
      }
    }
  }
  amrex::Real global = local;
  amrex::ParallelDescriptor::ReduceRealMax(global);
  int owner = (local == global) ? amrex::ParallelDescriptor::MyProc()
                                : amrex::ParallelDescriptor::NProcs();
  amrex::ParallelDescriptor::ReduceIntMin(owner);
  amrex::ParallelDescriptor::Bcast(where.begin(), AMREX_SPACEDIM, owner);
  return global;
}

} // namespace

void
PeleC::AdvanceClem(amrex::Real /*time*/, const amrex::Real dt, const amrex::MultiFab& /*f_ad*/)
{
  BL_PROFILE("PeleC::AdvanceClem()");

  amrex::MultiFab& S_new       = get_new_data(State_Type);
  const amrex::MultiFab& S_old = get_old_data(State_Type);

  const clem::LesComps comps{URHO, UMX, UEDEN, UEINT, UTEMP, UFS};
  const clem::setup::CouplingType coupling;

  const bool log      = verbose != 0;
  const bool log_more = verbose >= 2;
  static bool legend_printed = false;
  if (log && !legend_printed) {
    amrex::Print() << clem_log_legend;
    legend_printed = true;
  }

  // The temperature of S_new is still that of the predictor
  computeTemp(S_new, 0);
  ProbeClem("LES after the MOL step");

  // Only if the lines are stirred (clem.do_stirring):
  // the Kolmogorov scale of the cells, eta = (nu^3 / eps)^(1/4), from the
  // subgrid dissipation of the LES closure (clem_eps) and the molecular
  // viscosity of S_new: the smallest eddy of the stirring; and the stirring
  // rate: the events per unit length that give the D_T = nu_T / Sc_T of the
  // closure (clem_nu_t, left by the MOL stages), and the mean time between
  // the events of each line, dt_stir = 1 / (Lambda L)
  const bool stirring_on = ClemPC->GetSwitches().stirring;
  clem::KolmogorovDiagnostics kolmogorov;
  clem::StirringDiagnostics stirring;
  if (stirring_on) {
    kolmogorov = clem::KolmogorovScale(S_new, clem_eps, clem_eta, comps, geom.CellSize(0),
                                       trans_parms.device_parm());
    stirring = clem::StirringRate(clem_nu_t, clem_eta, clem_lambda, clem_dt_stir, geom, dt);
  }

  // The conserved filter of the lines before the CLEM step
  amrex::MultiFab conserved_pre;
  if (clem::setup::couple_back) {
    conserved_pre.define(grids, dmap, NUM_SPECIES + 1, 0);
    clem::ConservedSnapshot(*ClemPC, level, conserved_pre);
  }

  // The halo of the level above: a copy of the lines of this level at the old
  // time, before anything changes them; and the level above starts the sum of
  // its transfers over its substeps
  const bool has_finer = level < parent->finestLevel();
  if (has_finer) {
    getLevel(level + 1).clem_halo.FillFromCoarse(*ClemPC, level + 1);
    for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
      getLevel(level + 1).clem_mass_transfer[dir].setVal(0.0);
    }
  }

  // The mass through the faces of this level in this step, for the reflux of
  // the lines of the level below
  for (int dir = 0; dir < AMREX_SPACEDIM; dir++) {
    amrex::MultiFab::Saxpy(clem_mass_transfer[dir], dt, clem_mass_flux[dir], 0, 0, 1, 0);
  }

  // 1. isentropic pressure change: the elements adopt the LES pressure
  coupling.ForwardCoupling(*ClemPC, level, S_new, comps);
  ProbeClem("after the forward coupling");

  // 2. diffusion, stirring and reaction along the lines of this level. The
  // change of [rho e]_c they make is what the LES energy equation does not
  // have (setup::energy_coupling = LesPlusSubgrid)
  amrex::MultiFab subgrid_energy(grids, dmap, 1, 0);
  amrex::MultiFab conserved_subgrid(grids, dmap, NUM_SPECIES + 1, 0);
  clem::ConservedSnapshot(*ClemPC, level, conserved_subgrid);
  amrex::MultiFab::Copy(subgrid_energy, conserved_subgrid, NUM_SPECIES, 0, 1, 0);

  const clem::LineDiagnostics lines = ClemPC->DiffusionStirringReactor( level, dt, trans_parms.device_parm(), clem_eta, clem_dt_stir);

  clem::ConservedSnapshot(*ClemPC, level, conserved_subgrid);
  amrex::MultiFab::LinComb(subgrid_energy, 1.0, conserved_subgrid, NUM_SPECIES, -1.0,  subgrid_energy, 0, 0, 1, 0);
  ProbeClem("after the line operators");

  // 3. splicing: the lines follow the mass flux of this step. Sborder holds
  // the LES state with its ghost cells, the source of the inflow
  const clem::SpliceDiagnostics splice = clem::Splice( *ClemPC, level, dt, clem_mass_flux, Sborder, comps, parent->levelSteps(level));
  ProbeClem("after the splice");

  // 4. regridding: every line back to n_lem elements of equal mass
  const clem::setup::RegridderType regridder;
  const clem::RegridDiagnostics regrid = regridder.Regrid(*ClemPC, level);
  ProbeClem("after the regrid");

  const amrex::Real mass_defect = clem::setup::check_mass_flux
                                    ? clem::LineMassDefect(*ClemPC, level, S_new, URHO)
                                    : -1.0;

  // 5. conserved-delta write-back: the lines return rho Y_k and rho e
  amrex::MultiFab temp_before;
  if (log && clem::setup::couple_back) {
    temp_before.define(grids, dmap, 1, 0);
    amrex::MultiFab::Copy(temp_before, S_new, UTEMP, 0, 1, 0);
  }
  clem::CouplingDiagnostics back;
  if (clem::setup::couple_back) {
    back = coupling.BackwardCoupling(*ClemPC, level, S_new, S_old, conserved_pre,
                                     subgrid_energy, comps);
  }
  computeTemp(S_new, 0);

  // 6. the lines take the energy of their cell
  clem::AnchorDiagnostics anchor;
  if (clem::setup::couple_back && clem::setup::anchor_line_energy) {
    anchor = clem::AnchorLineEnergy(*ClemPC, level, S_new, comps);
  }
  ProbeClem("after the write-back");

  // ---- log ------------------------------------------------------------------
  if (!log && !clem::setup::check_mass_flux) {
    return;
  }
  const std::string tag = "CLEM L" + std::to_string(level) + " ";
  constexpr int digits  = 3;

  if (log) {
    const auto n_cells = static_cast<amrex::Real>(clem_nu_t.boxArray().numPts());
    { // amrex::Print writes when it goes out of scope
      amrex::Print out;
      out.SetPrecision(digits) << tag << "turb : nu_T max " << clem_nu_t.max(0) << " mean "
                               << clem_nu_t.sum(0) / n_cells;
      if (stirring_on) {
        out << " | eta min " << kolmogorov.eta_min << " Delta/eta "
            << kolmogorov.delta_over_eta_max << " | stirred " << stirring.n_stirred << " cells, "
            << lines.stir_events << " maps\n";
      } else {
        out << " | stirring off\n";
      }
    }

    amrex::Print().SetPrecision(digits)
      << tag << "lines: substeps max " << lines.max_substeps << " mean "
      << Ratio(static_cast<amrex::Real>(lines.total_substeps), static_cast<amrex::Real>(lines.n_lines))
      << " | capped " << lines.n_capped << " clipped " << lines.n_clipped << " | dE "
      << lines.drift_energy << " | RHS mean "
      << Ratio(static_cast<amrex::Real>(lines.rhs_evals), static_cast<amrex::Real>(lines.n_reacted))
      << " max " << lines.max_rhs_evals << "\n";
  }

  {
    amrex::Print out;
    out.SetPrecision(digits) << tag << "mass : ";
    if (log) {
      out << "splice "
          << Ratio(splice.mass_after - splice.mass_before - splice.mass_in + splice.mass_out,
                   splice.mass_before)
          << " export " << splice.max_export << " | regrid +" << regrid.n_added << " -"
          << regrid.n_removed;
    }
    if (clem::setup::check_mass_flux) {
      out << (log ? " | " : "") << "defect " << mass_defect;
    }
    out << "\n";
  }

  if (!log) {
    return;
  }

  if (clem::setup::couple_back) {
    amrex::IntVect where;
    const amrex::Real dT_les = LargestChange(temp_before, S_new, UTEMP, where);
    amrex::Print().SetPrecision(digits)
      << tag << "back : dV " << back.max_volume_defect << " proj " << back.max_projection
      << " | anchor " << anchor.max_shift << " K | dT_LES " << dT_les << " K at " << where
      << " | gap " << clem::LineTemperatureGap(*ClemPC, level, S_new, UTEMP) << " K\n";
  }

  if (log_more) {
    // the triplet maps of this level since the start of the run (every rank
    // keeps the same, already reduced, sums)
    static amrex::Vector<amrex::Long> total_events;
    static amrex::Vector<amrex::Long> total_line_steps;
    if (static_cast<int>(total_events.size()) <= level) {
      total_events.resize(level + 1, 0);
      total_line_steps.resize(level + 1, 0);
    }
    total_events[level] += lines.stir_events;
    total_line_steps[level] += lines.n_lines;

    amrex::Print out;
    out.SetPrecision(digits) << tag << "more : Lambda max " << stirring.lambda_max << " dt_stir min "
                             << stirring.dt_stir_min << " maps/line/step "
                             << Ratio(static_cast<amrex::Real>(total_events[level]),
                                      static_cast<amrex::Real>(total_line_steps[level]));
    if (has_finer) {
      const clem::HaloManager& halo = getLevel(level + 1).clem_halo;
      out << " | halo L" << level + 1 << " " << halo.NumHaloCells() << " cells";
    }
    out << " | splice in " << splice.mass_in << " out " << splice.mass_out << " | anchor moved "
        << anchor.energy_moved << " of " << anchor.energy_line << " erg\n";
  }
}
