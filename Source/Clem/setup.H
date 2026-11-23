/**
 * Compile-time setup of the CLEM model: every choice that defines what a
 * build evaluates lives here, and only the choices. The options of each
 * choice, what they mean and the class each one selects are in definitions/.
 */
#ifndef CLEM_SETUP_H
#define CLEM_SETUP_H

#include <AMReX_REAL.H>

#include "ReactorTypes.H"

#include "coupling_model.H"
#include "diffusion_model.H"
#include "les_model.H"
#include "regridder_model.H"
#include "reindexer_model.H"

namespace clem::setup {

// number of LEM elements on the line of one LES cell
static constexpr int n_lem = 12;

// ---- coupling between the LES and the lines (definitions/coupling_model.H) -----
// This object has all the function needed to perform the coupling
static constexpr Coupling coupling = Coupling::WriteBack;

// return the lines to the LES at the end of the CLEM step (BackwardCoupling):
// rho Y_k and rho e of the LES become what the lines transported and
// processed. With ForwardCoupling this is the two-way coupling of the model
static constexpr bool couple_back = true;

// the LES does not advance rho Y_k: the species part of the MOL source is
// zeroed in both RK2 stages, so the species are transported by the lines
// alone and reach the LES only through BackwardCoupling. Needs couple_back
static constexpr bool freeze_les_species = true;

static_assert(!freeze_les_species || couple_back,
              "CLEM: freeze_les_species needs couple_back, or the LES species never change");

// the energy channel of BackwardCoupling
static constexpr EnergyCoupling energy_coupling = EnergyCoupling::LesPlusSubgrid;

// after the write-back, shift the internal energy of every element of a line
// by the same amount so that the line's mass-mean e is the e of its LES cell
// (AnchorLineEnergy). Closes the energy loop LES -> lines: without it the
// lines keep only isentropic pressure work and drift from the LES wherever
// the LES heats or cools irreversibly (shocks, walls, conduction)
static constexpr bool anchor_line_energy = true;

// ---- regridding of the lines (definitions/regridder_model.H) --------------------

static constexpr Regridder regridder = Regridder::EqualMass;

// ---- ordering policy of the splicing (definitions/reindexer_model.H) ------------

static constexpr Reindexer reindexer = Reindexer::Positive;

// ---- molecular diffusion along the line (definitions/diffusion_model.H) ---------

static constexpr Diffusion diffusion = Diffusion::MixtureAveragedConstantVolume;

// diffusion number of the explicit sub-step, in (0, 0.5]: 0.5 is the
// stability limit of the scheme
static constexpr amrex::Real diffusion_cfl = 0.5;

// barodiffusion along the line, the (X_k - Y_k) dln p/dm term of the species
// flux (constant-volume model only). Off: the pressure differences between
// the elements of a line are transients relaxed at the next step, not
// sustained gradients
static constexpr bool line_barodiffusion = false;

// ---- operators along the lines (reactor/) ---------------------------------------

// largest number of sub-steps of one line in one LES step; a line that needs
// more finishes the step above its stability limit, and is reported
static constexpr int max_substeps = 1000;

// which processes act (diffusion, stirring, reaction) is chosen at run time,
// clem.do_* (definitions/switches.H)

// chemistry of the lines (reactor/reaction.cpp): every element is a 0-D
// reactor integrated by the CVODE of PelePhysics, over each sub-step.
// Constant volume: rho and e of the element are held, Y_k and T advance
static constexpr int reactor_type = pele::physics::reactions::ReactorTypes::e_reactor_type;

// skip the reaction of the lines of covered cells, to reduce the cost: the
// average down replaces them at the sync. They still diffuse and splice
static constexpr bool skip_covered = false;

// ---- LES closure (definitions/les_model.H, PeleC::read_params) ------------------

// In a CLEM build these choices REPLACE the LES inputs of the input file
// (pelec.do_les, les_model, Cw, CI, PrT, use_explicit_filter), whatever it
// says. PeleC has LES in 3D only: a 2D build runs without it, nu_T = 0 and
// the lines are not stirred

// the LES closure on or off; off, nu_T = 0 and the lines are not stirred
static constexpr bool do_les = true;

static constexpr LesModel les_model = LesModel::Wale;

// WALE constant Cw
static constexpr amrex::Real wale_cw = 0.5;

// coefficient of the isotropic part of the subgrid stress, C_I; 0 leaves it out
static constexpr amrex::Real les_ci = 0.0;

// turbulent Prandtl number of the subgrid heat flux of the LES
static constexpr amrex::Real les_prt = 1.0;

// the LES is filtered implicitly, by its grid
static constexpr bool les_explicit_filter = false;

// ---- stirring of the lines (stirring/) ------------------------------------------

// turbulent Schmidt number of the lines: the turbulent diffusivity the
// stirring reproduces is D_T = nu_T / Sc_T, with nu_T = mu_T / rho of the
// LES closure (PeleC::clem_nu_t)
static constexpr amrex::Real turbulent_schmidt = 1.0;

// the fewest elements a triplet map acts on (a map of 3 is the identity):
// eddies smaller than this many elements of a line, l < 6 Delta_x / n_lem,
// are left out of the inertial range of the stirring (stirring/eddy_sampling.H)
static constexpr int stirring_min_elements = 6;

// ---- checks ---------------------------------------------------------------------

// after every LES step, print how well the stored mass flux closes the LES
// mass balance of each level (PeleC::CheckClemMassFlux), and how well the
// mass of the lines follows the mass of their cells after the splice
static constexpr bool check_mass_flux = true;

// ---- the classes the choices above select (definitions/) ------------------------

using CouplingType  = CouplingOf<coupling>::type;
using RegridderType = RegridderOf<regridder>::type;
using ReindexerType = ReindexerOf<reindexer>::type;
using DiffusionType = DiffusionOf<diffusion>::type;

} // namespace clem::setup
#endif
