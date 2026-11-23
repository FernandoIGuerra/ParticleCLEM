/**
 * This is a derived class from Diffusion.
 *
 * MixtureAveragedConstantVolume: species and ENERGY diffusion with the
 * mixture-averaged transport of PelePhysics, in mass coordinate and at
 * CONSTANT VOLUME of every element, on a PERIODIC line.
 *
 * Why constant volume: PeleC resolves the acoustics (its dt is an acoustic
 * CFL), so sound never crosses an LES cell within one step and the LES treats
 * the cell as a closed rigid box over the step, as its e reactor does. The
 * elements do the same: mass and volume held, so rho is held, e and Y_k
 * advance, T and p follow from the EOS. The pressure differences this leaves
 * between the elements are relaxed at the next step by ForwardCoupling, each
 * element isentropically from its own pressure to the LES one.
 *
 * The fluxes are those of PeleC (Diffterm.H, SpeciesEnergyFlux) in the mass
 * coordinate of the line, dm = rho A dx, d/dx = A rho d/dm:
 *
 *   J_k = -( rho Dhat_k ) [ dX_k/dm + (X_k - Y_k) dln p/dm ] + Y_k sum_j ( ... )
 *         (the correction makes sum_k J_k = 0), Dhat_k = rho D_k W_k / W
 *   Q   = -( rho lambda ) dT/dm + sum_k h_k J_k
 *
 *   m dY_k/dt = -A^2 [ J_k ]_faces ,   m de/dt = -A^2 [ Q ]_faces
 *
 * The species carry their ENTHALPY h_k, not e_k, also at constant volume: a
 * diffusing species does the p dv work of its partial volume on the mixture.
 * In flux form on the periodic line sum m e and sum m Y_k are conserved to
 * round-off (LineDiagnostics::drift_energy measures sum m e).
 *
 * The barodiffusion term (X_k - Y_k) dln p/dm is OFF by default
 * (setup::line_barodiffusion): the pressure differences between the elements
 * of a line are transients waiting for the acoustic relaxation of the next
 * step, not sustained gradients, and can be large (a burnt element next to a
 * fresh one, p ratio up to 5 - 8), which would drive a spurious flux of the
 * light species towards the low pressure.
 *
 * Discretisation: central differences on the periodic faces, explicit Euler
 * in time. Face coefficients by harmonic mean, face X_k, Y_k, h_k and p by
 * average (as PeleC).
 *
 * Stability: dt_sub = setup::diffusion_cfl dm_min^2 / max( beta_T, beta_Y ),
 *   beta_T = A^2 rho lambda / Cv ,   beta_Y = A^2 rho^2 D_k .
 */
#ifndef CLEM_MIXTURE_AVERAGED_CONSTANT_VOLUME_H
#define CLEM_MIXTURE_AVERAGED_CONSTANT_VOLUME_H

#include "diffusion.H"

namespace clem {

class MixtureAveragedConstantVolume : public Diffusion<MixtureAveragedConstantVolume>
{
  friend Diffusion;

protected:
  // X_k, Cv, h_k, W, rho Dhat_k, rho lambda of every element
  void UpdatePropertiesImplementation(LineScratch& line, const TransParmType* trans_parm) const;

  // the diffusion-number limit of the line; a huge value if nothing diffuses
  amrex::Real StableSubStepImplementation(const LineScratch& line, amrex::Real area2) const;

  // face fluxes J_k and Q, then dY/dt and de/dt. Needs UpdateProperties first
  void ComputeRatesImplementation(LineScratch& line, amrex::Real area2) const;

  // e += dt de/dt, Y += dt dY/dt (negative Y_k floored and renormalised),
  // rho held; then T from (rho, e, Y) and p from (rho, T, Y)
  void AdvanceLineImplementation(LineScratch& line, amrex::Real dt_sub,
                                 LineDiagnostics& diag) const;

public:
  static constexpr const char* name =
    "mixture-averaged Y_k and e, mass coordinate, constant volume";

  // the energy the model conserves along the line: the internal energy, sum m e
  static constexpr bool constant_volume = true;

  MixtureAveragedConstantVolume()                                                = default;
  ~MixtureAveragedConstantVolume()                                               = default;
  MixtureAveragedConstantVolume(MixtureAveragedConstantVolume const&)            = delete;
  MixtureAveragedConstantVolume& operator=(MixtureAveragedConstantVolume const&) = delete;
  MixtureAveragedConstantVolume(MixtureAveragedConstantVolume&&)                 = delete;
  MixtureAveragedConstantVolume& operator=(MixtureAveragedConstantVolume&&)      = delete;
};

} // namespace clem
#endif
