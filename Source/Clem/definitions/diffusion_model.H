/**
 * The molecular diffusion along the lines (diffusion/): the models a build
 * can choose in setup.H, and the class of each. A new model adds one enum
 * value and one specialisation here.
 */
#ifndef CLEM_DIFFUSION_MODEL_H
#define CLEM_DIFFUSION_MODEL_H

#include "mixture_averaged_constant_pressure.H"
#include "mixture_averaged_constant_volume.H"

namespace clem::setup {

// MixtureAveragedConstantVolume:   Y_k and e, mass coordinate, every element at
//                                  constant volume (rho held), periodic line;
//                                  the fluxes of PeleC, sum m e conserved.
//                                  Consistent with the compressible LES, whose
//                                  cells are closed boxes over a step
// MixtureAveragedConstantPressure: Y_k and T, mass coordinate, every element at
//                                  constant pressure (the line breathes),
//                                  periodic line; the low-Mach LEM form, kept
//                                  as the reference
enum class Diffusion { MixtureAveragedConstantVolume, MixtureAveragedConstantPressure };

template <Diffusion D>
struct DiffusionOf;

template <>
struct DiffusionOf<Diffusion::MixtureAveragedConstantVolume>
{
  using type = clem::MixtureAveragedConstantVolume;
};

template <>
struct DiffusionOf<Diffusion::MixtureAveragedConstantPressure>
{
  using type = clem::MixtureAveragedConstantPressure;
};

} // namespace clem::setup
#endif
