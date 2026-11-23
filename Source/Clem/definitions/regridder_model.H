/**
 * The regridding of the lines (regridding/): the models a build can choose
 * in setup.H, and the class of each.
 */
#ifndef CLEM_REGRIDDER_MODEL_H
#define CLEM_REGRIDDER_MODEL_H

#include "equal_mass_regridder.H"

namespace clem::setup {

// EqualMass: n_lem elements of equal mass; e, Y mass-averaged, T, p from the EOS
enum class Regridder { EqualMass };

template <Regridder R>
struct RegridderOf;
template <>
struct RegridderOf<Regridder::EqualMass>
{
  using type = clem::EqualMassRegridder;
};

} // namespace clem::setup
#endif
