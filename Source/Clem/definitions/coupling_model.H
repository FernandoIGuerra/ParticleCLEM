/**
 * The coupling between the LES and the lines (coupling/): the strategies a
 * build can choose in setup.H, and the class of each.
 *
 *   Coupling        the strategy of ForwardCoupling / BackwardCoupling
 *   EnergyCoupling  the energy channel of BackwardCoupling
 */
#ifndef CLEM_COUPLING_MODEL_H
#define CLEM_COUPLING_MODEL_H

#include "write_back_coupling.H"

namespace clem::setup {

// WriteBack: isentropic pressure forward, conserved-delta write-back
enum class Coupling { WriteBack };

template <Coupling C>
struct CouplingOf;

template <>
struct CouplingOf<Coupling::WriteBack>
{
  using type = clem::WriteBackCoupling;
};

// the energy channel of BackwardCoupling; rho E is always rebuilt with the
// kinetic energy of the LES, whose momentum the lines do not touch
//   LesPlusSubgrid: (rho e)^{n+1} = (rho E** - k**) + Delta[rho e]_subgrid.
//                   The LES keeps what its energy equation did (transport,
//                   p dV work, viscous heating, conduction); the lines add only
//                   what the LES does not have: the delta is taken around the
//                   line processes alone (diffusion; stirring and reaction to
//                   come), not around the splice or the pressure coupling
//   LinesOnly:      (rho e)^{n+1} = (rho E^n - k^n) + Delta[rho e] of the whole
//                   CLEM step: the energy of the cell is that of the lines
//                   (CLEMNew, clem.couple_back_energy = 1). Unstable at a
//                   resolved jet lip, see multiresolution/EnergyCouplingProblem.pdf
//   Off:            rho E of the LES, no energy from the lines (diagnostic)
enum class EnergyCoupling { LesPlusSubgrid, LinesOnly, Off };

} // namespace clem::setup
#endif
