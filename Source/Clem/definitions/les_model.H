/**
 * The subgrid closure of the LES in a CLEM build (PeleC::read_params): the
 * closures a build can choose in setup.H, and the number PeleC gives each.
 *
 *   Wale: wall-adapting local eddy viscosity (Nicoud & Ducros 1999),
 *         mu_T = rho (Cw Delta)^2 OP_WALE, Delta = (dx dy dz)^(1/3)
 */
#ifndef CLEM_LES_MODEL_H
#define CLEM_LES_MODEL_H

namespace clem::setup {

enum class LesModel { Wale };

// the number of each model in PeleC (PeleC::getLESTerm)
constexpr int
PeleCLesModel(const LesModel model)
{
  return model == LesModel::Wale ? 2 : -1;
}

} // namespace clem::setup
#endif
