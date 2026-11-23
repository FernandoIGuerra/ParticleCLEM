/**
 * The processes along the lines, each on or off from the input file:
 *
 *   clem.do_diffusion = 1   molecular diffusion        (diffusion/)
 *   clem.do_stirring  = 1   triplet-map stirring       (stirring/)
 *   clem.do_reaction  = 1   chemistry of the elements  (reactor/reaction.cpp)
 *
 * All on by default. They are independent: CLEM is also a mixing model, so a
 * run may stir and diffuse without chemistry, react without stirring, and so
 * on. With all three off the lines are only transported (splicing/). The LES
 * of a CLEM build never reacts: pelec.do_react is ignored (PeleC::read_params).
 */
#ifndef CLEM_SWITCHES_H
#define CLEM_SWITCHES_H

#include <AMReX_ParmParse.H>
#include <AMReX_Print.H>

namespace clem {

struct Switches
{
  bool diffusion = true;
  bool stirring  = true;
  bool reaction  = true;

  bool Any() const { return diffusion || stirring || reaction; }

  // the clem.do_* inputs, the defaults above where absent
  static Switches FromInputs()
  {
    Switches s;
    amrex::ParmParse pp("clem");
    pp.query("do_diffusion", s.diffusion);
    pp.query("do_stirring", s.stirring);
    pp.query("do_reaction", s.reaction);
    return s;
  }

  void Print() const
  {
    amrex::Print() << "CLEM: line processes: diffusion " << (diffusion ? "on" : "off")
                   << ", stirring " << (stirring ? "on" : "off") << ", reaction "
                   << (reaction ? "on" : "off") << (Any() ? "" : " (transport only)") << "\n";
  }
};

} // namespace clem
#endif
