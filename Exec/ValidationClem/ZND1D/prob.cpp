#include <fstream>
#include <sstream>

#include "prob.H"

namespace {

// read the table of znd.py: "species <names>", "fresh rho T u p Y_k",
// "npts N", then N rows "x rho T u p Y_k"; lines starting with # are comments
void
read_znd(const std::string& file)
{
  amrex::Vector<char> buffer;
  amrex::ParallelDescriptor::ReadAndBcastFile(file, buffer);
  std::istringstream is(std::string(buffer.dataPtr()));

  auto* pp   = PeleC::h_prob_parm_device;
  auto* host = PeleC::prob_parm_host;

  amrex::Vector<std::string> names;
  amrex::Vector<amrex::Real> fresh(znd_ncol, 0.0);
  int n_rows = -1;
  std::string line;
  while (n_rows < 0 && std::getline(is, line)) {
    if (line.empty() || line[0] == '#') {
      continue;
    }
    std::istringstream ls(line);
    std::string key;
    ls >> key;
    if (key == "species") {
      std::string name;
      while (ls >> name) {
        names.push_back(name);
      }
    } else if (key == "fresh") {
      for (amrex::Real& v : fresh) {
        ls >> v;
      }
    } else if (key == "npts") {
      ls >> n_rows;
    }
  }

  // the species of the table must be those of the build, in its order
  amrex::Vector<std::string> build_names;
  pele::physics::eos::speciesNames<pele::physics::PhysicsType::eos_type>(build_names);
  AMREX_ALWAYS_ASSERT_WITH_MESSAGE(names == build_names,
                                   "ZND1D: the species of the ZND table are not those of the build");
  AMREX_ALWAYS_ASSERT_WITH_MESSAGE(n_rows >= 2, "ZND1D: the ZND table has no rows");

  pp->znd_N = n_rows;
  host->h_znd_x.resize(n_rows);
  host->h_znd_v.resize(static_cast<long>(n_rows) * znd_ncol);
  for (int i = 0; i < n_rows; ++i) {
    AMREX_ALWAYS_ASSERT_WITH_MESSAGE(static_cast<bool>(std::getline(is, line)),
                                     "ZND1D: the ZND table is shorter than npts");
    std::istringstream ls(line);
    ls >> host->h_znd_x[i];
    for (int c = 0; c < znd_ncol; ++c) {
      ls >> host->h_znd_v[c * n_rows + i];
    }
  }

  host->znd_x.resize(n_rows);
  host->znd_v.resize(static_cast<long>(n_rows) * znd_ncol);
  amrex::Gpu::copy(amrex::Gpu::hostToDevice, host->h_znd_x.begin(), host->h_znd_x.end(),
                   host->znd_x.begin());
  amrex::Gpu::copy(amrex::Gpu::hostToDevice, host->h_znd_v.begin(), host->h_znd_v.end(),
                   host->znd_v.begin());
  pp->d_znd_x = host->znd_x.data();
  pp->d_znd_v = host->znd_v.data();

  // the inflow: the fresh state, its energy from the EOS of the build
  amrex::Real s[NVAR] = {0.0};
  znd_conserved(fresh[znd_rho], fresh[znd_T], fresh[znd_u], &fresh[znd_Y0], s);
  for (int n = 0; n < NVAR; ++n) {
    pp->fresh_state[n] = s[n];
  }

  amrex::Print() << "ZND1D: " << file << ", " << n_rows << " rows up to "
                 << host->h_znd_x[n_rows - 1] << " cm behind the shock; inflow rho "
                 << fresh[znd_rho] << " T " << fresh[znd_T] << " u " << fresh[znd_u]
                 << " p " << fresh[znd_p] << "; shock at x = " << pp->x_shock << std::endl;
}

} // namespace

void
pc_prob_close()
{
}

extern "C" {
void
amrex_probinit(
  const int* /*init*/,
  const int* /*name*/,
  const int* /*namelen*/,
  const amrex::Real* problo,
  const amrex::Real* probhi)
{
  amrex::ParmParse pp("prob");

  // the leading shock at t = 0, by default at the centre of the domain
  PeleC::h_prob_parm_device->x_shock = 0.5 * (problo[0] + probhi[0]);
  pp.query("x_shock", PeleC::h_prob_parm_device->x_shock);

  std::string znd_file;
  pp.get("znd_file", znd_file);
  read_znd(znd_file);
}
}

void
PeleC::problem_post_timestep()
{
}

void
PeleC::problem_post_init()
{
}

void
PeleC::problem_post_restart()
{
}
