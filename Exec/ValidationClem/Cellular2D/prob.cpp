#include <fstream>
#include <memory>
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

  amrex::Print() << "Cellular2D: " << file << ", " << n_rows << " rows up to "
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

  // the hot spots on the shock: y of their centres [cm], radius [cm], and
  // p and T as multiples of the fresh (inflow) p_0 and T_0
  auto* parm = PeleC::h_prob_parm_device;
  amrex::Vector<amrex::Real> hs_y;
  pp.queryarr("hs_y", hs_y);
  AMREX_ALWAYS_ASSERT_WITH_MESSAGE(static_cast<int>(hs_y.size()) <= ProbParmDevice::hs_max,
                                   "Cellular2D: too many hot spots (prob.hs_y)");
  parm->hs_n = static_cast<int>(hs_y.size());
  for (int h = 0; h < parm->hs_n; ++h) {
    parm->hs_y[h] = hs_y[h];
  }
  amrex::Real p_factor = 10.0;
  amrex::Real T_factor = 10.0;
  pp.query("hs_r", parm->hs_r);
  pp.query("hs_p_factor", p_factor);
  pp.query("hs_T_factor", T_factor);

  // p_0 and T_0 of the inflow
  const auto& f = parm->fresh_state;
  amrex::Real Y[NUM_SPECIES];
  for (int n = 0; n < NUM_SPECIES; ++n) {
    Y[n] = f[UFS + n] / f[URHO];
  }
  amrex::Real p0 = 0.0;
  auto eos = pele::physics::PhysicsType::eos();
  eos.RTY2P(f[URHO], f[UTEMP], Y, p0);
  parm->hs_p = p_factor * p0;
  parm->hs_T = T_factor * f[UTEMP];

  amrex::Print() << "Cellular2D: " << parm->hs_n << " hot spots of radius " << parm->hs_r
                 << " cm on the shock at x = " << parm->x_shock << ", p = " << parm->hs_p
                 << " (" << p_factor << " p_0), T = " << parm->hs_T << " (" << T_factor
                 << " T_0), y =";
  for (int h = 0; h < parm->hs_n; ++h) {
    amrex::Print() << " " << parm->hs_y[h];
  }
  amrex::Print() << std::endl;
}
}

namespace {

// The numerical smoke foil (Sankar et al., Sec. 2.3.6) and the front position.
//
// A column of the lab frame (the tube wall) moves through the shock frame at
// D_CJ, the inflow speed. foil_pmax is the peak pressure each column has seen
// on its way; the columns advance by whole cells (foil_shift accumulates
// D_CJ dt), and the one that leaves through the outlet is appended to
// smoke_foil.bin (float32, ny values per column). Column k is at x_lab = k dx
// in the lab frame. On a restart the columns inside the domain are lost and
// the file continues.
//
// front.dat, every step: t, the mean, min and max over the rows of the first
// x from the inlet where p > 2 p_0 (the leading shock, to a cell), and max p
// over the domain / p_VN.
std::unique_ptr<amrex::MultiFab> foil_pmax;
amrex::Real foil_shift = 0.0;

amrex::Real
fresh_pressure(const ProbParmDevice& parm)
{
  amrex::Real Y[NUM_SPECIES];
  for (int n = 0; n < NUM_SPECIES; ++n) {
    Y[n] = parm.fresh_state[UFS + n] / parm.fresh_state[URHO];
  }
  amrex::Real p0 = 0.0;
  auto eos = pele::physics::PhysicsType::eos();
  eos.RTY2P(parm.fresh_state[URHO], parm.fresh_state[UTEMP], Y, p0);
  return p0;
}

} // namespace

void
PeleC::problem_post_timestep()
{
  if (level != 0) {
    return;
  }
  BL_PROFILE("Cellular2D::problem_post_timestep()");

  const amrex::MultiFab& S   = get_new_data(State_Type);
  const ProbParmDevice& parm = *h_prob_parm_device;
  const amrex::Real time     = state[State_Type].curTime();
  const amrex::Real dt       = parent->dtLevel(0);
  const amrex::Real D        = parm.fresh_state[UMX] / parm.fresh_state[URHO];
  const amrex::Real p0       = fresh_pressure(parm);
  const amrex::Real p_vn     = prob_parm_host->h_znd_v[znd_p * parm.znd_N];
  const amrex::Box& domain   = geom.Domain();
  const int ilo = domain.smallEnd(0), ihi = domain.bigEnd(0);
  const int jlo = domain.smallEnd(1), ny = domain.length(1);
  const amrex::Real dx = geom.CellSize(0);
  const amrex::Real xlo = geom.ProbLo(0);
  const int io = amrex::ParallelDescriptor::IOProcessorNumber();

  if (!foil_pmax || foil_pmax->boxArray() != S.boxArray() ||
      foil_pmax->DistributionMap() != S.DistributionMap()) {
    foil_pmax = std::make_unique<amrex::MultiFab>(S.boxArray(), S.DistributionMap(), 1, 1);
    foil_pmax->setVal(0.0);
    if (amrex::ParallelDescriptor::IOProcessor()) {
      std::ofstream h("smoke_foil.txt");
      h << "# numerical smoke foil: smoke_foil.bin, float32, one column of ny values per\n"
        << "# cell of lab-frame travel, column k at x_lab = k dx; p in dyn/cm2\n"
        << "ny " << ny << "\ndx " << dx << "\ndy " << geom.CellSize(1) << "\nD_CJ " << D
        << "\np0 " << p0 << "\np_VN " << p_vn << "\n";
    }
  }

  // the pressure of the new state
  amrex::MultiFab p(S.boxArray(), S.DistributionMap(), 1, 0);
  auto eos = pele::physics::PhysicsType::eos();
  for (amrex::MFIter mfi(S); mfi.isValid(); ++mfi) {
    const auto s  = S.const_array(mfi);
    const auto pa = p.array(mfi);
    amrex::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
      amrex::Real Y[NUM_SPECIES];
      const amrex::Real rho = s(i, j, k, URHO);
      for (int n = 0; n < NUM_SPECIES; ++n) {
        Y[n] = s(i, j, k, UFS + n) / rho;
      }
      eos.RTY2P(rho, s(i, j, k, UTEMP), Y, pa(i, j, k));
    });
  }

  // the front: per row, the first x from the inlet with p > 2 p0
  amrex::Vector<amrex::Real> x_front(ny, std::numeric_limits<amrex::Real>::max());
  for (amrex::MFIter mfi(p); mfi.isValid(); ++mfi) {
    const auto pa = p.const_array(mfi);
    amrex::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
      if (pa(i, j, k) > 2.0 * p0) {
        const amrex::Real x = xlo + (i + 0.5) * dx;
        x_front[j - jlo]    = amrex::min(x_front[j - jlo], x);
      }
    });
  }
  amrex::ParallelDescriptor::ReduceRealMin(x_front.data(), ny, io);
  const amrex::Real p_max = p.max(0);
  if (amrex::ParallelDescriptor::IOProcessor()) {
    amrex::Real sum = 0.0, lo = x_front[0], hi = x_front[0];
    for (const amrex::Real x : x_front) {
      sum += x;
      lo = amrex::min(lo, x);
      hi = amrex::max(hi, x);
    }
    std::ofstream f("front.dat", std::ios::app);
    f.precision(10);
    f << time << " " << sum / ny << " " << lo << " " << hi << " " << p_max / p_vn << "\n";
  }

  // the smoke foil: advance the lab columns by whole cells, the one at the
  // outlet leaves and is written, a fresh (empty) one enters at the inlet
  foil_shift += D * dt;
  while (foil_shift >= dx) {
    foil_shift -= dx;
    amrex::Vector<amrex::Real> column(ny, 0.0);
    for (amrex::MFIter mfi(*foil_pmax); mfi.isValid(); ++mfi) {
      const amrex::Box& b = mfi.validbox();
      if (b.bigEnd(0) == ihi) {
        const auto fa = foil_pmax->const_array(mfi);
        for (int j = b.smallEnd(1); j <= b.bigEnd(1); ++j) {
          column[j - jlo] = fa(ihi, j, 0);
        }
      }
    }
    amrex::ParallelDescriptor::ReduceRealMax(column.data(), ny, io);
    if (amrex::ParallelDescriptor::IOProcessor()) {
      std::vector<float> c(column.begin(), column.end());
      std::ofstream f("smoke_foil.bin", std::ios::binary | std::ios::app);
      f.write(reinterpret_cast<const char*>(c.data()), static_cast<std::streamsize>(c.size() * sizeof(float)));
    }

    foil_pmax->FillBoundary(geom.periodicity());
    amrex::MultiFab shifted(S.boxArray(), S.DistributionMap(), 1, 0);
    for (amrex::MFIter mfi(shifted); mfi.isValid(); ++mfi) {
      const auto fa = foil_pmax->const_array(mfi);
      const auto na = shifted.array(mfi);
      amrex::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
        na(i, j, k) = (i == ilo) ? 0.0 : fa(i - 1, j, k);
      });
    }
    amrex::MultiFab::Copy(*foil_pmax, shifted, 0, 0, 1, 0);
  }

  // the peak pressure of each column
  for (amrex::MFIter mfi(p); mfi.isValid(); ++mfi) {
    const auto pa = p.const_array(mfi);
    const auto fa = foil_pmax->array(mfi);
    amrex::LoopOnCpu(mfi.validbox(), [&](int i, int j, int k) {
      fa(i, j, k) = amrex::max(fa(i, j, k), pa(i, j, k));
    });
  }
}

void
PeleC::problem_post_init()
{
}

void
PeleC::problem_post_restart()
{
}
