#!/usr/bin/env python3
"""ZND detonation profile for the PeleC case of this folder (prob.cpp reads it).

Steady, planar, inviscid (reactive Euler) detonation in the frame of the leading
shock, computed with Cantera from the PelePhysics mechanism.yaml of the build, so
the thermodynamics and the chemistry are those PeleC integrates:

  1. CJ speed: the minimum D over the equilibrium Hugoniot,
       h2 - h1 = (p2 - p1)(v1 + v2) / 2 ,   D = v1 sqrt((p2 - p1) / (v1 - v2))
  2. von Neumann state: the frozen Hugoniot on the Rayleigh line of D_CJ
  3. reaction zone: with m = rho1 D and p + m u = const, in the distance x
     behind the shock (Fickett & Davis; SDToolbox notation)
       dY_k/dx = wdot_k W_k / (rho u)
       drho/dx = -rho sigma / (eta u),   eta = 1 - u^2 / a_f^2,
       sigma   = sum_k (W / W_k - h_k / (cp T)) dY_k/dt   (thermicity)
     integrated until the flow is sonic (eta -> 0) or the end of the table;
     beyond the sonic point the last state is held.

Output (CGS, the units of PeleC), one table:
  # comments
  species <names in the order of the mechanism>
  fresh   rho T u p Y_k        the upstream state, u = D_CJ in the shock frame
  cj      rho T u p            the CJ plane (equilibrium), u in the shock frame
  npts    N
  x rho T u p Y_k              N rows, x = distance behind the shock [cm]

usage: python3 znd.py --mech <mechanism.yaml> --X "H2:2,O2:1,AR:3.76"
                      --p 20e3 --T 295 --length 0.06 --out znd_davis.dat
"""
import argparse

import cantera as ct
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar


def cj_speed(gas, X, T1, p1):
    """D_CJ [m/s] and the CJ state: the minimum of D over the equilibrium Hugoniot."""
    gas.TPX = T1, p1, X
    v1, h1 = 1.0 / gas.density, gas.enthalpy_mass

    def equilibrium_on_hugoniot(v2):
        def residual(T):
            gas.TDX = T, 1.0 / v2, X
            gas.equilibrate("TV")
            return gas.enthalpy_mass - h1 - 0.5 * (gas.P - p1) * (v1 + v2)

        T2 = brentq(residual, 500.0, 8000.0, xtol=1e-10, rtol=1e-14)
        residual(T2)
        return gas.P, T2

    def speed(v2):
        p2, _ = equilibrium_on_hugoniot(v2)
        return v1 * np.sqrt((p2 - p1) / (v1 - v2)) if p2 > p1 else 1e9

    res = minimize_scalar(speed, bounds=(0.3 * v1, 0.9 * v1), method="bounded",
                          options={"xatol": 1e-10 * v1})
    p_cj, T_cj = equilibrium_on_hugoniot(res.x)
    return res.fun, {"v": res.x, "p": p_cj, "T": T_cj}


def von_neumann(gas, X, T1, p1, D):
    """The frozen shock on the Rayleigh line of D: (rho, T, p) just behind it."""
    gas.TPX = T1, p1, X
    v1, h1 = 1.0 / gas.density, gas.enthalpy_mass
    R = ct.gas_constant / gas.mean_molecular_weight

    def residual(v2):
        p2 = p1 + (D / v1) ** 2 * (v1 - v2)
        gas.TPX = p2 * v2 / R, p2, X
        return gas.enthalpy_mass - h1 - 0.5 * (p2 - p1) * (v1 + v2)

    # the strong root, away from the trivial one at v2 = v1
    grid = np.linspace(0.05 * v1, 0.95 * v1, 400)
    vals = [residual(v) for v in grid]
    for a, b, fa, fb in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):
        if fa * fb < 0.0:
            v2 = brentq(residual, a, b, xtol=1e-14 * v1)
            p2 = p1 + (D / v1) ** 2 * (v1 - v2)
            return 1.0 / v2, p2 * v2 / R, p2
    raise RuntimeError("von Neumann state not found")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mech", required=True, help="PelePhysics mechanism.yaml")
    ap.add_argument("--X", required=True, help='mole fractions, e.g. "H2:2,O2:1,AR:3.76"')
    ap.add_argument("--p", type=float, required=True, help="upstream pressure [Pa]")
    ap.add_argument("--T", type=float, required=True, help="upstream temperature [K]")
    ap.add_argument("--length", type=float, default=0.06, help="table length behind the shock [m]")
    ap.add_argument("--out", required=True, help="output table")
    a = ap.parse_args()

    gas = ct.Solution(a.mech)
    gas.TPX = a.T, a.p, a.X
    rho1, Y1, W_k = gas.density, gas.Y.copy(), gas.molecular_weights

    D, cj = cj_speed(gas, a.X, a.T, a.p)
    rho_vn, T_vn, p_vn = von_neumann(gas, a.X, a.T, a.p, D)

    m = rho1 * D                    # mass flux through the shock
    impulse = a.p + rho1 * D ** 2   # p + rho u^2

    def state(rho, Y):
        u = m / rho
        p = impulse - m * u
        W = 1.0 / np.dot(Y, 1.0 / W_k)  # mean molecular weight
        T = p * W / (rho * ct.gas_constant)
        gas.TDY = T, rho, Y
        return u, p, T

    def rhs(x, y):
        rho, Y = y[0], y[1:]
        u, p, T = state(rho, Y)
        dYdt = gas.net_production_rates * W_k / rho
        W = gas.mean_molecular_weight
        h_k = gas.partial_molar_enthalpies / W_k
        sigma = np.dot(W / W_k - h_k / (gas.cp_mass * T), dYdt)
        eta = 1.0 - u * u / (gas.cp_mass / gas.cv_mass * p / rho)
        return np.concatenate(([-rho * sigma / (eta * u)], dYdt / u))

    def sonic(x, y):
        rho, Y = y[0], y[1:]
        u, p, T = state(rho, Y)
        return 1.0 - u * u / (gas.cp_mass / gas.cv_mass * p / rho) - 1e-4
    sonic.terminal = True

    y0 = np.concatenate(([rho_vn], Y1))
    atol = np.concatenate(([1e-10 * rho_vn], np.full(len(Y1), 1e-14)))
    sol = solve_ivp(rhs, (0.0, a.length), y0, method="Radau", rtol=1e-9, atol=atol,
                    dense_output=True, events=sonic, first_step=1e-10, max_step=1e-5)
    x_end = sol.t[-1]

    # the table: 0.5 um up to 3 mm, 5 um beyond (PeleC cells are 7.5 - 15 um)
    x = np.unique(np.concatenate((np.arange(0.0, 3e-3, 0.5e-6), np.arange(3e-3, a.length, 5e-6), [a.length])))
    rows, sig, dTdx = [], [], []
    for xi in x:
        rho, Y = sol.sol(min(xi, x_end))[0], sol.sol(min(xi, x_end))[1:]
        Y = np.clip(Y, 0.0, None)
        Y /= Y.sum()
        u, p, T = state(rho, Y)
        rows.append([xi, rho, T, u, p, *Y])
        if xi <= x_end:
            dYdt = gas.net_production_rates * W_k / rho
            sig.append(np.dot(gas.mean_molecular_weight / W_k - gas.partial_molar_enthalpies / W_k
                              / (gas.cp_mass * T), dYdt))
    rows = np.array(rows)
    sig = np.array(sig)
    dTdx = np.gradient(rows[:, 2], rows[:, 0])
    i_sig, i_T = int(np.argmax(sig)), int(np.argmax(dTdx))

    # checks: energy and momentum along the profile, against the upstream state
    gas.TPY = a.T, a.p, Y1
    h1 = gas.enthalpy_mass
    gas.TDY = rows[-1, 2], rows[-1, 1], rows[-1, 5:]
    energy_err = (gas.enthalpy_mass + 0.5 * rows[-1, 3] ** 2 - h1 - 0.5 * D ** 2) / (0.5 * D ** 2)
    gas.TDY = rows[-1, 2], rows[-1, 1], rows[-1, 5:]
    M_end = rows[-1, 3] / np.sqrt(gas.cp_mass / gas.cv_mass * rows[-1, 4] / rows[-1, 1])

    summary = (
        f"mixture {a.X} at {a.p:.6g} Pa, {a.T:.6g} K, mechanism {a.mech}\n"
        f"D_CJ = {D:.3f} m/s;  CJ: p = {cj['p']:.5g} Pa, T = {cj['T']:.1f} K, rho = {1 / cj['v']:.5g} kg/m3\n"
        f"von Neumann: p = {p_vn:.5g} Pa, T = {T_vn:.1f} K, rho = {rho_vn:.5g} kg/m3\n"
        f"induction length: max thermicity at {rows[i_sig, 0] * 1e6:.1f} um, max dT/dx at {rows[i_T, 0] * 1e6:.1f} um\n"
        f"integrated to {x_end * 1e3:.3f} mm ({'sonic point' if sol.status == 1 else 'end of table'}), "
        f"Mach there {M_end:.4f}, energy error {energy_err:.2e}"
    )
    print(summary)

    # CGS for PeleC: m -> cm, kg/m3 -> g/cm3, m/s -> cm/s, Pa -> dyn/cm2
    scale = np.array([1e2, 1e-3, 1.0, 1e2, 10.0] + [1.0] * len(Y1))
    fresh = np.array([0.0, rho1, a.T, D, a.p, *Y1]) * scale
    with open(a.out, "w") as f:
        for line in summary.splitlines():
            f.write(f"# {line}\n")
        f.write("# CGS. columns: x [cm] behind the shock, rho [g/cm3], T [K], u [cm/s] in the shock frame, "
                "p [dyn/cm2], Y_k\n")
        f.write("species " + " ".join(gas.species_names) + "\n")
        f.write("fresh " + " ".join(f"{v:.12e}" for v in fresh[1:]) + "\n")
        # the CJ plane: rho T u p, u = D rho1 / rho_CJ the flow speed in the shock frame
        rho_cj = 1.0 / cj["v"]
        cj_row = np.array([rho_cj * 1e-3, cj["T"], D * rho1 / rho_cj * 1e2, cj["p"] * 10.0])
        f.write("cj " + " ".join(f"{v:.12e}" for v in cj_row) + "\n")
        f.write(f"npts {len(rows)}\n")
        for r in rows * scale:
            f.write(" ".join(f"{v:.12e}" for v in r) + "\n")
    print(f"wrote {a.out}: {len(rows)} points up to {a.length * 1e3:.1f} mm")


if __name__ == "__main__":
    main()
