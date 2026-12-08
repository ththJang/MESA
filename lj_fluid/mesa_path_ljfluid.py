"""MESA path (n = 2) in a dense Lennard-Jones fluid
Built based on OpenMM (J. Phys. Chem. B 128, 109 (2024))
Copyright to Taehwan Jang tjang@caltech.edu
doi:10.26434/chemrxiv.15013096/v1 (T. Jang and W. A. Goddard III, ChemRxiv (2026))

The available system in this code:
  - point solute fixed at the box center
  - 215 LJ solvent atoms with sigma = d = 0.3 nm, epsilon = k_BT, n d^3 = 0.73, mass 40 u, 300 K
  - box size (2 nm, 2 nm, 2 nm)
  - solvent-solvent LJ cut at 2.5 d (0.75 nm), switched off smoothly from 2.2 d (0.66 nm)
  - solute-solvent repulsion cut at 0.98 nm
  - Langevin integrator (1/ps, 4 fs)
  - the solute interacts with the solvent only through the repulsion on the chosen path

Available options for end states (fully coupled repulsion V):
  gauss : Gaussian core,  V = A exp(-r^2 / 2 sigma_V^2),  beta*A = 100,  beta*V(d) = 1
  r12   : r^-12 repulsion, beta*V = (d/r)^12  (cut at 700 k_BT; it does not change the MESA path at lambda < 1)

Paths:
  mesa   : beta*u = -2 ln[ lam*exp(-beta*V/2) + 1 - lam ]          lam means lambda
  linear : u = lam*V                                              (gauss only; diverges at lam = 0 for r12)
  beutler: beta*u = lam*d^12 / [alpha*(1-lam)*d^6 + r^6]^2, alpha = 0.5   (r12 only)

Output: for each window, the mean and standard deviation of beta*X = beta*dU/dlam;
the thermodynamic length L = int sqrt(G) dlam with sqrt(G) = std(beta*X) (trapezoidal rule),
and Delta F by TI (trapezoidal rule), both in k_BT. (note: in the manuscript, Delta F were obtained by MBAR)

Example of usage:
  python mesa_path_ljfluid.py --end gauss --path mesa
  python mesa_path_ljfluid.py --end gauss --path linear
  python mesa_path_ljfluid.py --end r12   --path mesa
  python mesa_path_ljfluid.py --end r12   --path beutler
Options:
--ps (sampling per window, default 200 ps; the manuscript used 2000 ps)
--threads
--seed (random seed for the integrator and initial velocities, default 4401)

"""

import argparse, time
import numpy as np
import openmm as mm
from openmm import unit

T = 300.0
KT = (unit.MOLAR_GAS_CONSTANT_R * T * unit.kelvin).value_in_unit(unit.kilojoule_per_mole)  # kJ/mol
D = 0.3          # nm, LJ diameter and contact distance of the solute repulsion
L_BOX = 2.0      # nm
NSIDE = 6        # 6^3 = 216 particles: 1 solute + 215 solvent atoms
DT_SAMPLE = 50   # steps between samples (50 x 4 fs = 0.2 ps)
RC_LJ = 2.5 * D  # nm, cutoff for solvent-solvent LJ 
RSW_LJ = 2.2 * D # nm, LJ switching starts here 
RC_SV = 0.98     # nm, cutoff for solute-solvent repulsion (< L_BOX/2)

# the 26 windows of the manuscript, refined near both ends
# Not an optimal scheduling but chosen for a general purpose
LAMBDAS = [0.0, 0.005, 0.01, 0.02, 0.04, 0.07, 0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8,
           0.85, 0.9, 0.93, 0.95, 0.97, 0.98, 0.99, 0.995, 0.998, 0.999, 1.0]


def path_expression(end, path):
    """OpenMM energy expression u(r; lam) for the solute-solvent pair, and its global parameters.
    Input format: potential form for end states, alchemical path
    Output format: potential energy on the chosen path
    """
    if end == "gauss":
        betaA = 100.0
        V = "V = A*exp(-r^2/(2*sv2))"
        par = dict(A=betaA * KT, sv2=D**2 / (2.0 * np.log(betaA)))
    elif end == "r12":
        V = "V = kT*min((dd/r)^12, 700)"
        par = {}
    else:
        raise ValueError(end)

    if path == "mesa":
        return "-2*kT*log(lam*exp(-V/(2*kT)) + 1 - lam); " + V, par
    if path == "linear":
        if end == "r12":
            raise ValueError("linear coupling to r^-12 diverges at lam = 0")
        return "lam*V; " + V, par
    if path == "beutler":
        if end != "r12":
            raise ValueError("the Beutler soft core is defined here for the r^-12 repulsion")
        return "lam*kT*dd^12/(alpha*(1-lam)*dd^6 + r^6)^2", dict(alpha=0.5)
    raise ValueError(path)


def build_system(end, path):
    """
    System construction
    Input format: potential form for end states, alchemical path
    Output format: s (with force field description), pos
    """
    n = NSIDE**3
    g = np.array([[i, j, k] for i in range(NSIDE) for j in range(NSIDE) for k in range(NSIDE)], float)
    pos = (g + 0.5) * (L_BOX / NSIDE)            # initial configuration: simple-cubic start
    pos -= pos[0] - L_BOX / 2                    # solute (particle 0) at the box centre

    s = mm.System()
    s.setDefaultPeriodicBoxVectors(mm.Vec3(L_BOX, 0, 0), mm.Vec3(0, L_BOX, 0), mm.Vec3(0, 0, L_BOX))
    for i in range(n):
        s.addParticle(0.0 if i == 0 else 40.0)   # mass 0: the solute fixed

    # solvent-solvent(ss) Lennard-Jones potential (sigma = d, epsilon = k_BT); the solute is excluded by f = 0
    ss = mm.CustomNonbondedForce("4*eps*((sig/r)^12 - (sig/r)^6)*f1*f2")  #f = 0 for a solute; f = 1 for solvents
    ss.addGlobalParameter("eps", KT)
    ss.addGlobalParameter("sig", D)
    ss.addPerParticleParameter("f")
    for i in range(n):
        ss.addParticle([0.0 if i == 0 else 1.0]) # i == 0 (solute)
    # restrict to solvent-solvent pairs: solute-solvent pairs are never evaluated, so
    # (sig/r)^12 cannot overflow to inf (single precision) and give inf*0 = NaN at r < ~1e-4 nm
    ss.addInteractionGroup(list(range(1, n)), list(range(1, n)))
    ss.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    ss.setCutoffDistance(RC_LJ)                  # 2.5 d
    ss.setUseSwitchingFunction(True)
    ss.setSwitchingDistance(RSW_LJ)              # switched off from 2.2 d to 2.5 d
    s.addForce(ss)

    # solute-solvent(sv) repulsion along the path; dU/dlam is returned by OpenMM
    expr, par = path_expression(end, path)
    sv = mm.CustomNonbondedForce(expr)
    for k, v in [("lam", 1.0), ("kT", KT), ("dd", D)] + list(par.items()):
        sv.addGlobalParameter(k, v)
    sv.addEnergyParameterDerivative("lam")
    for _ in range(n):
        sv.addParticle([])
    sv.addInteractionGroup([0], list(range(1, n)))
    sv.setNonbondedMethod(mm.CustomNonbondedForce.CutoffPeriodic)
    sv.setCutoffDistance(RC_SV)                  # 0.98 nm
    sv.setUseSwitchingFunction(False)            # no switching for the solute-solvent repulsion
    sv.setForceGroup(1)                          # own group
    s.addForce(sv)
    return s, pos


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--end", choices=["gauss", "r12"], default="gauss")
    ap.add_argument("--path", choices=["mesa", "linear", "beutler"], default="mesa")
    ap.add_argument("--ps", type=float, default=200.0, help="sampling per window (ps)")
    ap.add_argument("--threads", type=int, default=1)
    ap.add_argument("--seed", type=int, default=4401)
    a = ap.parse_args()

    system, pos = build_system(a.end, a.path)
    integ = mm.LangevinMiddleIntegrator(T * unit.kelvin, 1 / unit.picosecond, 4 * unit.femtosecond)
    integ.setRandomNumberSeed(a.seed)
    ctx = mm.Context(system, integ, mm.Platform.getPlatformByName("CPU"), {"Threads": str(a.threads)})
    ctx.setPositions(pos * unit.nanometer)
    ctx.setVelocitiesToTemperature(T * unit.kelvin, a.seed)

    nsamp = int(round(a.ps / 0.2))
    lams = LAMBDAS[::-1]                          # windows chained from the coupled end
    mean, std = {}, {}
    print(f"# end = {a.end}, path = {a.path}, {a.ps:g} ps per window, k_BT = {KT:.4f} kJ/mol")
    print("# lam        <beta X>      std(beta X) = sqrt(G)")
    t0 = time.time()
    for i, lam in enumerate(lams):
        ctx.setParameter("lam", lam)
        integ.step(25000 if i == 0 else 5000)     # 100 ps for the first window, 20 ps re-equilibration after
        x = np.empty(nsamp)
        for k in range(nsamp):
            integ.step(DT_SAMPLE)
            st = ctx.getState(getParameterDerivatives=True)
            x[k] = st.getEnergyParameterDerivatives()["lam"] / KT   # beta * dU/dlam
        mean[lam], std[lam] = x.mean(), x.std(ddof=1)
        print(f"{lam:<10g} {mean[lam]:12.4f} {std[lam]:12.4f}", flush=True)

    trap = getattr(np, "trapezoid", None) or np.trapz
    lam = np.array(LAMBDAS)
    L = trap([std[l] for l in lam], lam)
    dF = trap([mean[l] for l in lam], lam)
    print(f"# thermodynamic length L = {L:.3f}")
    print(f"# Delta F (TI, k_BT)     = {dF:.3f}")
    print(f"# wall time {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
