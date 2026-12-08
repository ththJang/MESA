# MESA path in a dense LJ fluid

`mesa_path_ljfluid.py`: stand-alone OpenMM script, a point solute in 215 LJ atoms.

## Requirements

Python 3 with NumPy and OpenMM version 8.5.2. Only the CPU platform is used.

## Usage

```bash
# one run: choose the end state (--end) and the path (--path)
python mesa_path_ljfluid.py --end gauss --path mesa
python mesa_path_ljfluid.py --end gauss --path linear
python mesa_path_ljfluid.py --end r12   --path mesa
python mesa_path_ljfluid.py --end r12   --path beutler

python mesa_path_ljfluid.py --end gauss --path mesa --ps 2000 --threads 4 --seed 1 > gauss_mesa_seed1.out
```

Options:

| option | values | default |
|---|---|---|
| `--end` | `gauss` (Gaussian core), `r12` (r^-12 repulsion) | `gauss` |
| `--path` | `mesa` (n = 2), `linear`, `beutler` | `mesa` |
| `--ps` | sampling per window in ps (the paper used 2000) | 200 |
| `--threads` | CPU threads | 1 |
| `--seed` | random seed for the integrator and initial velocities | 4401 |

Allowed combinations: `mesa` with either end, `linear` with `gauss` only, `beutler` with `r12` only. Any other combination stops with an error.

Output (stdout): one line per window (`lam`, `<beta X>`, `std(beta X)`, where X = dU/dlam), then the thermodynamic length L,
Delta F (TI) and the wall time. All energies are in k_BT.

On Slurm, `submit_lj_fluid.slurm` runs all 4 combinations x 5 seeds as an array job:
edit `PY` and the `#SBATCH` options for your system, then `sbatch submit_lj_fluid.slurm`.

## Input (set in the script)

- System: point solute fixed at the box center; 215 LJ solvent atoms (sigma = d = 0.3 nm, epsilon = k_BT, n d^3 = 0.73, 40 u);
  2 nm cubic box, PBC; 300 K; Langevin middle integrator, 1/ps, 4 fs.
- Cutoffs: solvent-solvent LJ cut at 2.5 d (0.75 nm), switched off smoothly from 2.2 d (0.66 nm);
  solute-solvent repulsion cut at 0.98 nm.
- End states: Gaussian core (beta A = 100, beta V(d) = 1) and r^-12 (cut at 700 k_BT).
- Paths: beta u = -2 ln[lam exp(-beta V/2) + 1 - lam] (mesa), u = lam V (linear), Beutler soft core alpha = 0.5 (beutler).
- 26 windows, chained from lam = 1; 100 ps equilibration for the first window, 20 ps per later window;
  beta dU/dlam every 0.2 ps.
- L = int std(beta dU/dlam) dlam and Delta F (TI), both by the trapezoidal rule.

## Files

- `mesa_path_ljfluid.py`: the script (usage in its header)
- `submit_lj_fluid.slurm`: array job for the 4 x 5 runs
