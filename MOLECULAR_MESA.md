# Molecular MESA: fix pauli/mesa

`fix pauli/mesa`, written in `src/fix_pauli_mesa.cpp`; inputs `qmmm_water/2_alchemical/mesa_fixes.inc` and `qmmm_water/2_alchemical/in.2_mesa_window`.

## 1. Path: what is transformed

| | |
|---|---|
| unit of the transform | each rigid 3-site water molecule m |
| potential transformed | U_m = V_O(r_O) + V_H(r_H1) + V_H(r_H2) |
| path energy |  beta u_m = -n ln[lam e^{-beta U_m/n} + 1 - lam] |
| d(beta u)/dlam | n (1 - e^{-x_m})/D_m, x_m = beta U_m/n |
| force |  f_m (-grad V_a) on each atom a of m, one common f_m = lam e^{-x_m}/D_m |
| n |  n > 0 (default 2; the example uses 2 and 4) |
| lam = 1 | full DFT-CES2 Pauli repulsion  |
| lam = 0 |  no repulsion |

## 2. Input syntax

One fix on the whole water group (`qmmm_water/2_alchemical/mesa_fixes.inc`):
up to date, only water molecule is validated.
```
fix mesaW SOLVENT pauli/mesa 0 O 1 H typeO 1 lambda ${lamv} temp 300.0 n 2 lamlist 23 0 0.1375 ... 0.99 1
fix_modify mesaW energy yes
```
Keywords: `lambda`, `temp` (required), `n` (default 2), `lamlist`, `repxO`, `repxH`, `vcore`.

## 3. Output

| | |
|---|---|
| scalar | path energy (sum over molecules) |
| vector 1, 2 | path energy, dU/dlam (per molecule, summed) |
| vector 3-5 | sum of V_b on the solvent atoms, atoms with beta V_b > vcore, max beta V_b on a solvent atom |
| vector 6, 6+k | lambda, path energy at lamlist[k] |
| per-atom array |  4 columns: V on the atom; on O also U_m, u_m, du_m/dlam (0 on H) |

`in.2_mesa_window` writes all totals of the one fix (mesaW) to `win_NN.dat` every 0.1 ps (`fix mesaout ... ave/time`).

## 4. Window schedules (example system)

Windows are placed at equal thermodynamic length L with K = ceil(2 L) + 1 (neighboring windows about 0.5 apart in length),
in two rounds (supplementary material S6 of the paper).

**First round: equal length for an ideal gas of rigid water molecules, L_mol** (from the Pauli grids, no MD).
For n = 2 this is equal spacing in lam.

**Second round: equal length measured in water** (MESA and MESA-4), from the standard deviation of beta dU/dlam of the first round,
interpolated linearly in lam.

| path | n | K | windows (`qmmm_water/2_alchemical/`) |
|---|---|---|---|
| MESA   | 2 | 23 = 21 + 2 | `windows_mesa.txt` |
| MESA-4 | 4 | 22 | `windows_mesa4.txt` |

MESA: 0, 0.1375, 0.2541, 0.3537, 0.4367, 0.5074, 0.5654, 0.6137, 0.6474, 0.6736, 0.6959, 0.7162, 0.7363, 0.7562, 0.7775,
0.8011, 0.8286, 0.8636, 0.9026, 0.9451, 0.975, 0.99, 1. The windows at 0.975 and 0.99 were added to measure G near the coupled end;
they are not part of the placement at equal length, but they are in the lamlist and in MBAR.

MESA-4: 0, 0.0742, 0.1415, 0.2034, 0.2595, 0.3101, 0.3546, 0.3929, 0.4237, 0.4474, 0.4682, 0.4875, 0.5063, 0.5278,
0.5536, 0.585, 0.6245, 0.6712, 0.727, 0.797, 0.8866, 1.
