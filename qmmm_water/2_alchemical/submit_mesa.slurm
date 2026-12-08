#!/bin/bash
# Example: the alchemical transformation on MESA calculation in one job, in a row
# step 1  in.1_equil        100 ps at lambda = 1 from pauli_start.data -> equil.data, equil.restart
# step 2  in.2_mesa_window  every window of windows_mesa.txt, one after another, each from equil.restart with new velocities
# modify the #SBATCH options, modules and LMP for your own environment
# sbatch submit_mesa.slurm
# setup.in, the cubes (c_rho_oxygen.cube, c_rho_hydrogen.cube, empty.cube) and pauli_start.data must be present here.
# MESA-4: windows_mesa4.txt and nwin 22 in in.2_mesa_window, and the n 4 line in mesa_fixes.inc

#SBATCH --job-name=mesa
#SBATCH --nodes=1
#SBATCH --ntasks=32
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=48:00:00
#SBATCH --output=mesa.%j.out

# module load ...                        # MPI, compilers, MKL used to build lmp_mpi
LMP=${LMP:-/path/to/lmp_mpi}             # LAMMPS with DFT-CES2 + fix pauli/mesa
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
ulimit -s unlimited

# step 1: equilibration at the fully coupled state (settings at the top of in.1_equil)
srun $LMP -in in.1_equil

# step 2: all windows (settings at the top of in.2_mesa_window)
srun $LMP -in in.2_mesa_window
