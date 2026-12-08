# fix pauli/mesa for the coupling/decoupling of the Pauli repulsion: MESA path per water molecule; lambda (lamv) comes from the window file read by in.2_mesa_window (the example describes a decoupling step)
# one fix for the water group: O cube 0, H cube 1, O type 1; LAMMPS ATOM ID rule: sites O, H1, H2 = t, t+1, t+2
#
# lamlist = the lambda-scheduling (window set) of the path (MBAR needs the path energy of every frame at every window).
# First round (equal length for an ideal gas of rigid water molecules, L_mol): see MOLECULAR_MESA.md, Sec. 4.
# Second round: placed at equal length measured in water
# from the standard deviation of beta*dU/dlam of the first round (eight sets), K = ceil(2L) + 1.
#   MESA   (n 2): K = 23 = 21 windows at equal length + 2 check windows at lambda = 0.975 and 0.99
#   MESA-4 (n 4): K = 22
# The same lists, one value per line, are in windows_mesa.txt and windows_mesa4.txt (index widx = line number - 1).

# Example
# MESA (n = 2), K = 23
fix mesaW SOLVENT pauli/mesa 0 O 1 H typeO 1 lambda ${lamv} temp 300.0 n 2 lamlist 23 0 0.1375 0.2541 0.3537 0.4367 0.5074 0.5654 0.6137 0.6474 0.6736 0.6959 0.7162 0.7363 0.7562 0.7775 0.8011 0.8286 0.8636 0.9026 0.9451 0.975 0.99 1
fix_modify mesaW energy yes

# MESA-4 (n = 4), K = 22: use this line instead of the two above
#fix mesaW SOLVENT pauli/mesa 0 O 1 H typeO 1 lambda ${lamv} temp 300.0 n 4 lamlist 22 0 0.0742 0.1415 0.2034 0.2595 0.3101 0.3546 0.3929 0.4237 0.4474 0.4682 0.4875 0.5063 0.5278 0.5536 0.585 0.6245 0.6712 0.727 0.797 0.8866 1
#fix_modify mesaW energy yes
