/* ----------------------------------------------------------------------
   fix pauli/mesa: alchemical removal of the DFT-CES2 Pauli repulsion,
   with the path applied once per rigid 3-site water molecule to the sum
   of the repulsions:

       U_m = V_O(r_O) + V_H(r_H1) + V_H(r_H2),  V_s = RepX_s * rho_hat_s
       beta u_m = -n ln[ lam exp(-beta U_m / n) + 1 - lam ]
       force on atom a = f_m * (-grad V_a),  f_m = du_m/dU_m

   For LAMMPS 11Aug2017 patched with DFT-CES2.
	 Copyright tjang@caltech.edu
------------------------------------------------------------------------- */

#ifdef FIX_CLASS

FixStyle(pauli/mesa,FixPauliMesa)

#else

#ifndef LMP_FIX_PAULI_MESA_H
#define LMP_FIX_PAULI_MESA_H

#include "fix.h"

namespace LAMMPS_NS {

class FixPauliMesa : public Fix {
 public:
  FixPauliMesa(class LAMMPS *, int, char **);
  ~FixPauliMesa();
  int setmask();
  void init();
  void setup(int);
  void min_setup(int);
  void post_force(int);
  void min_post_force(int);
  double compute_scalar();
  double compute_vector(int);
  double memory_usage();

 private:
  int cube[3];           // cube index for site 0 (O), 1, 2 (H)
  double repx[3];        // RepX for site 0, 1, 2 (kcal/mol bohr^3)
  int typeO;             // atom type of the O site
  double temperature, kT, beta;
  double nmesa;          // MESA member n
  double vcore;

  char *lamstr;
  int lamvar;
  double lamconst;
  double lambda;

  int nlist;
  double *lamlist;
  double *elist, *elist_all;
  int list_flag;

  double esum[4], esum_all[4];   // E_path, dU/dlam, sum of V on the atoms, n_core (atoms)
  double vmax_loc, vmax_all;
  int force_flag;

  int nmax;
  double **parray;       // per-atom: V on the atom; on O also U_m, u_m, du_m/dlam (kcal/mol)

  void interp(int, double, double, double, double &, double *);
  double interp_value(int, double, double, double);
  double RepX;           // Pauli Repulsion parameter of atomic species X in kcal/mol bohr3 (set by find)
  int find(char *);
  void check_molecules();
  void compute_list();
};

}

#endif
#endif
