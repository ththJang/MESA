/* ----------------------------------------------------------------------
   fix pauli/mesa  (subroutine of DFT-CES2. Written by T. Jang)

   Syntax
     fix ID group pauli/mesa cubeO elemO cubeH elemH typeO tO keyword value ...

     group        all O and H sites of the 3-site water molecules (e.g. SOLVENT)
     cubeO elemO  cube index and element (RepX) of the O site
     cubeH elemH  cube index and element (RepX) of the two H sites
     typeO tO     atom type of the O site; O has tag t, its H atoms t+1, t+2

     keywords
       lambda value | v_name   coupling parameter in [0,1] (default 1)
       temp T                  temperature (K); required
       n value                 MESA member n > 0 (default 2)
       lamlist N l1 ... lN     path energy at these lambdas
       repxO v, repxH v        RepX override (kcal/mol bohr^3)
       vcore value             core counter threshold for the repulsion on each solvent atom, in kT (default 10, same value in the manuscript)

   Path (one transform per molecule m):
       U_m = V_O + V_H1 + V_H2,  x_m = beta U_m / n,  D_m = lam e^-x_m + 1 - lam
       beta u_m = -n ln D_m,  d(beta u_m)/dlam = n (1 - e^-x_m) / D_m
       force on atom a = f_m (-grad V_a),  f_m = lam e^-x_m / D_m

   Output
     scalar  = path energy (kcal/mol); fix_modify ID energy yes adds it to pe
     vector  1 path energy  2 dU/dlambda  3 sum of V on the solvent atoms  4 atoms with beta V > vcore
             5 max beta V on a solvent atom  6 lambda  6+k path energy at lamlist[k]
     per-atom array: 1 V on the atom; on the O atom also 2 U_m, 3 u_m, 4 du_m/dlam

   No virial (external field): use NVT. Define fix shake AFTER this fix.
------------------------------------------------------------------------- */

#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "fix_pauli_mesa.h"
#include "pauli_mesa_math.h"
#include "atom.h"
#include "comm.h"
#include "domain.h"
#include "error.h"
#include "force.h"
#include "grid.h"
#include "input.h"
#include "memory.h"
#include "update.h"
#include "variable.h"

using namespace LAMMPS_NS;
using namespace FixConst;

static inline int pmod(int a, int n)
{
  int r = a % n;
  return (r < 0) ? r + n : r;
}

static inline void wrap_box(const double *xi, const double *lo, const double *prd, double *w)
{
  for (int d = 0; d < 3; d++) w[d] = xi[d] - prd[d] * floor((xi[d] - lo[d]) / prd[d]);
}

/* ---------------------------------------------------------------------- */

FixPauliMesa::FixPauliMesa(LAMMPS *lmp, int narg, char **arg) :
  Fix(lmp, narg, arg),
  lamstr(NULL), lamlist(NULL), elist(NULL), elist_all(NULL), parray(NULL)
{
  if (narg < 9) error->all(FLERR,"Illegal fix pauli/mesa command");

  cube[0] = force->inumeric(FLERR,arg[3]);
  find(arg[4]);
  double rO = RepX;
  cube[1] = cube[2] = force->inumeric(FLERR,arg[5]);
  find(arg[6]);
  double rH = RepX;
  if (strcmp(arg[7],"typeO") != 0) error->all(FLERR,"Illegal fix pauli/mesa command: typeO expected");
  typeO = force->inumeric(FLERR,arg[8]);
  if (cube[0] < 0 || cube[1] < 0) error->all(FLERR,"Illegal fix pauli/mesa command");

  temperature = -1.0;
  nmesa = 2.0;
  vcore = 10.0;
  lamconst = 1.0;
  lamvar = -1;
  nlist = 0;

  int iarg = 9;
  while (iarg < narg) {
    if (strcmp(arg[iarg],"lambda") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix pauli/mesa command");
      delete [] lamstr;
      lamstr = NULL;
      if (strstr(arg[iarg+1],"v_") == arg[iarg+1]) {
        int n = strlen(&arg[iarg+1][2]) + 1;
        lamstr = new char[n];
        strcpy(lamstr,&arg[iarg+1][2]);
      } else lamconst = force->numeric(FLERR,arg[iarg+1]);
      iarg += 2;
    } else if (strcmp(arg[iarg],"temp") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix pauli/mesa command");
      temperature = force->numeric(FLERR,arg[iarg+1]);
      iarg += 2;
    } else if (strcmp(arg[iarg],"n") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix pauli/mesa command");
      nmesa = force->numeric(FLERR,arg[iarg+1]);
      if (nmesa <= 0.0) error->all(FLERR,"Fix pauli/mesa n must be positive");
      iarg += 2;
    } else if (strcmp(arg[iarg],"lamlist") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix pauli/mesa command");
      nlist = force->inumeric(FLERR,arg[iarg+1]);
      if (nlist < 1 || iarg+2+nlist > narg)
        error->all(FLERR,"Illegal fix pauli/mesa command: lamlist N l1 ... lN");
      delete [] lamlist;
      lamlist = new double[nlist];
      for (int k = 0; k < nlist; k++) {
        lamlist[k] = force->numeric(FLERR,arg[iarg+2+k]);
        if (lamlist[k] < 0.0 || lamlist[k] > 1.0)
          error->all(FLERR,"Fix pauli/mesa lamlist values must lie in [0,1]");
      }
      iarg += 2 + nlist;
    } else if (strcmp(arg[iarg],"repxO") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix pauli/mesa command");
      rO = force->numeric(FLERR,arg[iarg+1]);
      iarg += 2;
    } else if (strcmp(arg[iarg],"repxH") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix pauli/mesa command");
      rH = force->numeric(FLERR,arg[iarg+1]);
      iarg += 2;
    } else if (strcmp(arg[iarg],"vcore") == 0) {
      if (iarg+2 > narg) error->all(FLERR,"Illegal fix pauli/mesa command");
      vcore = force->numeric(FLERR,arg[iarg+1]);
      iarg += 2;
    } else error->all(FLERR,"Illegal fix pauli/mesa command");
  }

  if (rO <= 0.0 || rH <= 0.0)
    error->all(FLERR,"Fix pauli/mesa: unknown element; give repxO / repxH");
  repx[0] = rO; repx[1] = repx[2] = rH;
  if (temperature <= 0.0)
    error->all(FLERR,"Fix pauli/mesa: the temp keyword is required");
  if (!lamstr && (lamconst < 0.0 || lamconst > 1.0))
    error->all(FLERR,"Fix pauli/mesa lambda outside [0,1]");

  scalar_flag = 1;
  global_freq = 1;
  extscalar = 1;
  vector_flag = 1;
  size_vector = 6 + nlist;
  extvector = -1;
  extlist = new int[size_vector];
  extlist[0] = extlist[1] = extlist[2] = extlist[3] = 1;
  extlist[4] = extlist[5] = 0;
  for (int k = 0; k < nlist; k++) extlist[6+k] = 1;
  peratom_flag = 1;
  size_peratom_cols = 4;
  peratom_freq = 1;

  elist = new double[nlist > 0 ? nlist : 1];
  elist_all = new double[nlist > 0 ? nlist : 1];
  for (int k = 0; k < 4; k++) esum[k] = esum_all[k] = 0.0;
  vmax_loc = vmax_all = 0.0;
  lambda = lamconst;
  kT = force->boltz * temperature;
  beta = 1.0 / kT;
  force_flag = 0;
  list_flag = 0;
  nmax = 0;

  if (comm->me == 0) {
    const char *fmt = "pauli/mesa: group %s, O cube %d RepX %g, H cube %d RepX %g, typeO %d, "
      "n %g, lambda %s%s, T %g K, %d lambda-list energies\n";
    char lamtxt[64];
    if (lamstr) sprintf(lamtxt,"v_"); else sprintf(lamtxt,"%g",lamconst);
    if (screen) fprintf(screen,fmt,arg[1],cube[0],repx[0],cube[1],repx[1],typeO,nmesa,
                        lamtxt,lamstr ? lamstr : "",temperature,nlist);
    if (logfile) fprintf(logfile,fmt,arg[1],cube[0],repx[0],cube[1],repx[1],typeO,nmesa,
                         lamtxt,lamstr ? lamstr : "",temperature,nlist);
  }
}

/* ---------------------------------------------------------------------- */

FixPauliMesa::~FixPauliMesa()
{
  delete [] lamstr;
  delete [] lamlist;
  delete [] elist;
  delete [] elist_all;
  delete [] extlist;
  memory->destroy(parray);
}

/* ---------------------------------------------------------------------- */

int FixPauliMesa::setmask()
{
  datamask_read = datamask_modify = 0;
  int mask = 0;
  mask |= POST_FORCE;
  mask |= MIN_POST_FORCE;
  mask |= THERMO_ENERGY;
  return mask;
}

/* ---------------------------------------------------------------------- */

void FixPauliMesa::init()
{
  if (strcmp(update->unit_style,"real") != 0)
    error->all(FLERR,"Fix pauli/mesa requires units real");
  Grid *g = domain->grid;
  if (g == NULL || g->natoms == 0 || g->cvin == NULL)
    error->all(FLERR,"Fix pauli/mesa: no grid loaded (use the grid command)");
  if (cube[0] >= g->nrhocubes || cube[1] >= g->nrhocubes)
    error->all(FLERR,"Fix pauli/mesa: cube index out of range");
  if (domain->triclinic)
    error->all(FLERR,"Fix pauli/mesa requires an orthogonal box");
  if (strstr(update->integrate_style,"respa"))
    error->all(FLERR,"Fix pauli/mesa does not support run_style respa");
  if (atom->map_style == 0)
    error->all(FLERR,"Fix pauli/mesa requires an atom map");
  if (!atom->molecule_flag)
    error->all(FLERR,"Fix pauli/mesa requires molecule IDs");
  if (typeO < 1 || typeO > atom->ntypes)
    error->all(FLERR,"Fix pauli/mesa: typeO out of range");

  if (lamstr) {
    lamvar = input->variable->find(lamstr);
    if (lamvar < 0)
      error->all(FLERR,"Variable for fix pauli/mesa lambda does not exist");
    if (!input->variable->equalstyle(lamvar))
      error->all(FLERR,"Variable for fix pauli/mesa lambda is invalid style");
  }

  kT = force->boltz * temperature;
  beta = 1.0 / kT;

  if (comm->me == 0) {
    double L[3] = {g->gnx*g->gx[0], g->gny*g->gy[1], g->gnz*g->gz[2]};
    double P[3] = {domain->xprd, domain->yprd, domain->zprd};
    for (int d = 0; d < 3; d++)
      if (fabs(L[d] - P[d]) > 1.0e-3*P[d])
        error->warning(FLERR,"Fix pauli/mesa: grid period differs from the box length");
    if (domain->boxlo[0] != 0.0 || domain->boxlo[1] != 0.0 || domain->boxlo[2] != 0.0)
      error->warning(FLERR,"Fix pauli/mesa: box origin is not 0; the grid is anchored at 0");
  }
}

/* ----------------------------------------------------------------------
   check once per run: for every owned atom of the group the O site has
   tag t (type typeO), the H sites t+1, t+2 (not typeO), all three in the
   group, with the same molecule ID
------------------------------------------------------------------------- */

void FixPauliMesa::check_molecules()
{
  int *mask = atom->mask;
  int *type = atom->type;
  tagint *tag = atom->tag;
  tagint *molecule = atom->molecule;
  int nlocal = atom->nlocal;
  int bad = 0, nO = 0;
  for (int i = 0; i < nlocal && !bad; i++) {
    if (!(mask[i] & groupbit)) continue;
    tagint tO;
    if (type[i] == typeO) { tO = tag[i]; nO++; }
    else {
      int j1 = atom->map(tag[i] - 1);
      if (j1 >= 0 && type[j1] == typeO) tO = tag[i] - 1;
      else tO = tag[i] - 2;
    }
    for (int k = 0; k < 3; k++) {
      int j = atom->map(tO + k);
      if (j < 0) { bad = 1; break; }
      if (!(mask[j] & groupbit)) { bad = 2; break; }
      if ((k == 0) != (type[j] == typeO)) { bad = 3; break; }
      if (molecule[j] != molecule[i]) { bad = 4; break; }
    }
  }
  int bad_all;
  MPI_Allreduce(&bad,&bad_all,1,MPI_INT,MPI_MAX,world);
  if (bad_all == 1) error->all(FLERR,"Fix pauli/mesa: site of a molecule not found (atom map / ghost cutoff)");
  if (bad_all == 2) error->all(FLERR,"Fix pauli/mesa: a site of a molecule is not in the fix group");
  if (bad_all == 3) error->all(FLERR,"Fix pauli/mesa: sites are not ordered O, H, H by tag");
  if (bad_all == 4) error->all(FLERR,"Fix pauli/mesa: the three sites have different molecule IDs");
  int nO_all;
  MPI_Allreduce(&nO,&nO_all,1,MPI_INT,MPI_SUM,world);
  if (comm->me == 0) {
    char str[128];
    sprintf(str,"pauli/mesa: %d molecules, tags O,H,H = t,t+1,t+2 match molecule IDs\n",nO_all);
    if (screen) fputs(str,screen);
    if (logfile) fputs(str,logfile);
  }
}

/* ---------------------------------------------------------------------- */

void FixPauliMesa::setup(int vflag)
{
  check_molecules();
  post_force(vflag);
}

void FixPauliMesa::min_setup(int vflag)
{
  check_molecules();
  post_force(vflag);
}

void FixPauliMesa::min_post_force(int vflag)
{
  post_force(vflag);
}

/* ---------------------------------------------------------------------- */

void FixPauliMesa::post_force(int /*vflag*/)
{
  if (lamstr) lambda = input->variable->compute_equal(lamvar);
  else lambda = lamconst;
  if (lambda < -1.0e-12 || lambda > 1.0 + 1.0e-12)
    error->all(FLERR,"Fix pauli/mesa lambda outside [0,1]");
  if (lambda < 0.0) lambda = 0.0;
  if (lambda > 1.0) lambda = 1.0;

  PauliMesaMath::State st;
  PauliMesaMath::prepare(lambda,0,st,nmesa);

  if (atom->nmax > nmax) {
    memory->destroy(parray);
    nmax = atom->nmax;
    memory->create(parray,nmax,4,"pauli/mesa:parray");
    array_atom = parray;
  }

  double **x = atom->x;
  double **f = atom->f;
  int *mask = atom->mask;
  int *type = atom->type;
  tagint *tag = atom->tag;
  int nlocal = atom->nlocal;

  esum[0] = esum[1] = esum[2] = esum[3] = 0.0;
  vmax_loc = 0.0;
  force_flag = 0;
  list_flag = 0;

  double rho, gneg[3], bu, fp, bdudl;

  for (int i = 0; i < nlocal; i++) {
    parray[i][0] = parray[i][1] = parray[i][2] = parray[i][3] = 0.0;
    if (!(mask[i] & groupbit)) continue;

    // O tag of the molecule of atom i (O = t, H = t+1, t+2; checked in setup)
    tagint tO = tag[i];
    if (type[i] != typeO) {
      int jm = atom->map(tag[i] - 1);
      tO = (jm >= 0 && type[jm] == typeO) ? tag[i] - 1 : tag[i] - 2;
    }
    const int me = (int) (tag[i] - tO);

    // repulsion on the three atoms in a fixed order, so that every evaluator of the molecule gets the same U
    // (every site wrapped into the box with the box length first, so all images give the same V)
    double V[3], U = 0.0, w[3];
    for (int k = 0; k < 3; k++) {
      int j = (k == me) ? i : atom->map(tO + k);
      if (j < 0) error->one(FLERR,"Fix pauli/mesa: atom of the molecule missing");
      wrap_box(x[j],domain->boxlo,domain->prd,w);
      V[k] = repx[k] * interp_value(cube[k],w[0],w[1],w[2]);
      U += V[k];
    }

    PauliMesaMath::eval(st,beta*U/nmesa,bu,fp,bdudl);

    // force on the owned atom only: f_m * (-grad V_me), at the same wrapped position as V[me]
    wrap_box(x[i],domain->boxlo,domain->prd,w);
    interp(cube[me],w[0],w[1],w[2],rho,gneg);
    f[i][0] += fp * repx[me] * gneg[0];
    f[i][1] += fp * repx[me] * gneg[1];
    f[i][2] += fp * repx[me] * gneg[2];

    const double bV = beta * V[me];
    esum[2] += V[me];
    if (bV > vcore) esum[3] += 1.0;
    if (bV > vmax_loc) vmax_loc = bV;
    parray[i][0] = V[me];

    if (me == 0) {                      // molecular energies once, by the owner of O
      const double u = kT * bu, dudl = kT * bdudl;
      esum[0] += u;
      esum[1] += dudl;
      parray[i][1] = U;
      parray[i][2] = u;
      parray[i][3] = dudl;
    }
  }
}

/* ----------------------------------------------------------------------
   value of the blurred density read by tri-linear interpolation
   Recalling FixGridForce::triInterValue
------------------------------------------------------------------------- */

double FixPauliMesa::interp_value(int cid, double x, double y, double z)
{
  Grid *gr = domain->grid;
  const int gnx = gr->gnx, gny = gr->gny, gnz = gr->gnz;
  const double gsx = gr->gx[0], gsy = gr->gy[1], gsz = gr->gz[2];
  const double *c = &(gr->cvin[(bigint) gnx*gny*gnz*cid]);
  const int sx = gnz*gny, sy = gnz;

  double px, py, pz;
  if (x < 0) px = (fmod(x,gnx*gsx) + gnx*gsx) / gsx; else px = fmod(x,gnx*gsx) / gsx;
  if (y < 0) py = (fmod(y,gny*gsy) + gny*gsy) / gsy; else py = fmod(y,gny*gsy) / gsy;
  if (z < 0) pz = (fmod(z,gnz*gsz) + gnz*gsz) / gsz; else pz = fmod(z,gnz*gsz) / gsz;
  const int ix = (int) px, iy = (int) py, iz = (int) pz;
  const double xd = px - ix, yd = py - iy, zd = pz - iz;

  int X[2] = {pmod(ix,gnx), pmod(ix+1,gnx)};
  int Y[2] = {pmod(iy,gny), pmod(iy+1,gny)};
  int Z[2] = {pmod(iz,gnz), pmod(iz+1,gnz)};

  double cv[2][2][2];
  for (int a = 0; a < 2; a++)
    for (int b = 0; b < 2; b++)
      for (int d = 0; d < 2; d++)
        cv[a][b][d] = c[Z[d] + Y[b]*sy + X[a]*sx];

  double val = ( ( cv[0][0][0]*(1-xd) + cv[1][0][0]*xd ) * (1-yd)
               + ( cv[0][1][0]*(1-xd) + cv[1][1][0]*xd ) * yd ) * (1-zd)
             + ( ( cv[0][0][1]*(1-xd) + cv[1][0][1]*xd ) * (1-yd)
               + ( cv[0][1][1]*(1-xd) + cv[1][1][1]*xd ) * yd ) * zd;
  if (val < 0.000000001) val = 0.0;
  return val;
}

/* ----------------------------------------------------------------------
   value and -grad, identical to FixPauliMesa::interp (cube index as argument)
------------------------------------------------------------------------- */

void FixPauliMesa::interp(int cid, double x, double y, double z, double &val, double *gneg)
{
  Grid *gr = domain->grid;
  const int gnx = gr->gnx, gny = gr->gny, gnz = gr->gnz;
  const double gsx = gr->gx[0], gsy = gr->gy[1], gsz = gr->gz[2];
  const double *c = &(gr->cvin[(bigint) gnx*gny*gnz*cid]);
  const int sx = gnz*gny, sy = gnz;

  double px, py, pz;
  if (x < 0) px = (fmod(x,gnx*gsx) + gnx*gsx) / gsx; else px = fmod(x,gnx*gsx) / gsx;
  if (y < 0) py = (fmod(y,gny*gsy) + gny*gsy) / gsy; else py = fmod(y,gny*gsy) / gsy;
  if (z < 0) pz = (fmod(z,gnz*gsz) + gnz*gsz) / gsz; else pz = fmod(z,gnz*gsz) / gsz;
  const int ix = (int) px, iy = (int) py, iz = (int) pz;
  const double xd = px - ix, yd = py - iy, zd = pz - iz;

  int X[2] = {pmod(ix,gnx), pmod(ix+1,gnx)};
  int Y[2] = {pmod(iy,gny), pmod(iy+1,gny)};
  int Z[2] = {pmod(iz,gnz), pmod(iz+1,gnz)};

  double cv[2][2][2], cg[3][2][2][2];
  for (int a = 0; a < 2; a++)
    for (int b = 0; b < 2; b++)
      for (int d = 0; d < 2; d++) {
        const int xi = X[a], yi = Y[b], zi = Z[d];
        cv[a][b][d] = c[zi + yi*sy + xi*sx];
        const int xm1 = pmod(xi-1,gnx), xm2 = pmod(xi-2,gnx), xp1 = pmod(xi+1,gnx), xp2 = pmod(xi+2,gnx);
        const int ym1 = pmod(yi-1,gny), ym2 = pmod(yi-2,gny), yp1 = pmod(yi+1,gny), yp2 = pmod(yi+2,gny);
        const int zm1 = pmod(zi-1,gnz), zm2 = pmod(zi-2,gnz), zp1 = pmod(zi+1,gnz), zp2 = pmod(zi+2,gnz);
        cg[0][a][b][d] = -1 * (-1 * c[zi + yi*sy + xp2*sx] + 8 * c[zi + yi*sy + xp1*sx]
                               - 8 * c[zi + yi*sy + xm1*sx] + c[zi + yi*sy + xm2*sx]) / (12 * gsx);
        cg[1][a][b][d] = -1 * (-1 * c[zi + yp2*sy + xi*sx] + 8 * c[zi + yp1*sy + xi*sx]
                               - 8 * c[zi + ym1*sy + xi*sx] + c[zi + ym2*sy + xi*sx]) / (12 * gsy);
        cg[2][a][b][d] = -1 * (-1 * c[zp2 + yi*sy + xi*sx] + 8 * c[zp1 + yi*sy + xi*sx]
                               - 8 * c[zm1 + yi*sy + xi*sx] + c[zm2 + yi*sy + xi*sx]) / (12 * gsz);
      }

  #define TRI(A) ( ( ( A[0][0][0]*(1-xd) + A[1][0][0]*xd ) * (1-yd) \
                   + ( A[0][1][0]*(1-xd) + A[1][1][0]*xd ) * yd ) * (1-zd) \
                 + ( ( A[0][0][1]*(1-xd) + A[1][0][1]*xd ) * (1-yd) \
                   + ( A[0][1][1]*(1-xd) + A[1][1][1]*xd ) * yd ) * zd )
  val = TRI(cv);
  if (val < 0.000000001) val = 0.0;
  gneg[0] = TRI(cg[0]);
  gneg[1] = TRI(cg[1]);
  gneg[2] = TRI(cg[2]);
  #undef TRI
}

/* ---------------------------------------------------------------------- */

double FixPauliMesa::compute_scalar()
{
  if (force_flag == 0) {
    MPI_Allreduce(esum,esum_all,4,MPI_DOUBLE,MPI_SUM,world);
    MPI_Allreduce(&vmax_loc,&vmax_all,1,MPI_DOUBLE,MPI_MAX,world);
    force_flag = 1;
  }
  return esum_all[0];
}

/* ---------------------------------------------------------------------- */

double FixPauliMesa::compute_vector(int n)
{
  if (n < 6) {
    if (force_flag == 0) compute_scalar();
    if (n < 4) return esum_all[n];
    if (n == 4) return vmax_all;
    return lambda;
  }
  if (list_flag == 0) compute_list();
  return elist_all[n-6];
}

/* ----------------------------------------------------------------------
   path energy at each lambda of the list from the stored U_m (owned O atoms)
------------------------------------------------------------------------- */

void FixPauliMesa::compute_list()
{
  int *mask = atom->mask;
  int *type = atom->type;
  int nlocal = atom->nlocal;
  PauliMesaMath::State s;
  for (int k = 0; k < nlist; k++) {
    double e = 0.0;
    if (parray) {
      PauliMesaMath::prepare(lamlist[k],0,s,nmesa);
      for (int i = 0; i < nlocal; i++)
        if ((mask[i] & groupbit) && type[i] == typeO)
          e += PauliMesaMath::energy(s,beta*parray[i][1]/nmesa);
    }
    elist[k] = kT * e;
  }
  MPI_Allreduce(elist,elist_all,nlist,MPI_DOUBLE,MPI_SUM,world);
  list_flag = 1;
}

/* ---------------------------------------------------------------------- */

double FixPauliMesa::memory_usage()
{
  return (double) nmax * 4 * sizeof(double);
}

/* ---------------------------------------------------------------------- */

int FixPauliMesa::find(char *name)
{
  RepX=0.0;
  if(name==NULL) return -1;
  if(strcmp(name,"H") == 0) {RepX=866.6;} // unit: real for RepX
  if(strcmp(name,"O") == 0) {RepX=9766.9;}
  if(strcmp(name,"N") == 0) {RepX=6593.4;}
  if(strcmp(name,"S") == 0) {RepX=2127.6;}
  if(strcmp(name,"C") == 0) {RepX=3231.7;}
  if(strcmp(name,"Li") == 0) {RepX=7091.;}
  if(strcmp(name,"Na") == 0) {RepX=15575.;}
  if(strcmp(name,"K") == 0) {RepX=14753.;}
  if(strcmp(name,"Rb") == 0) {RepX=12086.;}
  if(strcmp(name,"Cs") == 0) {RepX=7047.;}
  if(strcmp(name,"He") == 0) {RepX=14922.;}
  if(strcmp(name,"Ne") == 0) {RepX=13811.;}
  if(strcmp(name,"Ar") == 0) {RepX=6953.;}
  if(strcmp(name,"Kr") == 0) {RepX=4780.;}
  if(strcmp(name,"Xe") == 0) {RepX=2844.;}
  if(strcmp(name,"F") == 0) {RepX=1632.;}
  if(strcmp(name,"Cl") == 0) {RepX=1691.;}
  if(strcmp(name,"Br") == 0) {RepX=1365.;}
  if(strcmp(name,"I") == 0) {RepX=1216.;}
  if(strcmp(name,"P") == 0) {RepX=2744.5;}
  return -1;
}
