# GRID.C

## Fixes required:
Translation using mouse button
Save current view automatically or by recall
Bug with scalar colouring radio button
No need to pause when job finished before re-starting
Library cases point to nowhere
void init()
Brief description: This module sets up the a array 
Arguments: none
Main functions called: block_mem()
Returns: void
grid()

** Brief description: ** This module calls the program solver
Arguments: int resume (TRUE for restarts FALSE for initial start)
Main functions called: solver()
Other functions called: patch()
Returns: void

 solver()

Brief description: This is the main linear equation solver
Arguments: int resume = TRUE for restarts or FALSE for initial start
Main functions called: 
Other functions called: 
Returns: void
Description: Solves sets of linear algebraic equations having the form, 
		
*pP is a pointer to the value ?P, corresponding to the current solved-for filed variable variable, ivar.  The following indexing is used,

	pP = pf + nyz*(i-1) + nz*(j-1) + k-1;

where pf is the zeroth location of pP and 1 ? i ? nx, 1 ? j ? nx, 1 ? k ? nx. The source term is also linearized as follows,  where V is a reference value, and C is a source-term coefficient.

The main control logic of the program is as follows.

Fix location of monitor point location; imon, jmon, kmon
Initialize all field variables, ivar.
Read grid andor field data files

for (isweep=1; isweep <= lsweep; isweep++){
   totsweep++;
   for(ivar = varmin; ivar <= varmax; ivar++) { 
Set minimum and maximum limits, pmin, pmax for ?P 
Set Coefficients and Values for boundary conditions and other user-defined source terms
Compute linear coefficients, a, in finite-volume equations
Compute built-in source terms due to co-ordinate geometry etc. 
Call iterative scheme, either point, line, slab or whole-field and store sum of the (square of the) residual errors for current field-variable.
Store monitor-point values for current field variable
}
Output residuals and monitor-point values
Adapt mesh and re-compute metric coefficients
} 

 block_mem(float *a)
Brief description: Partions memory
Address arithmetic is as follows:
p(i,j,k) = pf + ny*nz*(i-1) + nz*(j-1) + (k-1)
 void point(int i,int j,int k,float xc,float yc,float zc)
Description: This function moves point (i,j,k) to (xc,yc,zc) 
 void sorcor(int ivar, int isweep)
Brief description: Source corrections for Beale type problems dum 4, dum5, dum6 are used for static class storage, These should not be changed elsewhere in the program 
 void sorcinv(int ivar,int inverse,int isweep)
Arguments: int ivar,int inverse,int isweep
Main functions called: 
Other functions called: 
Returns: void
Detailed description: Source corrections for Thomas  and Middlecoff type problems dum 4, dum5, dum6 are used for static class storage, These should not be changed elsewhere in the program 
 void sorcer(int ivar,int inverse)
Arguments: int ivar,int inverse
Main functions called: 
Other functions called: 
Returns: void
 void velcont(int ivar,float *pf)
Brief description: Computes contravariant velocity components from Cartesian values using simple tripleting 
Arguments: int ivar,float *pf
Main functions called: 
Other functions called: 
Returns: void
Description:
 void gridcor(float *pf, float rlx)
Brief description: Grid correction procedure 
Arguments: float *pf, float rlx
Main functions called: 
Other functions called: 
Returns: void
Description:

 void reint(pf, r)
Brief Description:  Reinterpolation procedure 
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void sor(int i)
Brief Description: Generates source terms u1, u2, u3 according to convection-diffusion formulation
Arguments: int i
Main functions called:
Other functions called: 
Returns: void
Description:

 void sor2(int ivar, int n)
Brief description: Generates source terms u1, u2, u3
according to a logarithmic prescriptions
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
 int sor3(int ivar, int iopt)
Brief description: Generates source terms according to a geometric progression 
return OK;
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 int sor4(int ivar, int iopt,short inverse)
Brief description: Generates source terms for according to a geometric progression for an inverse formulation dum1-dum4 are used
Arguments:
Main functions called: 
Other functions called: 
Returns: OK
Description:
 int sor5(int ivar)
Brief description: Generates inertial source terms 
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 int aco(int ivar,float *pf,short diff,short conv,float gamma,short nonort)
Brief description: Calculates linear coefficients and built in source
terms in finite-volume equations  
Arguments: 
Main functions called: 
Other functions called: 
Returns: OK
Description:
 int acoinv(int ivar,float *pf,short diff,short conv,float gamma,short nonort)
Brief Description:  Calculates linear coefficients and built in source
terms for an inverse formulation
Arguments:
Main functions called: 
Other functions called: 
Returns: OK
Description:
 float pntsol(float *pf, float pmin, float pmax, float *aaWf, float *aaEf,  float *aaSf, float *aaNf, float *aaLf, float *aaHf,float rlx)
Bried description: Pointwise-wise solver : Explicit Jacobi or implicit Gauss point-by-point procedure. NB: Intermediate values are stored in dum1 
Arguments:
Returns: res= residual for current field variable
Main functions called:
Other functions called: 
Returns: void
Description:

 float linsol(float *pf, float pmin, float pmax, float *aaWf, float *aaEf,  float *aaSf, float *aaNf, float *aaLf, float *aaHf, float rlx)
Brief Description: Line-wise solver  using an implicit block TDMA scheme i is the inner (line) direction. Iterations are performed block-wise.
Arguments: 
Main functions called: 
Other functions called: 
Returns: res
Description:
 float slabsol(float *pf, float pmin, float pmax, float *aaWf, float *aaEf,  float *aaSf, float *aaNf, float *aaLf, float *aaHf,float rlx)
Description: Slab-wise solver over j-k plane,  i is the outer direction
Arguments: 
Main functions called: 
Other functions called: 
Returns: res
Description:
 float whlsol(float *pf, float pmin, float pmax, float *aaWf, float *aaEf,  float *aaSf, float *aaNf, float *aaLf, float *aaHf, float rlx)
Brief description: Implicit whole-field solver. i is the outer direction
Arguments: 
Main functions called: 
Other functions called: 
Returns: res
Description:
 int ENHB(float *pf, float *aaWf, float *aaEf,  float *aaSf, float *aaNf, float *aaLf, float *aaHf, int i,int j,int k)
Brief description: Whole-field coefficient evaluator
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
Returns: OK
 float PB(float *pf,float pmin,float pmax, int i,int j,int k,int iiter, float rlx)
Brief description: Whole-field value evaluator, returns residual at a single cell   
Arguments: 
Main functions called: 
Other functions called: 
Returns: OK
Description:
int order (int i,int j,int k,int *aaWf,int *aaEf, int *aaSf,int *aaNf,int *aaLf,int *aaHf)
Brief description: Sets order of solver loops
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
Returns: OK
Description: For point, slab and whole-field solvers i is the outer loop variable, j the middle loop variable and k the inner loop variable
For line solver i is the inner loop variable, j the middle loop variable and k the outer loop variable

 int  svort(void)
Brief description: Computes circulation x area around node 
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
Returns OK;

 int ssor(int ivar, float rlx)
Brief description: Source terms for 3D stream functions 
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 int ssor2 (int ivar,float rlx)
Brief description: Computes source terms for stream functions at cell interfaces
Arguments: 
Main functions called: 
Other functions called: 
Returns: OK
Description:
GUTIL.C
 void cint3(float r0, float alph,float x0,float y0)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void cint(float r0, float alph)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void conint(float r0,float alph)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void cint2(float r0,float alph)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void dint(void)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void nint(void)
Brief Description: This function forces the data in the patch to conform
   to NACA airfoil profile
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void rmove(float xc,float yc,float zc)
Brief Description: This function translates the data in the patch by (xc,yc,zc) 
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void pt(int i,int j,int k,float xc,float yc,float zc)
Brief Description: This function sets point (i,j,k) to (xc,yc,zc) 
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void line(float xmin,float ymin,float zmin, float xmin, ymin, zmin, float xmax, ymax, zmax, float m)
Brief Description: This function draws a line from (xmin,ymin,zmin)
to (xmax, ymax, zmax) m is the power index
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void line2(float m)
Brief Description: This function draws a line between two pre-defined points
m is the power index
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void plane4(float b1, float b2)
Brief Description: This function draws a "plane" between four pre-defined points m is the power index
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void block8(float b1,float b2,float b3)
Brief Description: This function draws a "block" between eight pre-defined points
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void arc(float xo,float yo,float zo, float xmin,float ymin,float zmin, float xmax,float ymax,float zmax,float pwr)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
This function draws a circular arc centre (xo, yo, zo) from (xmin,ymin,zmin) to (xmax, ymax, zmax) inthe x-y plane only
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void cart(float xmin,float ymin,float zmin, float xmax,float ymax,float zmax, float mx,float my,float mz)
Brief Description: Generates a Cartesian grid from (xmin,ymin,zmin) to (xmax,ymax,zmax) using geometric progressions with concentration factor mx, my, mz respectively
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void polar(float angmin,float angmax,float rinner,float router, float zlen,float mx,float my,float mz)
Brief Description: This function draws a cylindrical polar grid with x = theta, y = r, z = z) ang is in degrees
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void sphere(float thmin,float thmax,float phimin,float phimax, float rinner,float router,float mx,float my,float mz) 
Brief Description: This function draws a cylindrical polar grid with x = theta, y = r, z = phi) ang is in degrees
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void tfi(char f1,char f2,char f3,int ndim)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:

 void tfi1(char f1,char f2,char f3,int ndim, float *sf)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
x = F1 + F2 + F3 
F1 = (1-r)*x(xif,eta,zeta) + r*x(xil,eta,zeta)

 void calcen()
Brief Description: Computes locations of cell centres and re-allocates memory using cell-centred scheme 
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:

 void met(int covar)
Brief Description: Computes all 9 contravariant metric components sqrt(g)*g^ij at cell interfaces
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:

 void metcorn(void )
Brief Description: Computes contravariant metric components g^ij at node points (corners) 
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:

 void metcen(void)
Brief Description: Computes 6 contravariant metric components sqrt(g)*g^ij at cell centres
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:

 void coval(float co,float val)
Brief Description: Sets constant coefficients and values over the current block  
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:

 void covlp(float co,float *vf,int iof)
Brief Description: Sets coefficients and variable values over the current block, iof refers to the offsets
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:

 void cvlpp(float *cof,float *valf,int iof)

 Brief Description: Sets coefficients and variable values over the current block, iof refers to the offsets 
     float *cof, *valf;
     int iof;
 Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:

 void setval(float *vf,float val)
Brief Description: Sets a single field value over the current block  

Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void setp(float *pf,float *qf,float r)
Brief Description: Sets p = (1-r)*p + r*q
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:

GBC.C
 void bc(int ivar,float *pf,short xmif,short ymif,short zmif, short xmaf,short ymaf,short zmaf)
Brief description: Sets Neumann (default) and Dirchlet boundary conditions at 6 boundary faces
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:

void remesh(int iarg,char larg, short dirichlet)
Brief description: Remeshes grid boundary points for library examples   
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void refval(float *pf, int refval, float m)
 Brief description: Sets reference boundary points.  If refval=0, values of *p are set according to 
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void xrefval(float *pf, int refval, float m)
Brief description:  Sets reference boundary points for 3D VW. If refval = 0, then  where  and . Otehrwise values of ?P are set to those at refval

Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void newrefval(float *pf, int ijk, int refval, float m)
Brief description:  Sets reference boundary points 
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void bcfix(float *pf)
Brief description:  Sets reference boundary points 
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
GIO.C
 void pop_error(char *error)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void read_grid(char *file, char form)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void write_grid(char *file, char form)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void read_source(char *file, char form, float *q1,float *q2,float *q3,float *q4,float *q5)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void write_source(char *file, float *q1,float *q2,float *q3,float *q4,float *q5)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void read_script()
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void write_script()
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void oldread_grid()
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void patch(int ix1,int iy1,int iz1,int ix2,int iy2,int iz2)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
GEX.C
 void inigrid(int iarg, char larg)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:
 void readgrid(int iarg)
Arguments: 
Main functions called: 
Other functions called: 
Returns: void
Description:

14-May-26

Page 28

