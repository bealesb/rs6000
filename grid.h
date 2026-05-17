extern float *xf, *yf, *zf, *stck, *top;
extern float *xif, *etaf, *zetaf;
extern float *u1f, *v1f, *w1f;
extern float *xiref, *etaref, *zetaref;
extern float *aWf, *aEf, *aSf, *aNf, *aLf, *aHf;
extern float *sxf, *syf, *szf;
extern float *cf, *cvf;
extern float *g11ef, *g12ef, *g13ef;
extern float *g22nf, *g12nf, *g23nf;
extern float *g33hf, *g13hf, *g23hf;
extern float *gef, *gnf, *ghf;
extern float *tmp1f;
extern float rnx, rny, rnz;
extern float alpha, aF;
extern int nx, ny, nz, nxm1, nym1, nzm1, nyz, nxyz;
extern int ixf, iyf, izf, ixl, iyl, izl;
extern int liter, lsweep;
extern char ldir, sdir;
extern float *adim;
extern float P, Q, R;
extern float bx, by, bz;

# define SMALL 1.0e-20
# define BIG 1.0e+20
# define ZERO 0.0e+00
# define TRUE 1
# define FALSE 0
# define PI 3.1415926535
# define E  2.7182818280
# define mx(a,b) (((a) > (b)) ? (a) : (b))
# define mn(a,b) (((a) < (b)) ? (a) : (b))
# define exn(x,p) (((p*p) > (SMALL)) ? ((1-exp(x*p))/(1.-exp(p))): (x))



