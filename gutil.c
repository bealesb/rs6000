#include "stdio.h"
#include "stdlib.h"
#include "math.h"
#define AMAX 5000000

cint(r0,alph)
     float r0, alph;    
     
     /* This function forces the data in the patch to conform
      to the circle x^2 + y^2 = r0^2 */
{
#include "grid.h"
  float *xc, *yc, *zc;
  float x0, y0, lambda;
  int i, j, k;     
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	xc = xf + nyz*(i-1) + nz*(j-1) + k-1;
	yc = yf + nyz*(i-1) + nz*(j-1) + k-1;
	x0 = *xc;
	y0 = *yc;
	lambda =  1.-sqrt((x0*x0+y0*y0)/(r0*r0)) ;
	*xc = (1.-alph)**xc + alph*x0/(1.-lambda);  
	*yc = (1.-alph)**yc + alph*y0/(1.-lambda);  
      }
  return;
}

cint2(r0,alph)
     float r0, alph;    
     
     /* This function forces the data in the patch to conform
      to the circle x^2 + y^2 = r0^2 */
{
#include "grid.h"
  float *xc, *yc, *zc;
  float x0, y0, lambda;
  int i, j, k;     
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	xc = xf + nyz*(i-1) + nz*(j-1) + k-1;
	yc = yf + nyz*(i-1) + nz*(j-1) + k-1;
	*yc = sqrt(r0*r0-*xc**xc);
      }
  return;
}


dint()
     
{
#include "grid.h"
  float *xc, *yc, *zc;
  float x0, y0, term;
  int i, j, k;     
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	xc = xf + nyz*(i-1) + nz*(j-1) + k-1;
	yc = yf + nyz*(i-1) + nz*(j-1) + k-1;
	*yc = 2.*(*xc-1.);  
      }
  return;
}


nint()
     
     /* This function forces the data in the patch to conform
      to NACA airfoil profile*/
{
#include "grid.h"

#define naca0(x,t) 5.*(t)*(.2969*sqrt(x)-.126*(x)-.3516*(x)*(x)+.2843*(x)*(x)*(x)\
-.1015*(x)*(x)*(x)*(x))/1.008930411365
  float *xc, *yc, *zc;
  float x0, y0;
  int i, j, k;     
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	xc = xf + nyz*(i-1) + nz*(j-1) + k-1;
	yc = yf + nyz*(i-1) + nz*(j-1) + k-1;
	x0 = *xc;
	y0 = *yc;
	x0 += .5;
	*yc = naca0(x0,.12);
      }
  return;
}

rmove(xc,yc,zc)
     float xc, yc, zc;    
     
     /* This function translates the data in the patch by (xc,yc,zc) */
{
#include "grid.h"
  int i, j, k;     
  float *p;
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	p = xf + nyz*(i-1) + nz*(j-1) + k-1;
	*p += xc;
	p = yf + nyz*(i-1) + nz*(j-1) + k-1;
	*p += yc;
	p = zf + nyz*(i-1) + nz*(j-1) + k-1;
	*p += zc;
      }
  return;
}


line(xmin,ymin,zmin,xmax,ymax,zmax,m)
     float xmin, ymin, zmin;
     float xmax, ymax, zmax;
     float m;

     /* This function draws a line from (xmin,ymin,zmin)
	to (xmax, ymax, zmax) m is the power index
	*/
{
#include "grid.h"
  float *p;
  float r, term;
  int i, j, k, ijk;
  /* x-direction */
  switch(ldir){
  case 'x':
    for(i = ixf; i <= ixl; i++){
      term = (i-ixf);
      term /= (ixl-ixf);
      r = exn(term,m);
      p = xf + nyz*(i-1) + nz*(iyf-1) + izf-1;
      *p = xmin + (xmax-xmin)*r;
      p = yf + nyz*(i-1) + nz*(iyf-1) + izf-1;
      *p = ymin + (ymax-ymin)*r;
      p = zf + nyz*(i-1) + nz*(iyf-1) + izf-1;
      *p = zmin + (zmax-zmin)*r;
    }
      break;
  case 'y':
    /* y-direction */
    for(j = iyf; j <= iyl; j++){
      term = (j-iyf);
      term /= (iyl-iyf);
      r = exn(term,m);
      p = xf + nyz*(ixf-1) + nz*(j-1) + izf-1;
      *p = xmin + (xmax-xmin)*r;
      p = yf + nyz*(ixf-1) + nz*(j-1) + izf-1;
      *p = ymin + (ymax-ymin)*r;
      p = zf + nyz*(ixf-1) + nz*(j-1) + izf-1;
      *p = zmin + (zmax-zmin)*r;
    }
      break;
  case 'z':
    /* z-direction */
    for(k = izf; k <= izl; k++){
      term = (k-izf);
      term/= (izl-izf);
      r = exn(term,m);
      p = xf + nyz*(ixf-1) + nz*(iyf-1) + k-1;
      *p = xmin + (xmax-xmin)*r;
      p = yf + nyz*(ixf-1) + nz*(iyf-1) + k-1;
      *p = ymin + (ymax-ymin)*r;
      p = zf + nyz*(ixf-1) + nz*(iyf-1) + k-1;
      *p = zmin + (zmax-zmin)*r;
    }
      break;
  default:
    printf ("Error in variable ldir =%c\n",ldir); 
    break;
  }
  return;
}


line2(m)
     float m;
     
     /* This function draws a line between two pre-defined points
	m is the power index
	*/
{
#include "grid.h"
  float *p;
  float r, term;
  float xmin, ymin, zmin;
  float xmax, ymax, zmax;
  int i, j, k, ijk;
  /* x-direction */
  xmin = *(xf + nyz*(ixf-1) + nz*(iyf-1) + izf-1);
  xmax = *(xf + nyz*(ixl-1) + nz*(iyl-1) + izl-1);
  ymin = *(yf + nyz*(ixf-1) + nz*(iyf-1) + izf-1);
  ymax = *(yf + nyz*(ixl-1) + nz*(iyl-1) + izl-1);
  zmin = *(zf + nyz*(ixf-1) + nz*(iyf-1) + izf-1);
  zmax = *(zf + nyz*(ixl-1) + nz*(iyl-1) + izl-1);
  switch(ldir){
  case 'x':
    for(i = ixf; i <= ixl; i++){
      term = (i-ixf);
      term /= (ixl-ixf);
      r = exn(term,m);
      p = xf + nyz*(i-1) + nz*(iyf-1) + izf-1;
      *p = xmin + (xmax-xmin)*r;
      p = yf + nyz*(i-1) + nz*(iyf-1) + izf-1;
      *p = ymin + (ymax-ymin)*r;
      p = zf + nyz*(i-1) + nz*(iyf-1) + izf-1;
      *p = zmin + (zmax-zmin)*r;
    }
    break;
  case 'y':
    /* y-direction */
    for(j = iyf; j <= iyl; j++){
      term = (j-iyf);
      term /= (iyl-iyf);
      r = exn(term,m);
      p = xf + nyz*(ixf-1) + nz*(j-1) + izf-1;
      *p = xmin + (xmax-xmin)*r;
      p = yf + nyz*(ixf-1) + nz*(j-1) + izf-1;
      *p = ymin + (ymax-ymin)*r;
      p = zf + nyz*(ixf-1) + nz*(j-1) + izf-1;
      *p = zmin + (zmax-zmin)*r;
    }
      break;
  case 'z':
    /* z-direction */
    for(k = izf; k <= izl; k++){
      term = (k-izf);
      term/= (izl-izf);
      r = exn(term,m);
      p = xf + nyz*(ixf-1) + nz*(iyf-1) + k-1;
      *p = xmin + (xmax-xmin)*r;
      p = yf + nyz*(ixf-1) + nz*(iyf-1) + k-1;
      *p = ymin + (ymax-ymin)*r;
      p = zf + nyz*(ixf-1) + nz*(iyf-1) + k-1;
      *p = zmin + (zmax-zmin)*r;
    }
      break;
  default:
    printf ("Error in variable ldir =%c\n",ldir); 
    break;
  }
  return;
}

plane4()
     
     /* This function draws a "plane" between four pre-defined points
	m is the power index
	*/
{
#include "grid.h"
  int i1, j1, k1, i2, j2, k2;
  int i, j, k, ijk;
  i1 = ixf;
  j1 = iyf;
  k1 = izf;
  i2 = ixl;
  j2 = iyl;
  k2 = izl;
  switch(sdir){
  case 'x':
    ldir = 'y';
    patch(i1,j1,k1,i1,j2,k1);
    line2(0.);
    patch(i1,j1,k2,i1,j2,k2);
    line2(0.);
    ldir = 'z';
    patch(i1,j1,k1,i1,j1,k2);
    line2(0.);
    patch(i1,j2,k1,i1,j2,k2);
    line2(0.);
    patch(i1,j1,k1,i2,j2,k2);
    tfi('y','z','x',2);
    break;
  case 'y':
    ldir = 'x';
    patch(i1,j1,k1,i2,j1,k1);
    line2(0.);
    patch(i1,j1,k2,i2,j1,k2);
    line2(0.);
    ldir = 'z';
    patch(i1,j1,k1,i1,j1,k2);
    line2(0.);
    patch(i1,j2,k1,i1,j2,k2);
    line2(0.);
    patch(i1,j1,k1,i2,j2,k2);
    tfi('z','x','y',2);
    break;
  case 'z':
    ldir = 'x';
    patch(i1,j1,k1,i2,j1,k1);
    line2(0.);
    patch(i1,j2,k1,i2,j2,k1);
    line2(0.);
    ldir = 'y';
    patch(i1,j1,k1,i1,j2,k1);
    line2(0.);
    patch(i2,j1,k1,i2,j2,k1);
    line2(0.);
    patch(i1,j1,k1,i2,j2,k2);
    tfi('x','y','z',2);
    break;
  default:
    printf ("Error in variable ldir =%c\n",ldir); 
    break;
  }
  return;
}

block8()
     
     /* This function draws a "block" between eight pre-defined points
      */
{
#include "grid.h"
  int i1, j1, k1, i2, j2, k2;
  int i, j, k, ijk;
  i1 = ixf;
  j1 = iyf;
  k1 = izf;
  i2 = ixl;
  j2 = iyl;
  k2 = izl;
  sdir = 'x';
  patch(i1,j1,k1,i1,j2,k2);
  plane4();
  patch(i2,j1,k1,i2,j2,k2);
  plane4();
  sdir = 'y';
  patch(i1,j1,k1,i2,j1,k2);
  plane4();
  patch(i1,j2,k1,i2,j2,k2);
  plane4();
  sdir = 'z';
  patch(i1,j1,k1,i2,j2,k1);
  plane4();
  patch(i1,j1,k2,i2,j2,k2);
  plane4();
  patch(i1,j1,k1,i2,j2,k2);
  tfi('x','y','z',3);
  return;
}

arc(xo,yo,zo,xmin,ymin,zmin,xmax,ymax,zmax,pwr)

     
     float xo, yo, zo;
     float xmin, ymin, zmin;
     float xmax, ymax, zmax;
     float pwr;

     /* This function draws a circular arc centre (xo, yo, zo)
	from (xmin,ymin,zmin) to (xmax, ymax, zmax) in
	the x-y plane only
	*/

{
#include "grid.h"
  float *p;
  float ang;
  float r, rad, perp;
  int i, j, k, ijk;
  rad = (xmin-xo)*(xmin-xo) + (ymin-yo)*(ymin-yo) + (zmin-zo)*(zmin-zo);
  rad = sqrt(rad);
  perp = (xmin-xmax)*(xmin-xmax) + (ymin-ymax)*(ymin-ymax)
    + (zmin-zmax)*(zmin-zmax);
  perp/=2;
  ang = asin(perp/rad);
  ang *= ang;
  /* x-direction */
    switch(ldir){
    case 'x':
      for(i = ixf; i <= ixl; i++){
	r = ang*(i-ixf)/((ixl-ixf)*2);
	p = xf + nyz*(i-1) + nz*(iyf-1) + izf-1;
	*p = xmin + rad*sin(r);
	p = yf + nyz*(i-1) + nz*(iyf-1) + izf-1;
	*p = ymin + rad*cos(r);
	p = zf + nyz*(i-1) + nz*(iyf-1) + izf-1;
	*p = zmin;
      }
      break;
    default:
      printf ("Error in variable ldir =%c\n",ldir); 
      break;
    }
  return;
}

cart(xmin,ymin,zmin,xmax,ymax,zmax,mx,my,mz)
     float xmin, ymin, zmin;
     float xmax, ymax, zmax;
     float mx, my, mz;

  /* Generates a Cartesian grid from (xmin,ymin,zmin) to 
   (xmax,ymax,zmax) using geometric progressions with concentration
   factor mx, my, mz respectively*/

{
#include "grid.h"
  float *p;
  float lambda, term;
  int i, j, k, ijk;
  
  /* x-direction */
  
  for(i = ixf; i <= ixl; i++){
    term = (i-ixf);
    term/= (ixl-ixf);
    lambda = exn(term,mx);
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	p = xf + nyz*(i-1) + nz*(j-1) + k-1;
	*p = (1.-lambda)*xmin + lambda*xmax;
      }
  }
  /* y-direction */
  for(j = iyf; j <= iyl; j++){
    term = (j-iyf);
    term/= (iyl-iyf);
    lambda = exn(term,my);
    for(i = ixf; i <= ixl; i++)
      for(k = izf; k <= izl; k++){
	p = yf + nyz*(i-1) + nz*(j-1) + k-1;
	*p = (1.-lambda)*ymin + lambda*ymax;
      }
  }
  /* z-direction */
  for(k = izf; k <= izl; k++){
    term = (k-izf);
    term/= (izl-izf);
    lambda = exn(term,mz);
    for(i = ixf; i <= ixl; i++)
      for(j = iyf; j <= iyl; j++){
	p = zf + nyz*(i-1) + nz*(j-1) + k-1;
	*p = (1.-lambda)*zmin + lambda*zmax;
      }
  }
  return;
}

polar(angmin,angmax,rinner,router,zlen,mx,my,mz)
     
     float angmin,angmax, rinner,router,zlen;
     float mx, my, mz;
     
     /* This function draws a cylindrical polar grid
	with x = theta, y = r, z = z)
	ang is in degrees
	*/
     
{
#include "grid.h"
  float *p;
  float ri, rj, rk, rad, ang;
  float term;
  int i, j, k, ijk;
  /* x-direction */
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	term = (i-ixf);
	term/= (ixl-ixf+SMALL);
	ri = exn(term,mx);
	term = (j-iyf);
	term/=(iyl-iyf+SMALL);
	rj = exn(term,my);
	term = (k-izf);
	term/=(izl-izf+SMALL);
	rk = exn(term,mz);
	rad = (1.-rj)*rinner + rj*router;
	ang = PI*(angmin+(angmax-angmin)*ri)/180.;
	p = xf + nyz*(i-1) + nz*(j-1) + k-1;
	*p = rad*cos(ang);
	p = yf + nyz*(i-1) + nz*(j-1) + k-1;
	*p = rad*sin(ang);
	p = zf + nyz*(i-1) + nz*(j-1) + k-1;
	*p = zlen*rk;
      }
  return;
}

sphere(thmin,thmax,phimin,phimax,rinner,router,mx,my,mz)
     
     float thmin,thmax,phimin,phimax,rinner,router;
     float mx, my, mz;
     
     /* This function draws a cylindrical polar grid
	with x = theta, y = r, z = phi)
	ang is in degrees
	*/
     
{
#include "grid.h"
  float *p;
  float ri, rj, rk, rad, ang1, ang2;
  float term;
  int i, j, k, ijk;
  /* x-direction */
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	term = (i-ixf);
	term/= (ixl-ixf);
	ri = exn(term,mx);
	term = (j-iyf);
	term/=(iyl-iyf);
	rj = exn(term,my);
	term = (k-izf);
	term/=(izl-izf);
	rk = exn(term,mz);
	rad = (1.-rj)*rinner + rj*router;
	ang1 = (1.-ri)*thmin + ri*thmax;
	ang1 *= PI/180.;
	ang2 = (1.-rk)*phimin + rk*phimax;
	ang2 *= PI/180.;
	p = xf + nyz*(i-1) + nz*(j-1) + k-1;
	*p = rad*cos(ang1)*sin(ang2);
	p = yf + nyz*(i-1) + nz*(j-1) + k-1;
	*p = rad*sin(ang1)*sin(ang2);
	p = zf + nyz*(i-1) + nz*(j-1) + k-1;
	*p = rad*cos(ang2);
      }
  return;
}

tfi(f1,f2,f3,ndim)
     char f1, f2, f3;
     int ndim;
{
#include "grid.h"
  float *x1f, *x2f, *x3f, *y1f, *y2f, *y3f, *z1f, *z2f, *z3f;
  float *p, *p1, *p2, *p3;
  float *pf, *pl, *p1f, *p1l, *p2f, *p2l;
  float r1, r2;
  int i, j, k, ijk;
  int ijkf, ijkl;
  x1f = stck; 
  y1f = stck + nxyz;
  z1f = stck + 2*nxyz;
  x2f = stck + 3*nxyz; 
  y2f = stck + 4*nxyz;
  z2f = stck + 5*nxyz;
  x3f = stck + 6*nxyz; 
  y3f = stck + 7*nxyz;
  z3f = stck + 8*nxyz;
  top = stck + 9*nxyz;
  adim = top-xf;
  if (adim>AMAX){    
    printf ("Increase constant AMAX to %i\n",adim); 
    return;
  }

  /* F1 */
  
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	ijk = nyz*(i-1) + nz*(j-1) + k-1;
	switch(f1){
	case 'x':
	  ijkf = nyz*(ixf-1) + nz*(j-1) + k-1;
	  ijkl = nyz*(ixl-1) + nz*(j-1) + k-1;
	  r2 = (i-ixf);
	  r2 /= ixl-ixf;
	  r1 = (ixl-i);
	  r1 /= ixl-ixf;
	  break;
	case 'y':
	  ijkf = nyz*(i-1) + nz*(iyf-1) + k-1;
	  ijkl = nyz*(i-1) + nz*(iyl-1) + k-1;
	  r2 = (j-iyf);
	  r2 /= iyl-iyf;
	  r1 = (iyl-j);
	  r1 /= iyl-iyf;
	  break;
	case 'z':
	  ijkf = nyz*(i-1) + nz*(j-1) + izf-1;
	  ijkl = nyz*(i-1) + nz*(j-1) + izl-1;
	  r2 = (k-izf);
	  r2 /= izl-izf;
	  r1 = (izl-k);
	  r1 /= izl-izf;
	  break;
	default:
	  printf ("Error in variable f1 =%c\n",f1); 
	  break;
	}
	p  = x1f + ijk;
	pf = xf + ijkf;
	pl = xf + ijkl;
	*p =  *pf*r1 + *pl*r2;
	p  = y1f + ijk;
	pf = yf + ijkf;
	pl = yf + ijkl;
	*p =  *pf*r1 + *pl*r2;
	p  = z1f + ijk;
	pf = zf + ijkf;
	pl = zf + ijkl;
	*p =  *pf*r1 + *pl*r2;
      }
  
  /* F2 */
  
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	ijk = nyz*(i-1) + nz*(j-1) + k-1;
	switch(f2){
	case 'x':
	  ijkf = nyz*(ixf-1) + nz*(j-1) + k-1;
	  ijkl = nyz*(ixl-1) + nz*(j-1) + k-1;
	  r2 = (i-ixf);
	  r2 /= ixl-ixf;
	  r1 = (ixl-i);
	  r1 /= ixl-ixf;
	  break;
	case 'y':
	  ijkf = nyz*(i-1) + nz*(iyf-1) + k-1;
	  ijkl = nyz*(i-1) + nz*(iyl-1) + k-1;
	  r2 = (j-iyf);
	  r2 /= iyl-iyf;
	  r1 = (iyl-j);
	  r1 /= iyl-iyf;
	  break;
	case 'z':
	  ijkf = nyz*(i-1) + nz*(j-1) + izf-1;
	  ijkl = nyz*(i-1) + nz*(j-1) + izl-1;
	  r2 = (k-izf);
	  r2 /= izl-izf;
	  r1 = (izl-k);
	  r1 /= izl-izf;
	  break;
	default:
	  printf ("Error in variable f2 =%c\n",f2); 
	  break;
	}
	p  = x2f + ijk;
	pf = xf + ijkf;
	pl = xf + ijkl;
	p1f = x1f + ijkf;
	p1l = x1f + ijkl;
	*p =  (*pf- *p1f)*r1 + (*pl - *p1l)*r2;
	p  = y2f + ijk;
	pf = yf + ijkf;
	pl = yf + ijkl;
	p1f = y1f + ijkf;
	p1l = y1f + ijkl;
	*p =  (*pf- *p1f)*r1 + (*pl - *p1l)*r2;
	p  = z2f + ijk;
	pf = zf + ijkf;
	pl = zf + ijkl;
	p1f = z1f + ijkf;
	p1l = z1f + ijkl;
	*p =  (*pf- *p1f)*r1 + (*pl - *p1l)*r2;
      }

  /* F3 */
  
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	ijk = nyz*(i-1) + nz*(j-1) + k-1;
	switch(f3){
	case 'x':
	  ijkf = nyz*(ixf-1) + nz*(j-1) + k-1;
	  ijkl = nyz*(ixl-1) + nz*(j-1) + k-1;
	  r2 = (i-ixf);
	  r2 /= ixl-ixf;
	  r1 = (ixl-i);
	  r1 /= ixl-ixf;
	  break;
	case 'y':
	  ijkf = nyz*(i-1) + nz*(iyf-1) + k-1;
	  ijkl = nyz*(i-1) + nz*(iyl-1) + k-1;
	  r2 = (j-iyf);
	  r2 /= iyl-iyf;
	  r1 = (iyl-j);
	  r1 /= iyl-iyf;
	  break;
	case 'z':
	  ijkf = nyz*(i-1) + nz*(j-1) + izf-1;
	  ijkl = nyz*(i-1) + nz*(j-1) + izl-1;
	  r2 = (k-izf);
	  r2 /= izl-izf;
	  r1 = (izl-k);
	  r1 /= izl-izf;
	  break;
	default:
	  printf ("Error in variable f3 =%c\n",f3); 
	  break;
	}
	p  = x3f + ijk;
	pf = xf + ijkf;
	pl = xf + ijkl;
	p2f = x2f + ijkf;
	p2l = x2f + ijkl;
	p1f = x1f + ijkf;
	p1l = x1f + ijkl;
	*p =  (*pf-*p1f-*p2f)*r1 + (*pl-*p1l-*p2l)*r2;
	p  = y3f + ijk;
	pf = yf + ijkf;
	pl = yf + ijkl;
	p2f = y2f + ijkf;
	p2l = y2f + ijkl;
	p1f = y1f + ijkf;
	p1l = y1f + ijkl;
	*p =  (*pf-*p1f-*p2f)*r1 + (*pl-*p1l-*p2l)*r2;
	p  = z3f + ijk;
	pf = zf + ijkf;
	pl = zf + nyz*(i-1) + nz*(j-1) + izl-1;
	p2f = z2f + ijkf;
	p2l = z2f + ijkl;
	p1f = z1f + ijkf;
	p1l = z1f + ijkl;
	*p =  (*pf-*p1f-*p2f)*r1 + (*pl-*p1l-*p2l)*r2;
      }
  
  /* Transfinite interpolation */
  
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	ijk = nyz*(i-1) + nz*(j-1) + k-1;
	p  = xf  + ijk;
	p1 = x1f + ijk;
	p2 = x2f + ijk;
	p3 = x3f + ijk;
	switch(ndim){
	case 1:
	  *p = *p1;
	  break;
	case 2:
	  *p = *p1 + *p2;
	  break;
	case 3:
	  *p = *p1 + *p2 + *p3;
	  break;
	default:
	  printf ("Error in variable ndim =%i\n",ndim); 
	  break;
	}
	p  = yf  + ijk;
	p1 = y1f + ijk;
	p2 = y2f + ijk;
	p3 = y3f + ijk;
	switch(ndim){
	case 1:
	  *p = *p1;
	  break;
	case 2:
	  *p = *p1 + *p2;
	  break;
	case 3:
	  *p = *p1 + *p2 + *p3;
	  break;
	default:
	  printf ("Error in variable ndim =%i\n",ndim); 
	  break;
	}
	p  = zf  + ijk;
	p1 = z1f + ijk;
	p2 = z2f + ijk;
	p3 = z3f + ijk;
	switch(ndim){
	case 1:
	  *p = *p1;
	  break;
	case 2:
	  *p = *p1 + *p2;
	  break;
	case 3:
	  *p = *p1 + *p2 + *p3;
	  break;
	default:
	  printf ("Error in variable ndim =%i\n",ndim); 
	  break;
	}
      }
  return;
}
  

met()
{
/* Computes all 9 contravariant metric components sqrt(g)*g^ij at cell interfaces*/

#include "grid.h"

  float *g11e, *g12e, *g13e;
  float *g22n, *g12n, *g23n;
  float *g33h, *g13h, *g23h;
  float *ge, *gn, *gh;
  float *x, *y, *z;
  float g_11,  g_22, g_33,  g_12,  g_13,  g_23;
  float xp, xe, xn, xh, xw, xs, xl;
  float yp, ye, yn, yh, yw, ys, yl;
  float zp, ze, zn, zh, zw, zs, zl;
  int i, j, k, ijk;
  int iP, iE, iN, iH, iW, iS, iL;
  int iEN, iES, iEH, iEL;
  int iWN, iWS, iWH;
  int iNL, iNH, iSH;
  int iwof, ieof, isof, inof, ilof, ihof;

  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){	


	/* Addressing */

	
	iwof = -nyz;
	ieof = +nyz;
	isof = -nz;
	inof = +nz;
	ilof = -1;
	ihof = +1;

	iP = nyz*(i-1) + nz*(j-1) + k-1;
	iW = iP + iwof;
	iE = iP + ieof;
	iS = iP + isof;
	iN = iP + inof;
	iL = iP + ilof;
	iH = iP + ihof;

	iES = iP+ieof+isof; 
	iEN = iP+ieof+inof; 
	iWN = iP+iwof+inof; 
	iWH = iP+iwof+ihof; 
	iEL = iP+ieof+ilof;
	iEH = iP+ieof+ihof;
	iNL = iP+inof+ilof; 
	iNH = iP+inof+ihof;
	iSH = iP+isof+ihof;

	ge = gef+iP; 
	gn = gnf+iP; 
	gh = ghf+iP; 
	g11e = g11ef+iP;
	g12e = g12ef+iP;
	g13e = g13ef+iP;
	g22n = g22nf+iP;
	g12n = g12nf+iP;
	g23n = g23nf+iP;
	g33h = g33hf+iP;
	g13h = g13hf+iP;
	g23h = g23hf+iP;

	/* East interface */
	
	if (i < nx) {
	xw = *(xf + iP);
	yw = *(yf + iP);
	zw = *(zf + iP);
	xe = *(xf + iE);
	ye = *(yf + iE);
	ze = *(zf + iE);
      }
	else {
	xw = *(xf + iW);
	yw = *(yf + iW);
	zw = *(zf + iW);
	xe = *(xf + iP);
	ye = *(yf + iP);
	ze = *(zf + iP);
	}

	if (j<ny){
	  xn = .25*(*(xf + iP)+*(xf + iE)+*(xf + iN)+*(xf + iEN));
	  yn = .25*(*(yf + iP)+*(yf + iE)+*(yf + iN)+*(yf + iEN));
	  zn = .25*(*(zf + iP)+*(zf + iE)+*(zf + iN)+*(zf + iEN));
	}
	else {
	  xn = .5*(*(xf + iP)+*(xf + iE));
	  yn = .5*(*(yf + iP)+*(yf + iE));
	  zn = .5*(*(zf + iP)+*(zf + iE));
	}
	if(j>1){
	  xs = .25*(*(xf + iP)+*(xf + iE)+*(xf + iS)+*(xf + iES));
	  ys = .25*(*(yf + iP)+*(yf + iE)+*(yf + iS)+*(yf + iES));
	  zs = .25*(*(zf + iP)+*(zf + iE)+*(zf + iS)+*(zf + iES));
	}
	else{
	  xs = .5*(*(xf + iP)+*(xf + iE));
	  ys = .5*(*(yf + iP)+*(yf + iE));
	  zs = .5*(*(zf + iP)+*(zf + iE));
	}
	
	if(k>1){
	  xl = .25*(*(xf + iP)+*(xf + iE)+*(xf + iL)+*(xf + iEL));
	  yl = .25*(*(yf + iP)+*(yf + iE)+*(yf + iL)+*(yf + iEL));
	  zl = .25*(*(zf + iP)+*(zf + iE)+*(zf + iL)+*(zf + iEL));
	}
	else{
	  xl = .5*(*(xf + iP)+*(xf + iE));
	  yl = .5*(*(yf + iP)+*(yf + iE));
	  zl = .5*(*(zf + iP)+*(zf + iE));
	}
	if (k<nz){
	  xh = .25*(*(xf + iP)+*(xf + iE)+*(xf + iH)+*(xf + iEH));
	  yh = .25*(*(yf + iP)+*(yf + iE)+*(yf + iH)+*(yf + iEH));
	  zh = .25*(*(zf + iP)+*(zf + iE)+*(zf + iH)+*(zf + iEH));
	}
	else{
	  xh = .5*(*(xf + iP)+*(xf + iE));
	  yh = .5*(*(yf + iP)+*(yf + iE));
	  zh = .5*(*(zf + iP)+*(zf + iE));
	}

	g_11 =  (xe-xw)*(xe-xw)+(ye-yw)*(ye-yw)+(ze-zw)*(ze-zw);    
	g_22 =  (xn-xs)*(xn-xs)+(yn-ys)*(yn-ys)+(zn-zs)*(zn-zs);    
	g_33 =  (xh-xl)*(xh-xl)+(yh-yl)*(yh-yl)+(zh-zl)*(zh-zl);    
	g_12 = (xe-xw)*(xn-xs)+(ye-yw)*(yn-ys)+(ze-zw)*(zn-zs);    
	g_13 = (xe-xw)*(xh-xl)+(ye-yw)*(yh-yl)+(ze-zw)*(zh-zl);    
	g_23 = (xn-xs)*(xh-xl)+(yn-ys)*(yh-yl)+(zn-zs)*(zh-zl);
	if (j==1){
	  g_22 *= 4.;
	  g_12 *= 2.;
	  g_23 *= 2.;
	}
	else if (j==ny){ 
	  g_22 *=4.;
	  g_12 *= 2.;
	  g_23 *= 2.;
	}
	if (k==1){
	  g_33 *=4.;
	  g_13 *= 2.;
	  g_23 *= 2.;
	}
	else if (k==nz){
	  g_33 *=4.;
	  g_13 *= 2.;
	  g_23 *= 2.;
	}
	
	*ge = g_11*g_22*g_33+ 2*g_12*g_23*g_13
	  - g_23*g_23*g_11  - g_13*g_13*g_22 - g_12*g_12*g_33;
	*ge += SMALL;
	*ge = sqrt(*ge);   
	
	*g11e = (g_22*g_33-g_23*g_23)/(*ge);
	*g12e = (g_13*g_23-g_12*g_33)/(*ge);
	*g13e = (g_12*g_23-g_13*g_22)/(*ge);
	
	/* North interface */
	
	if (j < ny) {
	  xs = *(xf + iP);
	  ys = *(yf + iP);
	  zs = *(zf + iP);
	  xn = *(xf + iN);
	  yn = *(yf + iN);
	  zn = *(zf + iN);
	}
	else {
	  xs = *(xf + iS);
	  ys = *(yf + iS);
	  zs = *(zf + iS);
	  xn = *(xf + iP);
	  yn = *(yf + iP);
	  zn = *(zf + iP);
	}
	if (i<nx){
	  xe = .25*(*(xf + iP)+*(xf + iN)+*(xf + iE)+*(xf + iEN));
	  ye = .25*(*(yf + iP)+*(yf + iN)+*(yf + iE)+*(yf + iEN));
	  ze = .25*(*(zf + iP)+*(zf + iN)+*(zf + iE)+*(zf + iEN));
	}
	else{
	  xe = .5*(*(xf + iP)+*(xf + iN));
	  ye = .5*(*(yf + iP)+*(yf + iN));
	  ze = .5*(*(zf + iP)+*(zf + iN));
	}
	if (i>1){
	  xw = .25*(*(xf + iP)+*(xf + iN)+*(xf + iW)+*(xf + iWN));
	  yw = .25*(*(yf + iP)+*(yf + iN)+*(yf + iW)+*(yf + iWN));
	  zw = .25*(*(zf + iP)+*(zf + iN)+*(zf + iW)+*(zf + iWN));
	}
	else{
	  xw = .5*(*(xf + iP)+*(xf + iN));
	  yw = .5*(*(yf + iP)+*(yf + iN));
	  zw = .5*(*(zf + iP)+*(zf + iN));
	}
	if (k>1){
	  xl = .25*(*(xf + iP)+*(xf + iN)+*(xf + iL)+*(xf + iNL));
	  yl = .25*(*(yf + iP)+*(yf + iN)+*(yf + iL)+*(yf + iNL));
	  zl = .25*(*(zf + iP)+*(zf + iN)+*(zf + iL)+*(zf + iNL));
	}
	else{
	  xl = .5*(*(xf + iP)+*(xf + iN));
	  yl = .5*(*(yf + iP)+*(yf + iN));
	  zl = .5*(*(zf + iP)+*(zf + iN));
	}
	if (k<nz){
	  xh = .25*(*(xf + iP)+*(xf + iN)+*(xf + iH)+*(xf + iNH));
	  yh = .25*(*(yf + iP)+*(yf + iN)+*(yf + iH)+*(yf + iNH));
	  zh = .25*(*(zf + iP)+*(zf + iN)+*(zf + iH)+*(zf + iNH));
	}
	else{
	  xh = .5*(*(xf + iP)+*(xf + iN));
	  yh = .5*(*(yf + iP)+*(yf + iN));
	  zh = .5*(*(zf + iP)+*(zf + iN));
	}
	
	g_11 =  (xe-xw)*(xe-xw)+(ye-yw)*(ye-yw)+(ze-zw)*(ze-zw);    
	g_22 =  (xn-xs)*(xn-xs)+(yn-ys)*(yn-ys)+(zn-zs)*(zn-zs);    
	g_33 =  (xh-xl)*(xh-xl)+(yh-yl)*(yh-yl)+(zh-zl)*(zh-zl);    
	g_12 = (xe-xw)*(xn-xs)+(ye-yw)*(yn-ys)+(ze-zw)*(zn-zs);    
	g_13 = (xe-xw)*(xh-xl)+(ye-yw)*(yh-yl)+(ze-zw)*(zh-zl);    
	g_23 = (xn-xs)*(xh-xl)+(yn-ys)*(yh-yl)+(zn-zs)*(zh-zl);

	if (i==1){
	  g_11 *= 4.;
	}
	if (i==nx){
	  g_11 *= 4.;
	}
	if (k==1){
	  g_33 *= 4.;
	}	if (k==nz){
	  g_33 *= 4.;
	}
	*gn = g_11*g_22*g_33 + 2*g_12*g_23*g_13
	  - g_23*g_23*g_11  - g_13*g_13*g_22 - g_12*g_12*g_33;
	*gn += SMALL;
	*gn = sqrt(*gn);   
	*g22n = (g_11*g_33-g_13*g_13)/(*gn);
	*g12n = (g_13*g_23-g_12*g_33)/(*gn);
	*g23n = (g_12*g_13-g_11*g_23)/(*gn);
	
	/* High interface */
	
	if (k<nz) {
	  xl = *(xf + iP);
	  yl = *(yf + iP);
	  zl = *(zf + iP);
	  
	  xh = *(xf + iH);
	  yh = *(yf + iH);
	  zh = *(zf + iH);
	}
	else {
	  xl = *(xf + iL);
	  yl = *(yf + iL);
	  zl = *(zf + iL);
	  xh = *(xf + iP);
	  yh = *(yf + iP);
	  zh = *(zf + iP);
	}
	if (i<nx){
	  xe = .25*(*(xf + iP)+*(xf + iH)+*(xf + iE)+*(xf + iEH));
	  ye = .25*(*(yf + iP)+*(yf + iH)+*(yf + iE)+*(yf + iEH));
	  ze = .25*(*(zf + iP)+*(zf + iH)+*(zf + iE)+*(zf + iEH));
	}
	else{
	  xe = .5*(*(xf + iP)+*(xf + iH));
	  ye = .5*(*(yf + iP)+*(yf + iH));
	  ze = .5*(*(zf + iP)+*(zf + iH));
	}
	if (i>1){
	  xw = .25*(*(xf + iP)+*(xf + iH)+*(xf + iW)+*(xf + iWH));
	  yw = .25*(*(yf + iP)+*(yf + iH)+*(yf + iW)+*(yf + iWH));
	  zw = .25*(*(zf + iP)+*(zf + iH)+*(zf + iW)+*(zf + iWH));
	}
	else{
	  xw = .5*(*(xf + iP)+*(xf + iH));
	  yw = .5*(*(yf + iP)+*(yf + iH));
	  zw = .5*(*(zf + iP)+*(zf + iH));
	}
	if (j>1){
	  xs = .25*(*(xf + iP)+*(xf + iH)+*(xf + iS)+*(xf + iSH));
	  ys = .25*(*(yf + iP)+*(yf + iH)+*(yf + iS)+*(yf + iSH));
	  zs = .25*(*(zf + iP)+*(zf + iH)+*(zf + iS)+*(zf + iSH));
	}
	else{
	  xs = .5*(*(xf + iP)+*(xf + iH));
	  ys = .5*(*(yf + iP)+*(yf + iH));
	  zs = .5*(*(zf + iP)+*(zf + iH));
	}
	if (j<ny){
	  xn = .25*(*(xf + iP)+*(xf + iH)+*(xf + iN)+*(xf + iNH));
	  yn = .25*(*(yf + iP)+*(yf + iH)+*(yf + iN)+*(yf + iNH));
	  zn = .25*(*(zf + iP)+*(zf + iH)+*(zf + iN)+*(zf + iNH));
	}
	else {
	  xn = .5*(*(xf + iP)+*(xf + iH));
	  yn = .5*(*(yf + iP)+*(yf + iH));
	  zn = .5*(*(zf + iP)+*(zf + iH));
	}
	
	g_11 = (xe-xw)*(xe-xw)+(ye-yw)*(ye-yw)+(ze-zw)*(ze-zw);    
	g_22 = (xn-xs)*(xn-xs)+(yn-ys)*(yn-ys)+(zn-zs)*(zn-zs);    
	g_33 = (xh-xl)*(xh-xl)+(yh-yl)*(yh-yl)+(zh-zl)*(zh-zl);    
	g_12 = (xe-xw)*(xn-xs)+(ye-yw)*(yn-ys)+(ze-zw)*(zn-zs);    
	g_13 = (xe-xw)*(xh-xl)+(ye-yw)*(yh-yl)+(ze-zw)*(zh-zl);    
	g_23 = (xn-xs)*(xh-xl)+(yn-ys)*(yh-yl)+(zn-zs)*(zh-zl);

	if (i==1){ 
	  g_11 *= 4.;
	}
	if (i==nx){
	  g_11 *= 4.;
	}
	if (j==1){ 
	  g_22 *= 4.;
	}
	if (j==ny){
	  g_22 *= 4.;
	}
	*gh = g_11*g_22*g_33 + 2*g_12*g_23*g_13
	  - g_23*g_23*g_11  - g_13*g_13*g_22 - g_12*g_12*g_33;
	
	*gh += SMALL;
	*gh = sqrt(*gh);  
	*g33h = (g_11*g_22-g_12*g_12)/(*gh);
	*g13h = (g_12*g_23-g_13*g_22)/(*gh);
	*g23h = (g_12*g_13-g_11*g_23)/(*gh);
      }
  return;
}

  
    coval(co,val)

/* Sets constant coefficients and values over the current block */ 
     float co, val;
     
{
#include "grid.h"
  float *c, *cv;
  int i, j, k, iP;
    for(k = izf; k <= izl; k++)
      for(j = iyf; j <= iyl; j++)
	for(i = ixf; i <= ixl; i++){
	  iP = nyz*(i-1) + nz*(j-1) + k-1;
	  c = cf + iP;
	  cv = cvf + iP;
	  *c += co;
	  *cv += co*val;
	} 
  return;
}

covlp(co,vf)
     
     /* Sets coefficients and variable values over the current block */ 
     float co, *vf;
     
{
#include "grid.h"
  float *c, *cv;
  float *v;
  int i, j, k, iP;
  for(k = izf; k <= izl; k++)
    for(j = iyf; j <= iyl; j++)
      for(i = ixf; i <= ixl; i++){
	iP = nyz*(i-1) + nz*(j-1) + k-1;
	c = cf + iP;
	v = vf + iP; 
	cv = cvf + iP;
	*c = co;
	*cv = co**v;
      } 
  return;
}

setval(vf,val)
     
     /* Sets a single field value over the current block */ 
     float val, *vf;
     
{
#include "grid.h"
  float *v;
  int i, j, k, iP;
  for(k = izf; k <= izl; k++)
    for(j = iyf; j <= iyl; j++)
      for(i = ixf; i <= ixl; i++){
	iP = nyz*(i-1) + nz*(j-1) + k-1;
	v = vf + iP; 
	*v = val;
      } 
  return;
}


setp(pf,qf,r)
     
     /* Sets p = (1-r)*p + r*q*/
     float *pf, *qf, r;
     
{
#include "grid.h"
  float *p, *q;
  int i, j, k, iP;
  for(k = izf; k <= izl; k++)
    for(j = iyf; j <= iyl; j++)
      for(i = ixf; i <= ixl; i++){
	iP = nyz*(i-1) + nz*(j-1) + k-1;
	p = pf + iP; 
	q = qf + iP; 
	*p = (1-r)**p + r**q;
      } 
  return;
}

