/* Examples:

   0. Cube
   1. O-grids
      Quarter O-grids: 
      (a) Cylinder
      (b) Square in square domain
      Half O-grids:
      (c) Cylinder   in circular domain
      (d) Flat-plate in circular domain
      (e) NACA 012  in circular domain
      (f) NRC ball in 2D
      Full O-grids:
      (g) NACA 012 
      (h) Trout
   2. H-grids
      (a) Quarter H-grid (x-y plane)
      (b) 2D VW bug 
   3. C-grids
          Concorde
   4. Staggered H-grid
   5. Shear grid
   6. NRC ball
   7. S bend
   8. Thomas and Middlecoff 2D Nozzle

      NACA 012  in circular domain
   */

#include "stdio.h"
#include "stdlib.h"
#include "math.h"
#define AMAX 5000000
#define naca0(x,t) 5.*(t)*(.2969*sqrt(x)-.126*(x)-.3516*(x)*(x)+.2843*(x)*(x)*(x)\
-.1015*(x)*(x)*(x)*(x))/xincpt
#define tmax .12
#define xincpt 1.008930411365

inigrid(iarg, lopt)
     int iarg;
{
#include "grid.h"  
  float *p, zz;
  float  *xc, *yc, *zc;
  float b=1.;
  float r=.5,term,ang,m;
  float ri=0.5, ro = 2.;
  float s1, s2, s=1.5;
  float fac= 2.;
  float xx, xxx;
  char str[10]="vw2d";
  int i, j, k, ipt;
  int nxblk, nyblk;
  
  switch(iarg){
    
  case 0:
    
    /* Commands to a generate Cartesian grid */
    
    patch(1,1,1,nx,ny,nz);
    cart(0.,0.,0.,1.,1.,1.,bx,by,bz);
    break;
      
  case 1:
    
    /* Commands to a quarter O-grid */
    
    /* Circular O-grid */

  switch(lopt){

  case 'a':    
    
    patch(1,1,1,nx,ny,nz);
    polar(0.,90.,ri,ro,b,0.*(nx-1),0.*(ny-1),0.*(nz-1));
    break;

  case 'b':    
    
    /*Square O-grid*/
    
    patch(1,1,1,nx,ny,nz);
    polar(0.,90.,.5,1.,b,0.*(nx-1),0.*(ny-1),0.*(nz-1));
    i = (nx-1)/2+1;
    ldir = 'x';
    
    i = (nx-1)/2+1;
    
    for (k=1; k<=nz; k++){
      zz = b*(k-1.);
      zz /= (nz-1.);
      patch(1,1,k,i,1,k);
      line(.5,0.,zz,.5,.5,zz,-bx*(nx-1.));
      patch(i,1,k,nx,1,k);
      line(.5,.5,zz,0.,.5,zz,bx*(nx-1.));
    }
    
    ldir = 'x';
    i = (nx-1)/2+1;
    for (k=1; k<=nz; k++){
      zz = b*(k-1.);
      zz /= (nz-1.);
      patch(1,ny,k,i,ny,k);
      line(1.,0.,zz,1.,1.,zz,-bx*(nx-1));
      patch(i,ny,k,nx,ny,k);
      line(1.,1.,zz,0.,1.,zz,bx*(nx-1));
      patch(1,1,k,nx,ny,k);
      tfi('x','y','z',2);
    }

    break;

  case 'c':
    
    /* Circular */    

    b=1.;  
    patch(1,1,1,nx,ny,nz);
    polar(0.,180.,ri,ro,b,(nx-1)*0.,(ny-1)*0.,(nz-1)*0.);
    
    patch(1,1,1,nx,ny,1);
    tfi('x','y','z',2);
    patch(1,1,nz,nx,ny,nz);
    tfi('x','y','z',2);
    break;

  case 'd':    
    
    /* Flat plate*/    

    patch(1,1,1,nx,ny,nz);
    polar(0.,180.,ri,ro,b,(nx-1)*0.,(ny-1)*0.,(nz-1)*0.);
    ldir = 'x';
    for (k=1; k<=nz; k++){
      zz = b*(k-1.);
      zz /= (nz-1.);
      patch(1,1,k,nx,1,k);
      line2(0.);
    }
    patch(1,1,1,nx,ny,1);
    tfi('x','y','z',2);
    patch(1,1,nz,nx,ny,nz);
    tfi('x','y','z',2);
    break;
    
  case 'e':
    
    /* Commands to a half O-grid based on NACA012 airfoil */
    
    patch(1,1,1,nx,ny,nz);
    polar(0.,180.,ri,ro,b,(nx-1)*bx,(ny-1)*by,(nz-1)*0.);
    
    /* tmax is the chord thickness */
    for(k = izf;k<= izl;k++){
      for(i = ixf;i<= ixl;i++){
	xc = xf + nyz*(i-1) + k-1;
	yc = yf + nyz*(i-1)  + k-1;
	term = (ixl-i);
	term /= (ixl-ixf);
	term = exn(term,bx);
	*xc = .5*xincpt*(1.-cos(PI*term));
	*yc = naca0(*xc,tmax);
	*xc -= .5;
	/*    printf ("%i %f %f\n",i,*xc,*yc); */
      }  
    }  

    patch(1,1,1,nx,ny,1);
    tfi('x','y','z',2);
    patch(1,1,2,nx,ny,2);
    tfi('x','y','z',2);
    break;

  case 'f':    

    /* NRC ball in 2D*/    

    patch(1,1,1,nx,ny,nz);
    polar(0.,180.,ri,ro,b,(nx-1)*0.,(ny-1)*0.,(nz-1)*0.);

    patch(1,1,1,(nx-1)/2+1,1,nz);
    polar(-90.,90.,ri,ri,b,(rnx-1.)*bx,(ny-1)*0.,(nz-1)*0.);
    patch((nx-1)/2+1,1,1,nx,1,nz);
    polar(90.,270.,ri,ri,b,-(rnx-1.)*bx,(ny-1)*0.,(nz-1)*0.);
    patch(1,1,1,nx,1,nz);
    rmove(0.,ri,0.);

    ldir = 'y';
    for (k=1; k<=nz; k++){
      patch(1,1,k,1,ny,k);
      line2(0.);
      patch(nx,1,k,nx,ny,k);
      line2(0.);
      patch(1,1,k,nx,ny,k);
      tfi('x','y','z',2);
    }
    break;

  case 'g':    

    /* Commands to a full O-grid based on NACA012 airfoil */
    
    patch((nx-1)/2+1,1,1,nx,ny,nz);
    polar(180.,360.,.5*xincpt,ro,b,-(nx-1)*bx,-(ny-1)*by,(nz-1)*0.);
    patch(1,1,1,(nx-1)/2+1,ny,nz);
    polar(0.,180.,.5*xincpt,ro,b,(nx-1)*bx,(ny-1)*by,(nz-1)*0.);
    for(k = izf;k<= izl;k++)
      for(i = ixf+1;i<= ixl;i++){
	xc = xf + nyz*(i-1) + k-1;
	yc = yf + nyz*(i-1)  + k-1;
	term = (ixl-i);
	term /= (ixl-ixf);
	term = exn(term,bx);
	*xc = .5*xincpt*(1.-cos(PI*term));
	*yc = naca0(*xc,tmax);
	*xc -= .5;
	*(xf + nyz*(nx-i) + k-1)= *xc;
	*(yf + nyz*(nx-i)  + k-1)= -*yc;
      }  
    
    patch(1,1,1,1,ny,1);
    ldir = 'y';
    line2(by*(ny-1));
    patch(1,1,2,1,ny,2);
    ldir = 'y';
    line2(by*(ny-1));
    patch((nx-1)/2+1,1,1,(nx-1)/2+1,ny,1);
    ldir = 'y';
    line2(by*(ny-1));
    patch((nx-1)/2+1,1,2,(nx-1)/2+1,ny,2);
    ldir = 'y';
    line2(by*(ny-1));
    patch(nx+1,1,1,nx+1,ny,1);
    ldir = 'y';
    line2(by*(ny-1));
    patch(nx+1,1,2,nx+1,ny,2);
    ldir = 'y';
    line2(by*(ny-1));
    break;

  case 'h':
    /* Trout */
    read_grid("trout.fmt",'N');
    patch(1,1,1,nx,ny,nz);
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	zc = zf + nyz*(i-1) + nz*(j-1) + k-1;
	*zc = k-1;
	*zc *= .1;
      }  
    
    break;

}
    
  case 2:
    
    /* Commands to a generate a quarter H-grid x-y plane */
    
  switch(lopt){

  case 'a':    
    
    patch(1,1,1,nx,ny,nz);
    polar(0.,90.,ri,ro,b,0.*(nx-1),0.*(ny-1),0.*(nz-1));

    ipt = 3*(nx-1)/4+1;
    patch(1,1,1,nx,ny,nz);
    cart(0.,0.,0.,1.,1.,10.0,(nx-1)*0.,(ny-1)*0.,(nz-1)*0.);
    patch(1,1,1,ipt,ny,nz);
    cart(0.,r,0.,r,1.,10.0,(nx-1)*0.,(ny-1)*0.,(nz-1)*0.);
    patch(ipt,1,1,nx,ny,nz);
    cart(r,0.,0.,1.,1.,10.0,(nx-1)*0.,(ny-1)*0.,(nz-1)*0.);
    patch(1,1,1,ipt,ny,nz);
    for(k = 1; k <= nz; k++)
      for(i = ixf; i <= ipt; i++){
	term = (i-ixf);
	term /= ((ixl-ixf));
	if (bx*bx > SMALL)
	  ang = (1 -exp(bx*term))/(1.-exp(bx));
	else
	  ang = term;
	ang *= PI/2.;
	p = xf + nyz*(i-1) + nz*(iyf-1) + (k-1);
	*p = r*sin(ang);
	p = yf + nyz*(i-1) + nz*(iyf-1) + (k-1);
	*p = r*cos(ang);
      }
    for(k = 1; k <= nz; k++){
      patch(1,1,k,nx,ny,k);
      tfi('x','y','z',2);
    }
    break;

  case 'b':
    /* 2D VW bug */
    read_grid("vw2d.fmt",'N');
    break;
}
    break;    

  case 3:
    
    /* C grids */
    
    /* Concorde */

    read_grid("concorde.fmt",'N');
    patch(1,1,1,nx,ny,nz);
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	zc = zf + nyz*(i-1) + nz*(j-1) + k-1;
	*zc = k-1;
	*zc *= 10.;
      }  
    break;

  case 4:
    
    /* Staggered block H-grid x-y plane */
    
    s1 = s*sqrt(2.);
    s2 = s/sqrt(2.);
    /*  s1 = s;
	s2 = s1*sqrt(3.)/2.; */
    ipt = 12*(nx-1)/16+1;
    patch(1,1,1,nx,ny,nz);
    cart(0.,0.,0.,s2,s1/2.,1.,0.,0.,0.);
    
    
    patch(1,1,1,ipt/2,ny,nz);
    for(i = ixf; i <= ixl; i++){
      term = (i-ixf);
      term /= ((ixl-ixf));
      if (bx*bx > SMALL)
	ang = (1 -exp(-fac*bx*term))/(1.-exp(-fac*bx));
      else
	ang = term;
      ang *= PI/4.;
      
      p = xf + nyz*(i-1) + nz*(iyf-1);
      *p = r*sin(ang);
      p = xf + nyz*(i-1) + nz*(iyf-1)+1;
      *p = r*sin(ang);
      p = yf + nyz*(i-1) + nz*(iyf-1);
      *p = r*cos(ang);
      p = yf + nyz*(i-1) + nz*(iyf-1)+1;
      *p = r*cos(ang);
      
      p = xf + nyz*(nx-i) + nz*(iyl-1);
      *p = s2 - r*sin(ang);
      p = xf + nyz*(nx-i) + nz*(iyl-1)+1;
      *p = s2- r*sin(ang);
      p = yf + nyz*(nx-i) + nz*(iyl-1);
      *p = s1/2. - r*cos(ang);
      p = yf + nyz*(nx-i) + nz*(iyl-1)+1;
      *p = s1/2. - r*cos(ang);
    }
    
    patch(ipt/2,1,1,ipt,ny,nz);
    for(i = ixf; i <= ixl; i++){
      term = (i-ixf);
      term /= ((ixl-ixf));
      if (bx*bx > SMALL)
	ang = (1 -exp(fac*bx*term))/(1.-exp(fac*bx));
      else
	ang = term;
      ang *= PI/4.;
      ang += PI/4.;
      
      p = xf + nyz*(i-1) + nz*(iyf-1);
      *p = r*sin(ang);
      p = xf + nyz*(i-1) + nz*(iyf-1)+1;
      *p = r*sin(ang);
      p = yf + nyz*(i-1) + nz*(iyf-1);
      *p = r*cos(ang);
      p = yf + nyz*(i-1) + nz*(iyf-1)+1;
      *p = r*cos(ang);
      
      p = xf + nyz*(nx-i) + nz*(iyl-1);
      *p = s2 - r*sin(ang);
      p = xf + nyz*(nx-i) + nz*(iyl-1)+1;
      *p = s2- r*sin(ang);
      p = yf + nyz*(nx-i) + nz*(iyl-1);
      *p = s1/2. - r*cos(ang);
      p = yf + nyz*(nx-i) + nz*(iyl-1)+1;
      *p = s1/2. - r*cos(ang);
    }
    
    ldir = 'y';
    patch(1,1,1,1,ny,1);
    line(0.,r,0.,0.,s1/2.,0.,0.);
    patch(1,1,2,1,ny,2);
    line(0.,r,1.,0.,s1/2.,1.,0.);
    patch(nx,1,1,nx,ny,1);
    line(s2,0.,0.,s2,(s1/2.-r),0.,0.);
    patch(nx,1,2,nx,ny,2);
    line(s2,0.,1.,s2,(s1/2.-r),1.,0.);
    
    
    ldir = 'x';
    patch(ipt,1,1,nx,1,1);
    line(r,0.,0.,s2,0.,0.,0.);
    patch(ipt,1,2,nx,1,2);
    line(r,0.,1.,s2,0.,1.,0.);
    patch(1,ny,1,nx-ipt+1,ny,1);
    line(0.,s1/2.,0.,s2-r,s1/2.,0.,0.);
    patch(1,ny,2,nx-ipt+1,ny,2);
    line(0.,s1/2.,1.,s2-r,s1/2.,1.,0.);
    
    patch(1,1,1,nx,ny,1);
    tfi('x','y','z',2);
    patch(1,1,2,nx,ny,2);
    tfi('x','y','z',2);
    break;
    
  case 5:
    
    /* Commands to a shear-type grid for demonstation purposes */
    
    patch(1,1,1,nx,ny,nz);
    cart(0.,0.,0.,1.,1.,1.,0.,0.,0.);
    point(1,ny,1,0.5,1.,0.);
    point(nx,ny,1,1.5,1.,0.);
    point(1,ny,nz,0.5,1.,1.);
    point(nx,ny,nz,1.5,1.,1.);
    /*  point(1,ny,1,0.5,1.,0.5);
	point(nx,ny,1,1.5,1.,0.5);
	point(1,ny,nz,0.5,1.,1.5);
	point(nx,ny,nz,1.5,1.,1.5);*/
    patch(1,1,1,nx,ny,nz);
    block8();
    break;
    
  case 6:
    
    /*  NRC sphere in 3D */
    
    m = -2.;
    patch(1,1,1,(nx-1)/2+1,ny,nz);
    sphere(0.,90.,0.,180.,ri,ro,0.,0.,m);
    patch(1,2,1,(nx-1)/2+1,ny,nz);
    sphere(0.,90.,0.,90.,2.*ri,ro,0.,0.,m);
    
    patch((nx-1)/2+1,1,1,nx,ny,nz);
    sphere(90.,180.,0.,180.,ri,ro,0.,0.,m);
    patch((nx-1)/2+1,2,1,nx,ny,nz);
    sphere(90.,180.,0.,90.,2*ri,ro,0.,0.,m);
    m = -m;
    
    patch(1,1,1,nx,1,nz);
    rmove(0.,0.,ri);
    ldir='y';
    patch(1,1,1,1,ny,1);
    line2(2*m);
    patch(1,1,nz,1,ny,nz);
    line2(m);
    patch(nx,1,1,nx,ny,1);
    line2(2*m);
    patch(nx,1,nz,nx,ny,nz);
    line2(m);
    patch(1,1,1,1,ny,nz);
    tfi('z','y','x',2);
    patch(nx,1,1,nx,ny,nz);
    tfi('z','y','x',2);
    patch(1,1,1,nx,ny,1);
    tfi('x','y','z',2);
    patch(1,1,nz,nx,ny,nz);
    tfi('x','y','z',2);
    patch(1,1,1,nx,ny,nz);
    tfi('x','y','z',3);
    break;
    
  case 7:
    
    /* Commands to generate a S-bend */
    
    b=1.;
    patch(1,1,1,nx,ny,nz);
    polar(0.,90.,.5,1.,b,0.*(nx-1),0.*(ny-1),0.*(nz-1));
    
    for (k=1; k<=nz; k++){
      zz = b*(k-1.);
      zz /= (nz-1.);
      xx = (nx-1)/3;
      ldir = 'x';
      patch(1,1,k,xx+1,1,k);
      line(0.,1.,zz,1.,1.,zz,bx);
      patch(xx+1,1,k,(nx-1)/2+1,1,k);
      line(1.,1.,zz,1.,0.,zz,-1.*by);
      patch((nx-1)/2+1,1,k,nx-xx,1,k);
      line(1.,0.,zz,2.,0.,zz,0.);
      patch(nx-xx,1,k,nx,1,k);
      line(2.,0.,zz,3.,0.,zz,0.);
      
      patch(1,ny,k,xx+1,ny,k);
      line(0.,2.,zz,1.,2.,zz,0.);
      patch(xx+1,ny,k,(nx-1)/2+1,ny,k);
      line(1.,2.,zz,2.,2.,zz,0.);
      patch((nx-1)/2+1,ny,k,nx-xx,ny,k);
      line(2.,2.,zz,2.,1.,zz,by);
      patch(nx-xx,ny,k,nx,ny,k);
      line(2.,1.,zz,3.,1.,zz,-1.*bx);
      
      ldir = 'y';    
      patch(1,1,k,1,ny,k);
      line(0.,1.,zz,0.,2.,zz,0.);
      patch(nx,1,k,nx,ny,k);
      line(3.,0.,zz,3.,1.,zz,0.);
      patch(1,1,k,nx,ny,k);
      tfi('x','y','z',2);
    }
    break;

  case 8:
    
    /* Thomas and Middlecoff 2D nozzle (AIAA J. V18., No.6, pp.652-656 */
    
    patch(1,1,1,nx,ny,nz);
    cart(0.,0.,0.,1.,1.,1.,bx,by,bz);
    point(nx,ny,1,1.4,0.,0.);
    point(nx,ny,2,1.4,0.,1.);
    ldir = 'y';    
    patch(nx,1,1,nx,ny,1);
    line2(by);
    patch(nx,1,2,nx,ny,2);
    line2(by);

    /* Draw ellipse */

      for(k = 1; k <= 2; k++)
      for(i = 1; i <= nx; i++){
	term = (i-1);
	term/= (nx-1+SMALL);
	ri = exn(term,bx);/* Concentrating */
	ang = PI*(1.-ri)/2.;
	p = xf + nyz*(i-1) + nz*(ny-1) + k-1;
	*p = cos(ang);
	m = 2./5.;
	if (*p > SMALL) *p = pow(*p,m);
	*p *= 1.4;
	p = yf + nyz*(i-1) + nz*(ny-1) + k-1;
	*p = sin(ang);
	if (*p > SMALL) *p = pow(*p,m);
      }

    patch(1,1,1,nx,ny,1);
    tfi('x','y','z',2);
    patch(1,1,2,nx,ny,2);
    tfi('x','y','z',2);

    break;
      
    /* End Switch */
  }
  patch(1,nx,1,ny,1,nz);
  return;
}

readgrid(iarg)
     int iarg;
{
#include "grid.h"
/*  read_grid('P');*/
  patch(1,1,1,1,ny,nz);
   tfi('y','z','x',2);
  patch(nx,1,1,nx,ny,nz);
   tfi('y','z','x',2);
/*  patch(1,1,1,nx,1,nz);
   tfi('x','z','y',2);*/
  patch(1,ny,1,nx,ny,nz);
   tfi('x','z','y',2);
  patch(1,1,1,nx,ny,1);
   tfi('x','y','z',2);
  patch(1,1,nz,nx,ny,nz);
   tfi('x','y','z',2);
  patch(1,1,1,nx,ny,nz);
   tfi('x','y','z',3);
return;
}


