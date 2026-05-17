#include "stdio.h"
#include "stdlib.h"
#include "math.h"
#define AMAX 5000000

bc(int ivar,float *pf,short xmif,short ymif,short zmif, 
short xmaf,short ymaf,short zmaf)

/* Sets Neumann (default) and Dirchlet boundary conditions at 6 boundary faces */

{
#include "grid.h"

  patch(1,1,1,nx,ny,nz);
  setval(cf,SMALL);  
  setval(cvf,SMALL);

    /* Neumann boundary conditions */
    
    switch(ivar){    
    case 0:
      patch(1,1,1,1,ny,nz);/* W face */
      covlp(BIG,pf);
      patch(nx,1,1,nx,ny,nz);/* E face */
      covlp(BIG,pf);
      break;
    case 1:
      patch(1,1,1,nx,1,nz);/* S face */
      covlp(BIG,pf);
      patch(1,ny,1,nx,ny,nz);/* N face */
      covlp(BIG,pf);
      break;
    case 2:
      patch(1,1,1,nx,ny,1);/* L face */
      covlp(BIG,pf);
      patch(1,1,nz,nx,ny,nz);/* H face */
      covlp(BIG,pf);
      break;
    }

    
    /* Dirichlet boundary conditions */

    if (xmif){
    patch(nx,1,1,nx,ny,nz);/* E face */
    covlp(BIG,pf);}
    if (xmaf){
    patch(1,1,1,1,ny,nz);/* W face */
    covlp(BIG,pf);}
    if (ymif){
    patch(1,1,1,nx,1,nz);/* S face */
    covlp(BIG,pf);}
    if (ymaf){
    patch(1,ny,1,nx,ny,nz);/* N face */
    covlp(BIG,pf);}
    if (zmif){
    patch(1,1,1,nx,ny,1);/* L face */
    covlp(BIG,pf);}
    if (zmaf){
    patch(1,1,nz,nx,ny,nz);/* H face */
    covlp(BIG,pf);}

    patch(1,1,1,nx,ny,nz);/* Reset */

  return;
}

bcex(int iarg,char lopt)

  /* Sets boundary values for library examples */  
  
{

#include "grid.h"

  float b=1.;
  float r=.5,term,ang,m;
  float ri=0.5, ro = 2.;
  float s1, s2, s=1.5;
  float *xc1, *xc2, xx;/* temporary */
  int i, j, k;
  switch(iarg){
    
  case 0:
    
    /* Boundary conditions for ex 0*/
    
    patch(2,2,1,nx-1,ny-1,nz);
    gridcor(xf,alpha);
    patch(1,2,1,nx,ny-1,nz);
    gridcor(yf,alpha);
    break;               
    
  case 1:
    
    /* O-grid boundary conditions */

  switch(lopt){
  
  case 'b':

    patch(1,ny,1,(nx-1)/2,ny,nz);
    gridcor(yf,alpha);
    patch((nx-1)/2+2,ny,1,nx-1,ny,nz);
    gridcor(xf,alpha);
    patch(2,2,1,nx-1,ny-1,nz);
    gridcor(xf,alpha);
    gridcor(yf,alpha);
    patch(1,2,1,1,ny-1,nz);
    gridcor(xf,alpha);
    patch(nx,2,1,nx,ny-1,nz);
    gridcor(yf,alpha);
    break;

  case 'h':

    /* Trout */

    patch(2,2,1,nx-1,ny-1,nz);
    gridcor(xf,alpha);
    gridcor(yf,alpha);

    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){
	xc1 = xf + nz*(j-1) + k-1;
	xc2 = xf + nyz*(nx-1) + nz*(j-1) + k-1;
	xx = (*xc1 + *xc2)/2.;
	*xc1 = xx;
	*xc2 = xx;
      }  

/*    patch(1,ny,1,nx,ny,nz);
    cint(ro,alpha);
    break;

    patch(2,ny,1,4,ny,nz);
    gridcor(yf,alpha);
    patch(6,ny,1,23,ny,nz);
    gridcor(xf,alpha);
    patch(25,ny,1,33,ny,nz);
    gridcor(yf,alpha);
    patch(35,ny,1,52,ny,nz);
    gridcor(xf,alpha);
    patch(54,ny,1,56,ny,nz);
    gridcor(yf,alpha);
*/
    patch(1,2,1,1,ny-1,nz);
    gridcor(xf,alpha);
    patch(nx,2,1,nx,ny-1,nz);
    gridcor(xf,alpha);

    break;


    default:

    patch(1,1,1,nx,ny,nz);
    gridcor(xf,alpha);
    patch(1,2,1,nx,ny-1,nz);
    gridcor(yf,alpha);
    
    patch(1,ny,1,nx,ny,nz);
    cint(ro,alpha);
    break;

    /*    patch(1,1,1,nx,1,nz);
	  nint();  Sliding along NACA airfoil*/
    /* gridcor(yf,alpha);
       cint(.5,alpha);*/

}    
    
    break;
    
  case 2:
    
    /* H-grid boundary conditions for ex 2 */
    
    patch(2,2,1,nx-1,ny,nz);
    gridcor(xf,alpha);
    patch(1,2,1,nx,ny-1,nz);
    gridcor(yf,alpha);
    break;

    case 3:
    
    patch(2,1,1,nx-1,ny-1,nz);
    gridcor(xf,alpha);
/*    patch(2,1,1,29,1,nz);
    gridcor(xf,alpha);
    patch(44,1,1,71,1,nz);
    gridcor(xf,alpha);*/
    patch(1,2,1,nx,ny-1,nz);
    gridcor(yf,alpha);
    patch(31,1,1,43,1,nz);
    cint(3.5,alpha);
    break;
        
  case 4:
    
    patch(2,2,1,nx-1,ny-1,nz);
    gridcor(xf,alpha);
    patch(1,2,1,nx,ny-1,nz);
    gridcor(yf,alpha);
    
    break;
    
  case 7:
    
    /*    Boundary conditions for example 7 S-bend */
    
    patch(2,2,1,(nx-1)/2,ny-1,nz);
    gridcor(xf,alpha);
    gridcor(yf,alpha);
    
    patch((nx-1)/2+2,2,1,nx-1,ny-1,nz);
    gridcor(xf,alpha);
    gridcor(yf,alpha);
    
    patch(2,ny,1,(nx-1)/2,ny,nz);
    gridcor(xf,alpha);
    patch((nx-1)/2+2,1,1,nx-1,1,nz);
    gridcor(xf,alpha);
    
    patch(1,2,1,1,ny-1,nz);
    gridcor(yf,alpha);
    patch(nx,2,1,nx,ny-1,nz);
    gridcor(yf,alpha);
    
    patch((nx-1)/2+1,2,1,(nx-1)/2+1,ny-1,nz);
    gridcor(xf,alpha);
    gridcor(yf,alpha);
    dint();
    
    bx = 0.;
    by = 0.;
    break;    

  case 8:
    
    patch(2,1,1,nx,ny-1,nz);
    gridcor(xf,alpha);
    patch(1,2,1,nx,ny,nz);
    gridcor(yf,alpha);
    
    break;

  }    
  
  patch(1,1,1,nx,ny,nz);
  
  return;
}

boundpt(float *pf, int refval)
     
     /* Sets reference boundary points */
     
{
  
#include "grid.h"

  float *pP, *pE, *pN, *pH, *pW, *pS, *pL;
  float *xil, *etal, *zetal;
  float *xiP, *etaP, *zetaP;
  float *pnew;
  float term, lambda;
  int i, j, k;
  int iP;

  /*	rxi = *(xif + nyz*(i-1) + k-1); xi values at y = 1 (refval = 1)*/
  /*	reta = *(etaf + nz*(j-1) + k-1); eta values at x = 1 (refval = 1) */
  /*	rzeta = *(zetaf + nyz*(i-1) + nz*(j-1));*/
  /*	rxi = i;/* xi values are iso-values (refval = 0)*/
  /*	reta = j;/* eta values are iso-values (refval = 0)*/
	
  pP = pf;

  if (pf==xiref)
    for(i = ixf; i <= ixl; i++){
      xil  = xif +  nyz*(nx-1);
      if (refval){
      	xiP  = xif + nyz*(i-1) + nz*(refval-1);/* xi ref values are at eta = c */
	*pP = *xiP;
/*	printf ("%i %f\n",i,*pP); */
	pP++;
      } 
      else{
	term = (i-1.);
	term /= (rnx-1.);
	term = exn(term,bx);
	*pP = (1.-term)**xif + term**xil;
/*	printf ("%i %f\n",i,*pP); */
	pP++;
      }
    }
  
  else if (pf==etaref)
    for(j = iyf; j <= iyl; j++){
      etal  = etaf + nz*(ny-1);
      if (refval){
      	etaP  = etaf + nyz*(refval-1) + nz*(j-1);/* eta ref values are at xi = c */
	*pP  = *etaP;
/*	printf ("%i %f\n",j,*pP); */
	pP;
      }
      else{
	term = (j-1.);
	term /= (rny-1.);
	term = exn(term,by);
	*pP = (1.-term)**etaf + term**etal;
/*	printf ("%i %f\n",j,*pP); */
	pP++;
      }
    }
  
  else if (pf==zetaref)
    for(k = izf; k <= izl; k++){	
      zetaP  = zetaf + k-1;
      pP  = pf + k-1;
      *pP = *zetaP;
    }
  return;
}
  




