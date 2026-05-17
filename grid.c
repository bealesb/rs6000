#include "stdio.h"
#include "stdlib.h"
#include "math.h"
#define AMAX 20000000

float *xf, *yf, *zf, *stck, *top;
float *xif, *etaf, *zetaf;
float *xiref, *etaref, *zetaref;
float *aWf, *aEf, *aSf, *aNf, *aLf, *aHf;
float *sxf, *syf, *szf;
float *cf, *cvf;
float *g11ef, *g12ef, *g13ef;
float *g22nf, *g12nf, *g23nf;
float *g33hf, *g13hf, *g23hf;
float *gef, *gnf, *ghf;
float *u1f, *v1f, *w1f;
float *adim;
float rnx, rny, rnz;
float alpha, aF;
float P = 0.0, Q= 0.0, R=0.0;
float bx=.001, by = .001 , bz = .001;
int nx=2, ny=2, nz=2, nyz, nxyz;
int ixf, iyf, izf, ixl, iyl, izl;
int liter=1, lsweep=1;
int ilib=3, iopt=1;
int xcycle=0, ycycle=0, zcycle=0;
char lopt='e';
char ldir, sdir;

main(int argc, char *argv[])
{
#include "grid.h"
  static float a[AMAX];
  float *p;
  int i, j, k;

  ixf = 1;
  iyf = 1;
  izf = 1;
  ixl = nx;
  iyl = ny;
  izl = nz;
  read_script();
  block_mem(a);
  logo();
  if (*(++argv[1])== 'r'){
    /* Restart old run */
    printf (" Restarting\n"); 
    read_grid("grid.fmt",'N');
    }
  else
  inigrid(ilib,lopt);
//  open_graphics();SBB Disabled
//  draw_grid(1);
  patch(1,1,1,nx,ny,nz);
  solver();
  /*  tty(); */
  
//  close_graphics();
  end_run();
  write_grid("grid.fmt",'N');
  write_grid("xyz",'P');

/*  write_script(); */
  write_source(xif,etaf,zetaf,u1f,v1f);
  /*  write_source(g11ef,g22nf,g33hf,g12ef,g13ef);*/
  /*  write_source(aEf,aWf,aNf,aSf,aHf);*/
  return 0;
}

solver()
{
  /* Linear equation solver */

#include "grid.h"

  float *pf;
  float *pP, *pW, *pE, *pS, *pN, *pL, *pH;
  float *x, *y, *z;
  float *p;
  float *c, *cv;
  float *aW, *aE, *aS, *aN, *aL, *aH;
  float *sx, *sy, *sz;
  float rx;
  float term;
  float res[5], r, resref=1.e-12;
  float  pnew, snew;
  float pe_sn, pe_lh, pn_we, pn_lh, ph_we, ph_sn;
  float pw_sn, pw_lh, ps_we, ps_lh, pl_we, pl_sn;
  short nonort=TRUE, icont=FALSE, covar=FALSE, ifix = TRUE;
  int i, j, k, ivar;
  int iP, iW, iE, iS, iN, iL, iH;
  int iWL, iSL, iWSL;
  int iEN, iES, iEH, iEL;
  int iWN, iWS, iWH;
  int iNL, iNH, iSH;
  int iPP;
  int iiter, isweep;
  int ijunk, ipt; 
  int ikount=1, nkount = 2;
  int iwof, ieof, isof, inof, ilof, ihof;

  
 /* ACTIONS TAKEN PRIOR TO START OF SOLVER */

  iwof = -nyz;
  ieof = +nyz;
  isof = -nz;
  inof = +nz;
  ilof = -1;
  ihof = +1;

 /* Set initial fields for field variables */

  for (i=1;i<=nx;i++){
    term = (i-1);
    term/= (nx-1.);
    term = i;
    patch(i,1,1,i,ny,nz);
    setval(xif,term+SMALL);
    setval(sxf,P);
/*    setval(sxf,P*(i-1.)/nx);*/
  }
  for (j=1;j<=ny;j++){
    term = (j-1.);
    term /= (ny-1.);
    term = j;
    patch(1,j,1,nx,j,nz);
    setval(etaf,term+SMALL);
    setval(syf,Q);
/*    setval(syf,Q*(ny-j)/(ny-1));*/
  }
  for (k=1;k<=nz;k++){
    term = (k-1.);
    term /= (nz-1.);
    term = k;
    patch(1,1,k,nx,ny,k);
    setval(zetaf,term+SMALL);
    setval(szf,R);
/*    setval(szf,R*(k-1.)/nz);*/
  }
  
  patch(1,1,1,nx,ny,nz);
  boundpt(xiref,ny);
  boundpt(etaref,0);
  boundpt(zetaref,1);

  met(); /* Calculate metric coefficients */

/*  sorxyz();*/

  /* ACTIONS PRIOR TO START OF SWEEP */
  
  for (isweep = 1; isweep <= lsweep; isweep++){
  
    boundpt(xiref,ny);
    boundpt(etaref,0);
    boundpt(zetaref,1);
    bcex(ilib,lopt);
    patch(1,1,1,nx,ny,nz);
    reint(xif,alpha);
/*    patch(2,1,1,nx-1,ny,nz);*/
    reint(etaf,alpha);
    patch(1,1,1,nx,ny,nz);
    reint(zetaf,alpha);
    met();

   
    /* START OF FIELD VARIABLE CYCLE */
    
    for(ivar = 0; ivar <= 1; ivar++){
      
      switch(ivar){
      case 0:
	pf = xif;
	xcycle=FALSE;
	break;
      case 1:
	pf = etaf;
	xcycle=FALSE;
	break;
      case 2:
	pf = zetaf;
	xcycle=FALSE;
	break;
      }
      
	/* Calculate block-wise boundary conditions for current field variable*/
      

      bc(ivar,pf,FALSE,FALSE,FALSE,FALSE,FALSE,FALSE);/*  2D Neumann bc's */
/*      bc(ivar,pf,TRUE,TRUE,FALSE,TRUE,TRUE,FALSE);  fixed Dirichlet bc's */
/*      bc(ivar,pf,FALSE,TRUE,FALSE,FALSE,TRUE,FALSE);/ N+ D bc's */
      
      patch(1,1,1,nx,ny,nz);
      
 /*     if (ivar == 1) */
	contvnr(ivar,pf,iopt);  /* Compute velocity terms */
/*       if (ivar == 0) 
	velcor(ivar);  /* Compute velocity terms */
      res[ivar] = 0.;      
      patch(1,1,1,nx,ny,nz);
      
      /* START OF BLOCK-WISE SWEEP FOR CURRENT FIELD-VARIABLE */
      
	
	/* Calculate linking coefficients */

      for (i = ixf; i <= ixl; i++)	
	for(j = iyf; j <= iyl; j++)
	  for(k = izf; k <= izl; k++){
	    iP = nyz*(i-1) + nz*(j-1) + k-1;
	    iW = iP + iwof;
	    iE = iP + ieof;
	    iS = iP + isof;
	    iN = iP + inof;
	    iL = iP + ilof;
	    iH = iP + ihof;
	    
	    pP = pf + iP;
	    pW = pf + iW;
	    pE = pf + iE;
	    pS = pf + iS;
	    pN = pf + iN;
	    pL = pf + iL;
	    pH = pf + iH;
	    
	    iPP = nz*(j-1) + k-1;
	    
	    aE = aEf + iP;
	    aW = aWf + iP;
	    aS = aSf + iP;
	    aN = aNf + iP;
	    aL = aLf + iP;
	    aH = aHf + iP;
	    
	    c = cf + iP;
	    cv = cvf + iP;
	    sx = sxf + iP;
	    sy = syf + iP;
	    sz = szf + iP;
	    
	    if (i==nx){
	      if (xcycle) {
		*aE  = *(g11ef + iP-nyz*(i-1));
		*aE -= *(sxf+iP-nyz*(i-1))/2.;
		iE = iP + ieof - nyz + 1;
	      }
		else
		  *aE = ZERO;
	    }	      
	    else{
	      *aE  = *(g11ef + iP);
	      *aE -= *(sxf+iP)/2.;
	    }
	    if (j==ny)
	      *aN = ZERO;
	    else{
	      *aN  = *(g22nf + iP);
	      *aN -= *(syf+iP)/2.;
	    }
	    if (k==nz)
	      *aH = ZERO;
	    else{
	      *aH  = *(g33hf + iP);
	      *aH -= *(szf+iP)/2.;
	    }
	    if (i==1){
	      if (xcycle) {
		*aW  = *(g11ef + iW + nyz*(i-1));
		*aW += *(sxf+iW+nyz*(i-1))/2.;
		iW = iP + iwof + nyz - 1 ;
	      }
	      else
		*aW = ZERO;
	    }
	    else{
	      *aW  = *(g11ef + iW);
	      *aW +=  *(sxf+iW)/2.;
	    }
	    if (j==1)
	      *aS = ZERO;
	    else{
	      *aS  = *(g22nf + iS) ;
	      *aS += *(syf+iS)/2.;
	    }
	    if (k==1)
	      *aL = ZERO;
	    else{
	      *aL  = *(g33hf + iL);
	      *aL += *(szf+iL)/2.;
	    }
	    *c += SMALL;
	    
	     /* Continuity source terms */	    

	    if (icont){
	      
	      if (i<nx) *cv +=  *(sxf+iP)**pP;
	      if (j<ny) *cv +=  *(syf+iP)**pP;
	      if (k<nx) *cv +=  *(szf+iP)**pP;
	      if (i>1) *cv -=   *(sxf+iW)**pP;
	      if (j>1) *cv -=   *(syf+iS)**pP;
	      if (k>1) *cv -=   *(szf+iL)**pP;	    
	      
	    }

	    /* Diagonal diffusion terms */	    
	    
	    if (nonort) {	

	    
	      iES = iP+ieof+isof; 
	      iEN = iP+ieof+inof; 
	      iEL = iP+ieof+ilof;
	      iEH = iP+ieof+ihof;
	      iWS = iP+iwof+isof; 
	      iWN = iP+iwof+inof; 
	      iWL = iP+iwof+ilof;
	      iWH = iP+iwof+ihof;
	      
	      iNL = iP+inof+ilof; 
	      iNH = iP+inof+ihof;
	      iSL = iP+isof+ilof;
	      iSH = iP+isof+ihof;
	      
    
	      if (i<nx){
		if (j==1)
		  pe_sn = .5*(*(pf + iN)+*(pf + iEN)-*(pf + iP)-*(pf + iE));
		else if (j==ny)
		  pe_sn = .5*(*(pf + iP)+*(pf + iE)-*(pf + iS)-*(pf + iES));
		else
		  pe_sn = .25*(*(pf + iN)+*(pf + iEN)-*(pf + iS)-*(pf + iES));
		*cv += *(g12ef + iP)*(pe_sn);
		if (k==1)
		  pe_lh = .5*(*(pf + iH)+*(pf + iEH)-*(pf + iP)-*(pf + iE));
		else if (k==nz)
		  pe_lh = .5*(*(pf + iP)+*(pf + iE)-*(pf + iL)-*(pf + iEL));
		else
		  pe_lh = .25*(*(pf + iH)+*(pf + iEH)-*(pf + iL)-*(pf + iEL));
		*cv +=  *(g13ef + iP)*(pe_lh); 
	      }
	      if (j<ny){
		if (i==1)
		  pn_we = .5*(*(pf + iE)+*(pf + iEN)-*(pf + iP)-*(pf + iN));
		else if (i==nx)
		  pn_we = .5*(*(pf + iP)+*(pf + iN)-*(pf + iW)-*(pf + iWN));
		else
		  pn_we = .25*(*(pf + iE)+*(pf + iEN)-*(pf + iW)-*(pf + iWN));
		*cv += *(g12nf + iP)*(pn_we); 
		if (k==1)
		  pn_lh = .5*(*(pf + iH)+*(pf + iNH)-*(pf + iP)-*(pf + iN));
		else if (k==nz)
		  pn_lh = .5*(*(pf + iP)+*(pf + iN)-*(pf + iL)-*(pf + iNL));
		else
		  pn_lh = .25*(*(pf + iH)+*(pf + iNH)-*(pf + iL)-*(pf + iNL));
		*cv += *(g23nf + iP)*(pn_lh); 
	      }
	      if (k<nz){
		if (i==1)
		  ph_we = .5*(*(pf + iE)+*(pf + iEH)-*(pf + iP)-*(pf + iH));
		else if (i==nx)
		  ph_we = .5*(*(pf + iP)+*(pf + iH)-*(pf + iW)-*(pf + iWH));
		else
		  ph_we = .25*(*(pf + iE)+*(pf + iEH)-*(pf + iW)-*(pf + iWH));
		*cv += *(g13hf + iP)*(ph_we); 
		if (j==1)
		  ph_sn = .5*(*(pf + iN)+*(pf + iNH)-*(pf + iP)-*(pf + iH));
		else if (j==ny)
		  ph_sn = .5*(*(pf + iP)+*(pf + iH)-*(pf + iS)-*(pf + iSH));
		else
		  ph_sn = .25*(*(pf + iN)+*(pf + iNH)-*(pf + iS)-*(pf + iSH));
		*cv += *(g23hf + iP)*(ph_sn); 
	      }
	      if (i>1){
		if (j==1)
		  pw_sn = .5*(*(pf + iN)+*(pf + iWN)-*(pf + iP)-*(pf + iW));
		else if (j==ny)
		  pw_sn = .5*(*(pf + iP)+*(pf + iW)-*(pf + iS)-*(pf + iWS));
		else
		  pw_sn = .25*(*(pf + iN)+*(pf + iWN)-*(pf + iS)-*(pf + iWS));
		*cv -= *(g12ef + iW)*(pw_sn) ;
		if (k==1)
		  pw_lh = .5*((*pf + iH)+*(pf + iWH)-*(pf + iP)-*(pf + iL));
		else if (k<nz)
		  pw_lh = .5*((*pf + iP)+*(pf + iW)-*(pf + iL)-*(pf + iWL));
		else
		  pw_lh = .25*((*pf + iH)+*(pf + iWH)-*(pf + iL)-*(pf + iWL));
		*cv -= *(g13ef + iW)*(pw_lh);
	      }
	      if (j>1){
		if (i==1)
		  ps_we = .5*(*(pf + iE)+*(pf + iES)-*(pf + iP)-*(pf + iS));
		else if (i==nx)
		  ps_we = .5*(*(pf + iP)+*(pf + iS)-*(pf + iW)-*(pf + iWS));
		else
		  ps_we = .25*(*(pf + iE)+*(pf + iES)-*(pf + iW)-*(pf + iWS));
		*cv -= *(g12nf + iS)*(ps_we); 
		if (k==1)
		  ps_lh = .5*((*pf + iH)+*(pf + iSH)-*(pf + iP)-*(pf + iS));
		else if (k==nz)
		  ps_lh = .5*((*pf + iP)+*(pf + iS)-*(pf + iL)-*(pf + iSL));
		else
		  ps_lh = .25*((*pf + iH)+*(pf + iSH)-*(pf + iL)-*(pf + iSL));
		*cv -= *(g23nf + iS)*(ps_lh); 
	      }
	      if (k>1){
		if (i==1)
		  pl_we = .5*(*(pf + iE)+*(pf + iEL)-*(pf + iP)-*(pf + iL));
		else if (i==nx)
		  pl_we = .5*(*(pf + iP)+*(pf + iL)-*(pf + iW)-*(pf + iWL));
		else
		  pl_we = .25*(*(pf + iE)+*(pf + iEL)-*(pf + iW)-*(pf + iWL));
		*cv -= *(g13hf + iL)*(pl_we); 
		if (j==1)
		  pl_sn = .5*(*(pf + iN)+*(pf + iNL)-*(pf + iP)-*(pf + iL));
		else if (j==ny)
		  pl_sn = .5*(*(pf + iP)+*(pf + iL)-*(pf + iS)-*(pf + iSL));
		else
		  pl_sn = .25*(*(pf + iN)+*(pf + iNL)-*(pf + iS)-*(pf + iSL));
		*cv -= *(g23hf + iL)*(pl_sn); 
	      }
	    }
	    
	    } 
	    
	    /* START OF SLAB-WISE ITERATIONS */
	    
	    for (iiter = 1; iiter <= liter; iiter++)
	      for (i = ixf; i <= ixl; i++)	
		for(j = iyf; j <= iyl; j++)
		  for(k = izf; k <= izl; k++){
		    
		    iP = nyz*(i-1) + nz*(j-1) + k-1;
		    iW = iP + iwof;
		    iE = iP + ieof;
		    iS = iP + isof;
		    iN = iP + inof;
		    iL = iP + ilof;
		    iH = iP + ihof;
		    
		    pP = pf + iP;
		    pW = pf + iW;
		    pE = pf + iE;
		    pS = pf + iS;
		    pN = pf + iN;
		    pL = pf + iL;
		    pH = pf + iH;
		    
		    aE = aEf + iP;
		    aW = aWf + iP;
		    aS = aSf + iP;
		    aN = aNf + iP;
		    aL = aLf + iP;
		    aH = aHf + iP;
		    
		    
		    c = cf + iP;
		    cv = cvf + iP;
		    
		    /* Calculate new value of phi using linear relaxation*/	
		    if ((iiter == liter)&(ikount == nkount)) r =  *pP;
		    
		   *pP = *aW**pW + *aE**pE + *aS**pS + *aN**pN +
		      *aL**pL + *aH**pH + *cv + aF**pP;
		    *pP /= (*aW + *aE + *aS + *aN + *aL + *aH + aF + *c);
		    /*	      *pP = (1.-alpha)*(*pP) + alpha*pnew;*/
		    
		    if ((iiter == liter)&(ikount == nkount)){
		      r -=  *pP;
		      r *= r;
		      res[ivar] += r/resref;
		    }
		  }
    }
      
    if (ikount>=nkount){
      printf ("%i %e %e %e \n",isweep, res[0],res[1], res[2]); 
      ikount = 0;
      patch(1,1,1,nx,ny,nz);
//      draw_grid(0);
    } 
    ikount += 1;
  } 
  return;
}

logo()
{
  printf ("Grid Version 1.0\n last modified July 1995\n\n\n"); 
  return;
}

block_mem(float *a)
{

#include "grid.h"
  /* Partion memory
     Address arithmetic is as follows:
     p(i,j,k) = pf + ny*nx*(i-1) + nz*(j-1) + (k-1)
     x, y, z, g and gij are all stored whole-field */ 


  /* Block-wise storage allocation */

  nxyz = nx*ny*nz;
  nyz = ny*nz;
  stck = a;
  rnx = nx;
  rny = ny;
  rnz = nz;

  xf = a;
  yf = a + nxyz;
  zf = a + 2*nxyz;
  gef = a + 3*nxyz;
  gnf = a + 4*nxyz;
  ghf = a + 5*nxyz;
  g11ef = a + 6*nxyz;
  g12ef = a + 7*nxyz;
  g13ef = a + 8*nxyz;
  g22nf = a + 9*nxyz;
  g12nf = a + 10*nxyz;
  g23nf = a + 11*nxyz;
  g33hf = a + 12*nxyz;
  g13hf = a + 13*nxyz;
  g23hf = a + 14*nxyz;
  cf = a + 15*nxyz;
  cvf = a + 16*nxyz; 
  sxf = stck + 17*nxyz;
  syf = stck + 18*nxyz;
  szf = stck + 19*nxyz;
  xif = a + 20*nxyz;
  etaf = a + 21*nxyz;
  zetaf = a + 22*nxyz;
  aWf = a + 23*nxyz;
  aEf = a + 24*nxyz;
  aSf = a + 25*nxyz;
  aNf = a + 26*nxyz;
  aLf = a + 27*nxyz;
  aHf = a + 28*nxyz;
  u1f = a + 29*nxyz;
  v1f = a + 30*nxyz;
  stck +=  31*nxyz;


  /* Slab-wise storage allocation */

  /* Line-wise storage allocation */

  xiref=stck;
  stck +=nx;
  etaref=stck;
  stck +=ny;
  zetaref = stck;
  stck += nz;

  /* Other storage allocation */

  adim = stck - a;

  if (adim>AMAX){    
    printf ("Increase constant AMAX to %i\n",adim); 
  }
}

tty()     
{
  int c;
  while ((c = getchar()) != '\n') 
    putchar (c);
  return;
}

point(int i,int j,int k,float xc,float yc,float zc)
     
     /* This function moves point (i,j,k) to (xc,yc,zc) */
{
#include "grid.h"
  float *p;
  p = xf + nyz*(i-1) + nz*(j-1) + k-1;
  *p = xc;
  p = yf + nyz*(i-1) + nz*(j-1) + k-1;
  *p = yc;
  p = zf + nyz*(i-1) + nz*(j-1) + k-1;
  *p = zc;
return;
}

sorxyz()
{
/* Computes built in source term */

#include "grid.h"

  float g11, g22, g33, g12, g13,  g23;
  float g;
  float *x, *y, *z;
  float g_11,  g_22, g_33,  g_12,  g_13,  g_23;
  float *xP, *xE, *xN, *xH, *xW, *xS, *xL;
  float *yP, *yE, *yN, *yH, *yW, *yS, *yL;
  float *zP, *zE, *zN, *zH, *zW, *zS, *zL;
  float *sxP, *syP, *szP;
  float *xiP, *xiE, *xiN, *xiH, *xiW, *xiS, *xiL;
  float *etaP, *etaE, *etaN, *etaH, *etaW, *etaS, *etaL;
  float *zetaP, *zetaE, *zetaN, *zetaH, *zetaW, *zetaS, *zetaL;
  int i, j, k, ijk;
  int iP, iE, iN, iH, iW, iS, iL;

  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){	

	iP = nyz*(i-1) + nz*(j-1) + k-1;
	iW = iP - nyz;
	iS = iP - nz;
	iL = iP - 1;
	iE = iP + nyz;
	iN = iP + nz;
	iH = iP + 1;
	
	xP = xf + iP;
	yP = yf + iP;
	zP = zf + iP;
	
	xiP = xif + iP;
	etaP = etaf + iP;
	zetaP = zetaf + iP;

	sxP = sxf + iP;
	syP = syf + iP;
	szP = szf + iP;


	if (i>1){
	  xW = xf + iW;
	  yW = yf + iW;
	  zW = zf + iW;
	  xiW = xif + iW;
	  etaW = etaf + iW;
	  zetaW = zetaf + iW;
	}
	else{
	  xW = xP;
	  yW = yP;
	  zW = zP;
	  xiW = xiP;
	  etaW = etaP;
	  zetaW = zetaP;
	}
	if (j>1){
	  xS = xf + iS;
	  yS = yf + iS;
	  zS = zf + iS;
	  xiS = xif + iS;
	  etaS = etaf + iS;
	  zetaS = zetaf + iS;
	}
	else {
	  xS = xP;
	  yS = yP;
	  zS = zP;
	  xiS = xiP;
	  etaS = etaP;
	  zetaS = zetaP;
	}
	if (k>1) {
	  xL = xf + iL;
	  yL = yf + iL;
	  zL = zf + iL;
	  xiL = xif + iL;
	  etaL = etaf + iL;
	  zetaL = zetaf + iL;
	}
	else{
	  xL = xP;
	  yL = yP;
	  zL = zP;
	  xiL = xiP;
	  etaL== etaP;
	  zetaL = zetaP;
	}
	if (i<nx){
	  xE = xf + iE;
	  yE = yf + iE;
	  zE = zf + iE;
	  xiE = xif + iE;
	  etaE = etaf + iE;
	  zetaE = zetaf + iE;
	}
	else{
	  xE = xP;
	  yE = yP;
	  zE = zP;
	  xiE = xiP;
	  etaE = etaP;
	  zetaE = zetaP;
	}
	if (j<ny){
	  xN = xf + iN;
	  yN = yf + iN;
	  zN = zf + iN;
	  xiN = xif + iN;
	  etaN = etaf + iN;
	  zetaN = zetaf + iN;
	}
	else{
	  xN = xP;
	  yN = yP;
	  zN = zP;
	  xiN = xiP;
	  etaN = etaP;
	  zetaN = zetaP;
	}
	if (k<nz){
	  xH = xf + iH;
	  yH = yf + iH;
	  zH = zf + iH;
	  xiH = xif + iH;
	  etaH = etaf + iH;
	  zetaH = zetaf + iH;
	}
	else{
	  xH = xP;
	  yH = yP;
	  zH = zP;
	  xiH = xiP;
	  etaH = etaP;
	  zetaH = zetaP;
	}
	
	
	g_11 =  (*xE-*xW)*(*xE-*xW)
	  + (*yE-*yW)*(*yE-*yW)
	    + (*zE-*zW)*(*zE-*zW);    
	g_22 =  (*xN-*xS)*(*xN-*xS)
	  + (*yN-*yS)*(*yN-*yS)
	    + (*zN-*zS)*(*zN-*zS);    
	g_33 =  (*xH-*xL)*(*xH-*xL)
	  + (*yH-*yL)*(*yH-*yL)
	    + (*zH-*zL)*(*zH-*zL);    
	g_12 =  (*xE-*xW)*(*xN-*xS)
	  + (*yE-*yW)*(*yN-*yS)
	    + (*zE-*zW)*(*zN-*zS);    
	g_13 =  (*xE-*xW)*(*xH-*xL)
	  + (*yE-*yW)*(*yH-*yL)
	    + (*zE-*zW)*(*zH-*zL);    
	g_23 =  (*xN-*xS)*(*xH-*xL)
	  + (*yN-*yS)*(*yH-*yL)
	    + (*zN-*zS)*(*zH-*zL);
	
	if (i>1 && i< nx) {
	  g_11 /= 4.;
	  g_12/=2.;
	  g_13/=2.;
	}
	if (j>1 && j< ny) {
	  g_22 /= 4.;
	  g_12/=2.;
	  g_23/=2.;
	}
	if (k>1 && k< nz) {
	  g_33 /= 4.;
	  g_13/=2.;
	  g_23/=2.;
	}
	
	g_12 = 0.;
	g_13 = 0.;
	g_23 = 0.; 
	
	g = g_11*g_22*g_33 + 2*g_12*g_23*g_13
	  - g_23*g_23*g_11  - g_13*g_13*g_22 - g_12*g_12*g_33;

	g += SMALL;

 	g = sqrt(g);    

	g11 = (g_22*g_33-g_23*g_23)/(g);
	g22 = (g_11*g_33-g_13*g_13)/(g);
	g33 = (g_11*g_22-g_12*g_12)/(g);
	g12 = (g_13*g_23-g_12*g_33)/(g);
	g13 = (g_12*g_23-g_13*g_22)/(g);
	g23 = (g_12*g_13-g_11*g_23)/(g);


	*sxP =  g11*(*xiE-*xiW)*(*xiE-*xiW);
	*sxP += g22*(*xiN-*xiS)*(*xiN-*xiS);
	*sxP +=  g33*(*xiH-*xiL)*(*xiH-*xiL);
	*sxP += 2.*g12*(*xiE-*xiW)*(*xiN-*xiS);
	*sxP += 2.*g13*(*xiE-*xiW)*(*xiH-*xiL);
	*sxP += 2.*g_23*(*xiN-*xiS)*(*xiH-*xiL);
	*sxP *= P;

	*syP =  g11*(*etaE-*etaW)*(*etaE-*etaW);
	*syP += g22*(*etaN-*etaS)*(*etaN-*etaS);
	*syP +=  g33*(*etaH-*etaL)*(*etaH-*etaL);
	*syP += 2.*g12*(*etaE-*etaW)*(*etaN-*etaS);
	*syP += 2.*g13*(*etaE-*etaW)*(*etaH-*etaL);
	*syP += 2.*g_23*(*etaN-*etaS)*(*etaH-*etaL);
	*syP *= Q;

	*szP =  g11*(*zetaE-*zetaW)*(*zetaE-*zetaW);
	*szP += g22*(*zetaN-*zetaS)*(*zetaN-*zetaS);
	*szP +=  g33*(*zetaH-*zetaL)*(*zetaH-*zetaL);
	*szP += 2.*g12*(*zetaE-*zetaW)*(*zetaN-*zetaS);
	*szP += 2.*g13*(*zetaE-*zetaW)*(*zetaH-*zetaL);
	*szP += 2.*g_23*(*zetaN-*zetaS)*(*zetaH-*zetaL);
	*szP *= R;

      }
  return;
}

contvtc(ivar,pf)
     float *pf;
     int ivar;

{

/* Computes convection coefficient based on contravariant velocities
 calculated as U/sqrt(g_ii) where U are the tangential components*/

#include "grid.h"

  float g_11,  g_22, g_33,  g_12,  g_13,  g_23;
  float *xP, *xE, *xN, *xH;
  float *yP, *yE, *yN, *yH;
  float *zP, *zE, *zN, *zH;
  float *sxP, *syP, *szP;
  float *pP, *pE, *pN, *pH, *pW, *pS, *pL;
  float c;
  int i, j, k;
  int iP, iE, iN, iH;

      switch(ivar){
      case 0:
	c = P/(rnx-1.);
  for(i = ixf; i < ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){	
	iP = nyz*(i-1) + nz*(j-1) + k-1;
	iE = iP + nyz;
	xP = xf + iP;
	yP = yf + iP;
	zP = zf + iP;	
	xE = xf + iE;
	yE = yf + iE;
	zE = zf + iE;	
	sxP = sxf + iP;
	syP = syf + iP;
	szP = szf + iP;
	g_11 =  (*xE-*xP)*(*xE-*xP)
	  + (*yE-*yP)*(*yE-*yP)
	    + (*zE-*zP)*(*zE-*zP);
	g_11 = sqrt(g_11);
	*sxP =  c**(gef+iP)/g_11;
	*syP *= ZERO;
	*szP *= ZERO;
      }
	break;

      case 1:

	c = Q/(rny-1.);
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j < iyl; j++)
      for(k = izf; k <= izl; k++){	
	iP = nyz*(i-1) + nz*(j-1) + k-1;
	iN = iP + nz;
	xP = xf + iP;
	yP = yf + iP;
	zP = zf + iP;
	xN = xf + iN;
	yN = yf + iN;
	zN = zf + iN;
	sxP = sxf + iP;
	syP = syf + iP;
	szP = szf + iP;
	g_22 =  (*xN-*xP)*(*xN-*xP)
	  + (*yN-*yP)*(*yN-*yP)
	    + (*zN-*zP)*(*zN-*zP);    
	g_22 = sqrt(g_22);
	*sxP = ZERO;
	*syP =  c**(gnf+iP)/g_22;
	*szP =  ZERO;
      }
	break;

      case 2:
	c = R/(rnz-1.);
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k < izl; k++){	
	iP = nyz*(i-1) + nz*(j-1) + k-1;
	iH = iP + 1;	
	xP = xf + iP;
	yP = yf + iP;
	zP = zf + iP;	
	xH = xf + iH;
	yH = yf + iH;
	zH = zf + iH;	
	sxP = sxf + iP;
	syP = syf + iP;
	szP = szf + iP;
	g_33 =  (*xH-*xP)*(*xH-*xP)
	  + (*yH-*yP)*(*yH-*yP)
	    + (*zH-*zP)*(*zH-*zP);    
	g_33 = sqrt(g_33);
	*sxP = ZERO;
	*syP = ZERO;
	*szP =  c**(ghf+iP)/g_33;
      }
	break;
}
  return;
}

contvnr(int ivar,float *pf,int iopt)

{

/* Computes convection coefficient based on contravariant velocities
 calculated as U*sqrt(g^ii) where U are the normal resolutes*/

#include "grid.h"

  float *sxP, *syP, *szP;
  float *pP, *pE, *pN, *pH;
  float g, phi, term;
  int i, j, k;
  int iP, iE, iN, iH;

  switch(ivar){
  case 0:
    for(i = ixf; i < ixl; i++)
      for(j = iyf; j <= iyl; j++)
	for(k = izf; k <= izl; k++){	
	  iP = nyz*(i-1) + nz*(j-1) + k-1;
	  iE = iP + nyz;
	  sxP = sxf + iP;
	  syP = syf + iP;
	  szP = szf + iP;
	  pP = xif + iP;
	  pE = xif + iE;
	  phi = ((*pP+*pE)/2.-1.)/(rnx-1.);
	  phi *= phi;
/*	  phi = (1.-exp(phi))/(1.-E);*/
/*	  phi = (i-.5)/(rnx-1.);*/
	  g =*(gef+iP)**(g11ef+iP);
	  g = sqrt(g);
/*	  term = P;*/
	  if (iopt == 1)
	  term = mx(P,0.)*phi-mx(-P,0.)*(1.-phi);
	  else
	  term = P*phi-P*(1.-phi);
	  *sxP = g*term ;/* Convert nr's to covariant compnts */
	  *syP = ZERO;
	  *szP = ZERO;
	}
    break;
    
  case 1:
    
    for(j = iyf; j < iyl; j++)
      for(k = izf; k <= izl; k++)	
	for(i = ixf; i <= ixl; i++){
	  iP = nyz*(i-1) + nz*(j-1) + k-1;
	  iN = iP + nz;
	  sxP = sxf + iP;
	  syP = syf + iP;
	  szP = szf + iP;
	  pP = etaf + iP;
	  pN = etaf + iN;
	  phi = ((*pP+*pN)/2.-1.)/(rny-1.);
	  phi *= phi;
/*	  phi = (1.-exp(phi))/(1.-E);*/
/*	  phi = (j-.5)/(rny-1.);*/
	  g =*(gnf+iP)**(g22nf+iP);
	  g = sqrt(g);/* g is the conversion factor to covariant comps */
	  if (iopt == 1)
	  term = mx(Q,0.)*phi-mx(-Q,0.)*(1.-phi);
	  else
	  term = Q*phi-Q*(1.-phi);
/*	  term = Q;*/
	  *sxP = ZERO;
	  *syP = g*term ; /* Convert nr's to covariant compnts */
	  *szP =  ZERO;
	}
    break;

  case 2:
    for(i = ixf; i <= ixl; i++)
      for(j = iyf; j <= iyl; j++)
	for(k = izf; k < izl; k++){	
	  iP = nyz*(i-1) + nz*(j-1) + k-1;
	  sxP = sxf + iP;
	  syP = syf + iP;
	  szP = szf + iP;
	  pP = zetaf + iP;
	  phi = (*pP-1.)/(rnz-1.);
/*	  phi = (1.-exp(phi))/(1.-E);*/
	  g=sqrt(*(ghf+iP));
	  *sxP = ZERO;
	  *syP = ZERO;
	  *szP =  ZERO;
	}
    break;
  }
  return;
}

contvel2(pf)
     float *pf;
{
/* Computes built in source term */

#include "grid.h"

  float g11, g22, g33, g12, g13,  g23;
  float g;
  float *x, *y, *z;
  float g_11,  g_22, g_33,  g_12,  g_13,  g_23;
  float *xP, *xE, *xN, *xH, *xW, *xS, *xL;
  float *yP, *yE, *yN, *yH, *yW, *yS, *yL;
  float *zP, *zE, *zN, *zH, *zW, *zS, *zL;
  float *sxP, *syP, *szP;
  float *pP, *pE, *pN, *pH, *pW, *pS, *pL;
  int i, j, k, ijk;
  int iP, iE, iN, iH, iW, iS, iL;

  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){	

	iP = nyz*(i-1) + nz*(j-1) + k-1;
	iW = iP - nyz;
	iS = iP - nz;
	iL = iP - 1;
	iE = iP + nyz;
	iN = iP + nz;
	iH = iP + 1;
	
	xP = xf + iP;
	yP = yf + iP;
	zP = zf + iP;
	
	pP = pf + iP;

	sxP = sxf + iP;
	syP = syf + iP;
	szP = szf + iP;


	if (i>1){
	  xW = xf + iW;
	  yW = yf + iW;
	  zW = zf + iW;
	  pW = pf + iW;
	}
	else{
	  xW = xP;
	  yW = yP;
	  zW = zP;
	  pW = pP;
	}
	if (j>1){
	  xS = xf + iS;
	  yS = yf + iS;
	  zS = zf + iS;
	  pS = pf + iS;
	}
	else {
	  xS = xP;
	  yS = yP;
	  zS = zP;
	  pS = pP;
	}
	if (k>1) {
	  xL = xf + iL;
	  yL = yf + iL;
	  zL = zf + iL;
	  pL = pf + iL;
	}
	else{
	  xL = xP;
	  yL = yP;
	  zL = zP;
	  pL = pP;
	}
	if (i<nx){
	  xE = xf + iE;
	  yE = yf + iE;
	  zE = zf + iE;
	  pE = pf + iE;
	}
	else{
	  xE = xP;
	  yE = yP;
	  zE = zP;
	  pE = pP;
	}
	if (j<ny){
	  xN = xf + iN;
	  yN = yf + iN;
	  zN = zf + iN;
	  pN = pf + iN;
	}
	else{
	  xN = xP;
	  yN = yP;
	  zN = zP;
	  pN = pP;
	}
	if (k<nz){
	  xH = xf + iH;
	  yH = yf + iH;
	  zH = zf + iH;
	  pH = pf + iH;
	}
	else{
	  xH = xP;
	  yH = yP;
	  zH = zP;
	  pH = pP;
	}
	
	
	g_11 =  (*xE-*xW)*(*xE-*xW)
	  + (*yE-*yW)*(*yE-*yW)
	    + (*zE-*zW)*(*zE-*zW);    
	g_22 =  (*xN-*xS)*(*xN-*xS)
	  + (*yN-*yS)*(*yN-*yS)
	    + (*zN-*zS)*(*zN-*zS);    
	g_33 =  (*xH-*xL)*(*xH-*xL)
	  + (*yH-*yL)*(*yH-*yL)
	    + (*zH-*zL)*(*zH-*zL);    
	g_12 =  (*xE-*xW)*(*xN-*xS)
	  + (*yE-*yW)*(*yN-*yS)
	    + (*zE-*zW)*(*zN-*zS);    
	g_13 =  (*xE-*xW)*(*xH-*xL)
	  + (*yE-*yW)*(*yH-*yL)
	    + (*zE-*zW)*(*zH-*zL);    
	g_23 =  (*xN-*xS)*(*xH-*xL)
	  + (*yN-*yS)*(*yH-*yL)
	    + (*zN-*zS)*(*zH-*zL);
	
	if (i>1 && i< nx) {
	  g_11 /= 4.;
	  g_12/=2.;
	  g_13/=2.;
	}
	if (j>1 && j< ny) {
	  g_22 /= 4.;
	  g_12/=2.;
	  g_23/=2.;
	}
	if (k>1 && k< nz) {
	  g_33 /= 4.;
	  g_13/=2.;
	  g_23/=2.;
	}
	
	g_12 = 0.;
	g_13 = 0.;
	g_23 = 0.; 
	
	g = g_11*g_22*g_33 + 2*g_12*g_23*g_13
	  - g_23*g_23*g_11  - g_13*g_13*g_22 - g_12*g_12*g_33;

	g += SMALL;

 	g = sqrt(g);    

	g11 = (g_22*g_33-g_23*g_23)/(g);
	g22 = (g_11*g_33-g_13*g_13)/(g);
	g33 = (g_11*g_22-g_12*g_12)/(g);
	g12 = (g_13*g_23-g_12*g_33)/(g);
	g13 = (g_12*g_23-g_13*g_22)/(g);
	g23 = (g_12*g_13-g_11*g_23)/(g);


	*sxP =  g11*(*pE-*pW);
	*sxP += g12*(*pN-*pS);
	*sxP *= P;

	*syP += g22*(*pN-*pS);
	*syP += g12*(*pE-*pW);

	*szP =  0.;
      }
  return;
}

velgrad(ivar,pf)
     int ivar;
     float *pf;
{
/* Computes velocity components from grad phi */

#include "grid.h"

  float g11, g22, g33, g12, g13,  g23;
  float g;
  float *x, *y, *z;
  float g_11,  g_22, g_33,  g_12,  g_13,  g_23;
  float *xP, *xE, *xN, *xH, *xW, *xS, *xL;
  float *yP, *yE, *yN, *yH, *yW, *yS, *yL;
  float *zP, *zE, *zN, *zH, *zW, *zS, *zL;
  float *sxP, *syP, *szP;
  float *xiP, *etaP, *zetaP;
  float dxe, dyn, dzh;
  float dpe, dpn, dph;
  float *pP, *pE, *pN, *pH, *pW, *pS, *pL;
  float term;
  int i, j, k, ijk;
  int iodd, jodd, kodd;
  int iP, iE, iN, iH, iW, iS, iL;


  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){	

	iP = nyz*(i-1) + nz*(j-1) + k-1;
	iE = iP + nyz;
	iN = iP + nz;
	iH = iP + 1;
	iW = iP - nyz;
	iS = iP - nz;
	iL = iP - 1;
	
	xP = xf + iP;
	yP = yf + iP;
	zP = zf + iP;
	pP = pf + iP;

	sxP = sxf + iP;
	syP = syf + iP;
	szP = szf + iP;

	xiP = xif + iP;
	etaP = etaf + iP;
	zetaP = zetaf + iP;

	if (i<nx){
	  xE = xf + iE;
	  pE = pf + iE;
	  xP = xf + iP;
	  pP = pf + iP;
	}
	else  {
	  xE = xf + iP;
	  pE = pf + iP;
	  xP = xf + iW;
	  pP = pf + iW;
	}

	dxe = *xE-*xP;
	dpe = *pE-*pP;

	if (j<ny){
	  yN = yf + iN;
	  pN = pf + iN;
	  yP = yf + iP;
	  pP = pf + iP;
	}
	else{
	  yN = yf + iP;
	  pN = pf + iP;
	  yP = yf + iS;
	  pP = pf + iS;
	}
 
	dyn = *yN-*yP;
	dpn = *pN-*pP;
	
	if (k<nz){
	  zH = zf + iH;
	  pH = pf + iH;
	  zP = zf + iP;
	  pP = pf + iP;
	}
	else{
	  zH = zf + iP;
	  pH = pf + iP;
	  zP = zf + iL;
	  pP = pf + iL; 
	}	
 
	dzh = *zH-*zP;
	dph = *pH-*pP;

  switch(ivar){
	
	case 0:
    	  *sxP = P*dpe;
	  *sxP = P;
	  *syP = 0.;
	  *szP = 0.;
	  break;
	case 1:
	  *sxP = 0.;
	  *syP = Q*dpn;
	  *syP = Q;
	  *szP = 0.;
	  break;
	case 2:
	  *sxP = 0.;
	  *syP = 0.;
	  *szP = R*dph;
	  break;

	  *sxP = 0.;
	  *syP = 0.;
	  *szP = 0.;
	  break;
	}
      }
  return;
}

velwall(ivar,pf)
     int ivar;
     float *pf;
{
/* Computes velocity components from wall values */

#include "grid.h"
# define fun(x,p) (2.*exp(x*p)-exp(x)-1.)/(2.*x*exp(p*x)-exp(x)+1.e-10)

  float g11, g22, g33, g12, g13,  g23;
  float g;
  float *x, *y, *z;
  float *xP, *xE, *xN, *xH, *xW, *xS, *xL;
  float *yP, *yE, *yN, *yH, *yW, *yS, *yL;
  float *zP, *zE, *zN, *zH, *zW, *zS, *zL;
  float *sxP, *syP, *szP;
  float *sxN, *sxS;
  float *xiP, *xiW, *xiE, *etaP, *zetaP;
  float *pP, *pE, *pN, *pH, *pW, *pS, *pL;
  float *geP, *g11eP;  
  float term, r;
  float dxwe, dxpe;
  float p0,p1,p2,f0,f1;
  int i, j, k, ijk, ikount;
  int iP, iE, iN, iH, iW, iS, iL;

  if (ivar == 0) {
    for(k = izf; k <= izl; k++)
      for(j = iyf; j <= iyl; j+= iyl-iyf)
      for(i = ixf+1; i <= ixl-1; i++){
	iP = nyz*(i-1)+nz*(j-1)+(k-1);
	iE = iP - nyz;
	iW = iP + nyz;
	xP = xf + iP;
	yP = yf + iP;
	zP = zf + iP;
	xE = xf + iE;
	yE = yf + iE;
	zE = zf + iE;
	xW = xf + iW;
	yW = yf + iW;
	zW = zf + iW;
	sxP = sxf + iP;  
	xiP = xif + iP;
	xiW = xif + iW;
	xiE = xif + iE;
	dxpe = (*xE-*xP)*(*xE-*xP)+(*yE-*yP)*(*yE-*yP)+(*zE-*zP)*(*zE-*zP);
	dxwe = (*xE-*xW)*(*xE-*xW)+(*yE-*yW)*(*yE-*yW)+(*zE-*zW)*(*zE-*zW);
	dxpe = sqrt(dxpe);
	dxwe = sqrt(dxwe);

	r = dxpe/dxwe;
	p0 = .1;
	p1 = .9;
	f0 = exn(r,p0)-.5;

	/* Secant rule */
	for(ikount = 1; ikount <= 5; ikount++) {	  
	  f1 = exn(r,p1)-.5;
	  p2 = (p0*f1-p1*f0)/(f1-f0+1.e-10);
	  p0 = p1;
	  f0 = f1;
	  p1 = p2;
	}
	printf ("%f %f \n",r,p1); 
	*sxP = p1;
	
      }  
    for(k = izf; k <= izl; k++)
      for(j = iyf; j <= iyl; j+= iyl-iyf){
	iP = nyz*(ixf-1)+nz*(j-1)+(k-1);
	iW = iP + nyz;
	sxP = sxf + iP;
	*sxP = *(sxf + iW);  
	iP = nyz*(ixl-1)+nz*(j-1)+(k-1);
	iE = iP - nyz;
	sxP = sxf + iP;
	*sxP = *(sxf + iE);  
      }  
    for(k = izf; k <= izl; k++)
      for(j = iyf; j <= iyl; j+= iyl-iyf)
	for(i = ixf; i < ixl; i++){
	  iP = nyz*(i-1)+nz*(j-1)+(k-1);
	  iW = iP + nyz;
	  sxP = sxf + iP;
	  geP = gef + iP;
	  g11eP = g11ef + iP;
	  *sxP = (*(sxf + iP)+*(sxf + iW))/2.;  
	  term = *g11eP;
	  term /= *geP;
	  *sxP /= sqrt(term);
	}  
    for(k = izf; k <= izl; k++)
      for(j = iyf+1; j <= iyl-1; j++)
	for(i = ixf; i <= ixl; i++){
	iP = nyz*(i-1) + nz*(j-1) + k-1;
	iS = nyz*(i-1) + nz*(iyf-1) + k-1;
	iN = nyz*(i-1) + nz*(iyl-1) + k-1;
	r = j-1.;
	r /= iyl-1.;
	sxP = sxf + iP;  
	sxN = sxf + iN;  
	sxS = sxf + iS;  
	*sxP = (1.-r)**sxS + r**sxN;
      }
  }
  return;
}

velcor(int ivar)

{

  /* Velocity corrections for Dirichlet problems*/
  
#include "grid.h"
    
  float *uP, *vP;
  float *sxP, *syP, *szP;
  float *pP, *pE, *pN, *pH;
  float *syE, *syW, *sxS, *sxN;
  float *prefP, *prefE, *prefN, *prefH;
  float g, phi, ucor, vcor, wcor;
  float r = .1, rat;
  int i, j, k;
  int iP, iE, iW, iS, iN, iH;

  switch(ivar){

  case 0:

    /* Compute velocities at S and N faxes (edges) */

    for(i = ixf; i < ixl; i++)
      for(j = iyf; j <= iyl; j+=(iyl-iyf))
	for(k = izf; k <= izl; k++){	
	  iP = nyz*(i-1) + nz*(j-1) + k-1;
	  iE = iP + nyz;
	  uP = u1f + iP;
	  sxP = sxf + iP;
	  syP = syf + iP;
	  szP = szf + iP;
	  pP = xif + iP;
	  pE = xif + iE;
	  prefP = xiref+(i-1);
	  prefE = prefP+1;
	  g =*(gef+iP)**(g11ef+iP);
	  g = sqrt(g);
	  ucor = r*((*pE+*pP)-(*prefE+*prefP));
/*	  ucor *= g ;   Convert nr's to covariant compnts */
	  *uP += ucor;/* Add velocity corrections*/
	  *sxP = *uP;
	  *syP = ZERO;
	  *szP = ZERO;
/*      printf ("%f %f %f %f\n", *pP, *pE, *prefP, *prefE); */
	}

        /* Interpolate interior values */
    
    for(i = ixf; i < ixl; i++)
      for(j = iyf; j <= iyl; j++)
	for(k = izf; k <= izl; k++){	
	  iP = nyz*(i-1) + nz*(j-1) + k-1;
	  iS = nyz*(i-1) + nz*(iyf-1) + k-1;
	  iN = nyz*(i-1) + nz*(iyl-1) + k-1;;
	  uP = u1f + iP;
	  pP = etaf + iP;
	  sxP = sxf + iP;
	  syP = syf + iP;
	  szP = szf + iP;
	  sxS = sxf + iS;
	  sxN = sxf + iN;
	  rat = *pP - iyf;
	  rat /= iyl -iyf;
	  *uP = *sxS+rat*(*sxN-*sxS);
	  *sxP = *uP;
	  *syP = ZERO;
	  *szP = ZERO;
	}
    
    break;

  case 1:
    
    /* Compute velocities at E and W faces (edges) */

    for(i = ixf; i <= ixl; i+=(ixl-ixf))
      for(j = iyf; j < iyl; j++)
	for(k = izf; k <= izl; k++){	
	  iP = nyz*(i-1) + nz*(j-1) + k-1;
	  iN = iP + nz;
	  vP = v1f + iP;
	  pP = etaf + iP;
	  sxP = sxf + iP;
	  syP = syf + iP;
	  szP = szf + iP;
	  pN = etaf + iN;
	  prefP = etaref+(j-1);
	  prefN = prefP+1;
	  g =*(gnf+iP)**(g22nf+iP);
	  g = sqrt(g);
	  vcor = r*((*pN+*pP)-(*prefN+*prefP));
/*	  vcor *= g ; Convert nr's to covariant compnts */
	  *vP += vcor;
	  *sxP = ZERO ;/* Add velocity corrections*/
	  *syP = *vP;
	  *szP = ZERO;
	}
    break;

    /* Interpolate interior values */
    for(i = ixf; i <= ixl; i++)
      for(j = iyf; j < iyl; j++)
	for(k = izf; k <= izl; k++){	
	  iP = nyz*(i-1) + nz*(j-1) + k-1;
	  iW = nyz*(ixf-1) + nz*(j-1) + k-1;
	  iE = nyz*(ixl-1) + nz*(j-1) + k-1;;
	  vP = v1f + iP;
	  sxP = sxf + iP;
	  syP = syf + iP;
	  szP = szf + iP;
	  syW = syf + iW;
	  syE = syf + iE;
	  pP = xif + iP;
	  rat = *pP - ixf;
	  rat /= ixl-ixf + SMALL;
	  *sxP = ZERO;
	  *vP = *syW+rat*(*syE-*syW);
	  *syP = *vP;
	  *szP = ZERO;
	}
    break;
  }
  return;
}


velcont(ivar,pf)
     int ivar;
     float *pf;
{

/* Computes contravariant velocity components from Cartesian values */
/* using simple tripleting */

#include "grid.h"

  float g11, g22, g33, g12, g13,  g23;
  float g;
  float *x, *y, *z;
  float g_11,  g_22, g_33,  g_12,  g_13,  g_23;
  float *xP, *xE, *xN, *xH, *xW, *xS, *xL;
  float *yP, *yE, *yN, *yH, *yW, *yS, *yL;
  float *zP, *zE, *zN, *zH, *zW, *zS, *zL;
  float *sxP, *syP, *szP;
  float *pP, *pE, *pN, *pH, *pW, *pS, *pL;
  int i, j, k, ijk;
  int iP, iE, iN, iH, iW, iS, iL;

  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){	

	iP = nyz*(i-1) + nz*(j-1) + k-1;
	iE = iP + nyz;
	iN = iP + nz;
	iH = iP + 1;
	iW = iP - nyz;
	iS = iP - nz;
	iL = iP - 1;
	
	xP = xf + iP;
	yP = yf + iP;
	zP = zf + iP;
	pP = pf + iP;
	sxP = sxf + iP;
	syP = syf + iP;
	szP = szf + iP;

	if (i<nx){
	  xE = xf + iE;
	  yE = yf + iE;
	  zE = zf + iE;
	  pE = pf + iE;
	}
	else{
	  xE = xP;
	  yE = yP;
	  zE = zP;
	  pE = pP;
	}
	if (j<ny){
	  xN = xf + iN;
	  yN = yf + iN;
	  zN = zf + iN;
	  pN = pf + iN;
	}
	else{
	  xN = xP;
	  yN = yP;
	  zN = zP;
	  pN = pP;
	}
	if (k<nz){
	  xH = xf + iH;
	  yH = yf + iH;
	  zH = zf + iH;
	  pH = pf + iH;
	}
	else{
	  xH = xP;
	  yH = yP;
	  zH = zP;
	  pH = pP;
	}
	
	if (ivar==0){
	*sxP =  P*(*pE-*pP)/(*xE-*xP+SMALL);
/*	*syP =  P*(*pN-*pP)/(*yN-*yP+SMALL);*/
/*	*szP =  P*(*pH-*pP)/(*zH-*zP+SMALL);*/
      }
	if (ivar==1){
/*	*sxP =  Q*(*pE-*pP)/(*xE-*xP+SMALL);*/
	*syP =  Q*(*pN-*pP)/(*yN-*yP+SMALL);
/*	*szP =  Q*(*pH-*pP)/(*zH-*zP+SMALL);*/
      }

      }
  return;
}

gridcor(pf,r)

     /* Grid correction procedure */
     float *pf, r;

{

#include "grid.h"

  float *pP, *pE, *pN, *pH, *pW, *pS, *pL;
  float *xiP, *etaP, *zetaP;
  float *xir, *etar, *zetar;
  float *pnew;
  float dxxi, dxeta, dxzeta;
  float term, lambda;
  int i, j, k;
  int iP, iE, iN, iH, iW, iS, iL;
  int iwof, ieof, isof, inof, ilof, ihof;
  
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){	

	/* Addressing */
	
	ieof = +nyz;
	inof = +nz;
	ihof = +1;

	iP = nyz*(i-1) + nz*(j-1) + k-1;
	iE = iP + ieof;
	iN = iP + inof;
	iH = iP + ihof;
	iW = iP - ieof;
	iS = iP - inof;
	iL = iP - ihof;

	pP = pf + iP;
	pE = pf + iE;
	pN = pf + iN;
	pH = pf + iH;
	pW = pf + iW;
	pS = pf + iS;
	pL = pf + iL;

	pnew = gef + iP;/* temporary location for xnew */

	xiP = xif + iP;
	etaP = etaf + iP;
	zetaP = zetaf + iP;

	xir = xiref + i-1;
	etar = etaref + j-1;
	zetar = zetaref + k-1;

	/* Reference values */

	if (i==1)
	  dxxi = (*pE-*pP);
	else if (i==nx)
	  dxxi = (*pP-*pW);
	else
	  dxxi = (*pE-*pW)/2.;
	if (j==1)
	  dxeta = (*pN-*pP);
	else if (j==ny)
	  dxeta = (*pP-*pS);
	else
	  dxeta = (*pN-*pS)/2.;
	if (k==1)
	  dxzeta = (*pH-*pP);
	else if (k==nz)
	  dxzeta = (*pP-*pL);
	else
	  dxzeta = (*pP-*pL)/2.;
	*pnew = *pP + 
	  (*xir-*xiP)*dxxi + (*etar-*etaP)*dxeta ;
/*+ (*zetar-*zetaP)*dxzeta;*/

	}
  setp(pf,gef,r);
  return;
}

reint(pf, r)

     /* Reinterpolation procedure */
     float *pf, r;

{

#include "grid.h"

  float *pP, *pE, *pN, *pH, *pW, *pS, *pL;
  float *xiP, *etaP, *zetaP;
  float *pnew;
  float term, lambda;
  int i, j, k;
  int iP;
  
  for(i = ixf; i <= ixl; i++)
    for(j = iyf; j <= iyl; j++)
      for(k = izf; k <= izl; k++){	

	/* Addressing */
	

	iP = nyz*(i-1) + nz*(j-1) + k-1;
	pP = pf + iP;
	pnew = gef + iP;/* temporary location for pnew */
	if (pf==xif)   *pP = (1-r)**pP + r**(xiref+i-1);
	if (pf==etaf)  *pP = (1-r)**pP + r**(etaref+j-1);
	if (pf==zetaf) *pP = (1-r)**pP + r**(zetaref+k-1);
	}
  return;
}


sor(i)
     int i;
     /* Generates source terms sx, sy, sz
	according to convection-diffusion formulation */
     
{

#include "grid.h"
  float *sx, *sy, *sz;
  float *xP, *xE, *xN, *xH, *xW, *xS, *xL;
  float *yP, *yE, *yN, *yH, *yW, *yS, *yL;
  float *zP, *zE, *zN, *zH, *zW, *zS, *zL;
  float *gP;
  float co;
  float mx=0.0, my=10., mz=0.;
  int j, k;
  int iP, iE, iN, iH, iW, iS, iL;
  for(j = iyf; j <= iyl; j++)
    for(k = izf; k <= izl; k++){
      iP = nyz*(i-1) + nz*(j-1) + k-1;
      iW = iP - nyz;
      iE = iP + nyz;
      iS = iP - nz;
      iN = iP + nz;
      iL = iP - 1;
      iH = iP + 1;
      yP = yf + iP;
      yS = yf + iS;
      yN = yf + iN;
      sx = sxf + iP;
      sy = syf + iP;
      sz = szf + iP;
/*      if (j == 1){
	yS = yP;
	co = my;}
      else if (j = ny){
	yN = yP;
	co = my;}
      else*/
	co = my/2.;
      *sx = 0.;
      *sy = co*(*yN - *yS);
      *sz = 0.;
    } 
  return;
}

/*
sor1(i)
     int i;
      Generates source terms sx, sy, sz
	accoding to Thompson's prescriptions
{

#include "grid.h"
  float *sx, *sy, *sz;
  int j, k;
  float axx=0.0, bxx=0., cxx=0., dxx=0.;
  float ay=1.0, by=0., cy=1., dy=0.;
  float az=0., bz=0., cz=0., dz=0.;
  float imag, jmag, kmag;
  float ijkmag;
  float isign, jsign, ksign;
  int iref=1, jref=1, kref=1;
  int iP, ipref;

  iref = 1;
  jref = 1;
  kref = (nz-1)/2 +1;

  for(j = iyf; j <= iyl; j++)
    for(k = izf; k <= izl; k++){
      iP = nyz*(i-1) + nz*(j-1) + k-1;
      sx = sxf + iP;
      sy = syf + iP;
      sz = szf + iP;
      imag = fabs(i-iref);
      jmag = fabs(j-jref);
      kmag = fabs(k-kref);
      isign = 1.;
      jsign = 1.;
      ksign = 1.;
      if (imag > 0.){
	isign = imag;
	  isign /= (i-iref);
      }
      if (jmag > 0.){
	jsign = jmag;
	  jsign /=(j-jref);
      }
      if (kmag > 0.){
	ksign = kmag;
	  ksign /= (k-kref);
      }
      imag /= nx;
      jmag /= ny;
      kmag /= nz;
      ijkmag = imag*imag + jmag*jmag + kmag*kmag;
      ijkmag = sqrt(ijkmag);
      *sx = axx*isign*exp(-1.*cxx*imag);
      *sx += bxx*isign*exp(-1.*dxx*ijkmag);
      *sy = ay*jsign*exp(-1.*cy*jmag);
      *sy += by*jsign*exp(-1.*dy*ijkmag);
      *sz = az*ksign*exp(-1.*cz*kmag);
      *sz += bz*ksign*exp(-1.*dz*ijkmag);
    } 
  return;
}

*/

end_run()
{
#include "grid.h"
  return;
}
