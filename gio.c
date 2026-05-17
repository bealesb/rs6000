#include "stdio.h"
#include "stdlib.h"
#include "math.h"
#define AMAX 5000000

#include "stdio.h"
#include "stdlib.h"
#include "math.h"
#define AMAX 5000000

read_grid(char *name, char form)
{
#include "grid.h"
  int i, j, k, kount;
  float *p;
  FILE *fp, *fopen();
  /* NASA file format */
  if (form == 'N'){
    fp = fopen(name,"r");
    fscanf (fp,"%i %i %i \n",&nx, &ny, &nz); 
    block_mem(xf);
    for(k = 1; k <= nz; k++)
      for(j = 1; j <= ny; j++)
	for(i = 1; i <= nx; i++){
	  p = xf + nyz*(i-1) + nz*(j-1) + k-1;
	  fscanf (fp,"%f ",p); 
	}
    for(k = 1; k <= nz; k++)
      for(j = 1; j <= ny; j++)
	for(i = 1; i <= nx; i++){
	  p = yf + nyz*(i-1) + nz*(j-1) + k-1;
	  fscanf (fp,"%f ",p); 
	}
    for(k = 1; k <= nz; k++)
      for(j = 1; j <= ny; j++)
	for(i = 1; i <= nx; i++){
	  p = zf + nyz*(i-1) + nz*(j-1) + k-1;
	  fscanf (fp,"%f ",p); 
	}
    fscanf (fp,"\n"); 
  printf ("Grid file read from NASA format file %s \n", name); 
  }
  
  /* PHOENICS file format */
  else{
    fp = fopen(name,"r");
    fscanf (fp,"%5i%5i%5i\n",&nx, &ny, &nz); 
    block_mem();
    for(k = 1; k <= nz; k++){
      kount= 0;
      for(i = 1; i <= nx; i++){
	for(j = 1; j <= ny; j++){
	  kount++;
	  p = xf + nyz*(i-1) + nz*(j-1) + k-1;
	  fscanf (fp," %e",p);
	  if (kount >= 5){
	    kount = 0;
	    fscanf (fp,"\n"); 
	  }
	}
      }
      if (kount > 0) fscanf (fp,"\n"); 
      kount= 0;
      for(i = 1; i <= nx; i++){
	for(j = 1; j <= ny; j++){
	  kount++;
	  p = yf + nyz*(i-1) + nz*(j-1) + k-1;
	  fscanf (fp," %e",p);
	  if (kount >= 5){
	    kount = 0;
	    fscanf (fp,"\n"); 
	  }
	}
      }
      if (kount > 0) fscanf (fp,"\n"); 
      kount= 0;
      for(i = 1; i <= nx; i++){
	for(j = 1; j <= ny; j++){
	  kount++;
	  p = zf + nyz*(i-1) + nz*(j-1) + k-1;
	  fscanf (fp," %e",p);
	  if (kount >= 5){
	    kount = 0;
	    fscanf (fp,"\n"); 
	  }
	}
      }
    fscanf (fp,"\n"); 
    }
    printf ("Grid file read from PHOENICS format file %s \n", name); 
    printf ("nx = %i, ny = %i, nz = %i\n",nx,ny,nz); 
  }  
  fclose(fp);
  return;
}

write_grid(char *name, char form)
{
#include "grid.h"
  int i, j, k, kount;
  float *p;
  FILE *fp, *fopen();
  /* NASA file format */
  if (form == 'N'){
    fp = fopen(name,"w");
    fprintf (fp,"%i %i %i \n",nx, ny, nz); 
    for(k = 1; k <= nz; k++)
      for(j = 1; j <= ny; j++)
	for(i = 1; i <= nx; i++){
	  p = xf + nyz*(i-1) + nz*(j-1) + k-1;
	  fprintf (fp,"%f ",*p); 
	}
    for(k = 1; k <= nz; k++)
      for(j = 1; j <= ny; j++)
	for(i = 1; i <= nx; i++){
	  p = yf + nyz*(i-1) + nz*(j-1) + k-1;
	  fprintf (fp,"%f ",*p); 
	}
    for(k = 1; k <= nz; k++)
      for(j = 1; j <= ny; j++)
	for(i = 1; i <= nx; i++){
	  p = zf + nyz*(i-1) + nz*(j-1) + k-1;
	  fprintf (fp,"%f ",*p); 
	}
    fprintf (fp,"\n"); 
  printf ("Grid file written to NASA format file %s \n", name); 
  }
  
  /* PHOENICS file format */
  else{
    fp = fopen(name,"w");
    fprintf (fp,"%5i%5i%5i\n",nx, ny, nz); 
    for(k = 1; k <= nz; k++){
      kount= 0;
      for(i = 1; i <= nx; i++){
	for(j = 1; j <= ny; j++){
	  kount++;
	  p = xf + nyz*(i-1) + nz*(j-1) + k-1;
	  if (*p >= 0.) fprintf (fp," %-12.6e",*p);
	  if (*p < 0.) fprintf (fp,"%-11.6e",*p);
	  if (kount >= 5){
	    kount = 0;
	    fprintf (fp,"\n"); 
	  }
	}
      }
      if (kount > 0) fprintf (fp,"\n"); 
      kount= 0;
      for(i = 1; i <= nx; i++){
	for(j = 1; j <= ny; j++){
	  kount++;
	  p = yf + nyz*(i-1) + nz*(j-1) + k-1;
	  if (*p >= 0.) fprintf (fp," %-12.6e",*p);
	  if (*p < 0.) fprintf (fp,"%-11.6e",*p);
	  if (kount >= 5){
	    kount = 0;
	    fprintf (fp,"\n"); 
	  }
	}
      }
      if (kount > 0) fprintf (fp,"\n"); 
      kount= 0;
      for(i = 1; i <= nx; i++){
	for(j = 1; j <= ny; j++){
	  kount++;
	  p = zf + nyz*(i-1) + nz*(j-1) + k-1;
	  if (*p >= 0.) fprintf (fp," %-12.6e",*p);
	  if (*p < 0.) fprintf (fp,"%-11.6e",*p);
	  if (kount >= 5){
	    kount = 0;
	    fprintf (fp,"\n"); 
	  }
	}
      }
    fprintf (fp,"\n"); 
    }
  printf ("Grid file written to PHOENICS format file %s \n", name); 
  }  
  fclose(fp);
  return;
}

write_source(q1,q2,q3,q4,q5)
  float *q1, *q2, *q3, *q4, *q5;
{
#include "grid.h"
  float fsmach=0., alph=0., re=0., time=0.;
  int i, j, k;
  float *p;
  FILE *fp, *fopen();
  fp = fopen("source.fmt","w");
  fprintf (fp,"%i %i %i \n",nx, ny, nz); 
  fprintf (fp,"%f %f %f %f \n",fsmach, alph, re, time); 

  for(k = 1; k <= nz; k++)
    for(j = 1; j <= ny; j++)
      for(i = 1; i <= nx; i++){
	p = q1 + nyz*(i-1) + nz*(j-1) + k-1;
	fprintf (fp,"%f ",*p); 
      }
  for(k = 1; k <= nz; k++)
    for(j = 1; j <= ny; j++)
      for(i = 1; i <= nx; i++){
	p = q2 + nyz*(i-1) + nz*(j-1) + k-1;
	fprintf (fp,"%f ",*p); 
      }
  for(k = 1; k <= nz; k++)
    for(j = 1; j <= ny; j++)
      for(i = 1; i <= nx; i++){
	p = q3 + nyz*(i-1) + nz*(j-1) + k-1;
	fprintf (fp,"%f ",*p); 
      }
  for(k = 1; k <= nz; k++)
    for(j = 1; j <= ny; j++)
      for(i = 1; i <= nx; i++){
	p = q4 + nyz*(i-1) + nz*(j-1) + k-1;
	fprintf (fp,"%f ",*p); 
      }
  for(k = 1; k <= nz; k++)
    for(j = 1; j <= ny; j++)
      for(i = 1; i <= nx; i++){
	p = q5 + nyz*(i-1) + nz*(j-1) + k-1;
	fprintf (fp,"%f ",*p); 
      }
  fprintf (fp,"\n"); 
  fclose(fp);
  printf ("Source file grid.fmt closed \n\n\n"); 
  return;
}

read_script()
{
#include "grid.h"
  int i, j, k;
  float *p;
  FILE *fp, *fopen();
  fp = fopen("grid.io","r");
  fscanf (fp,"nx=%i ny=%i nz=%i\n",&nx,&ny,&nz); 
  fscanf (fp,"P=%f Q=%f R=%f\n",&P,&Q,&R); 
  fscanf (fp,"bx=%f by=%f bz=%f\n",&bx,&by,&bz); 
  fscanf (fp,"liter=%i lsweep=%i\n",&liter,&lsweep); 
  fscanf (fp,"alpha=%f aF=%f\n",&alpha,&aF); 
  fclose(fp);
  printf ("Script file grid.io read \n\n\n"); 
  printf ("nx=%i ny=%i nz=%i\n",nx,ny,nz); 
  printf ("P=%6.3f Q=%6.3f R=%6.3f\n",P,Q,R); 
  printf ("bx=%6.3f by=%6.3f bz=%6.3f\n",bx,by,bz); 
  printf ("liter=%i lsweep=%i\n",liter,lsweep); 
  printf ("alpha=%6.3f aF=%6.3f\n",alpha,aF); 
  return;
}

write_script()
{
#include "grid.h"
  int i, j, k;
  float *p;
  FILE *fp, *fopen();
  fp = fopen("grid.io","w");
  fprintf (fp,"nx=%i ny=%i nz=%i\n",nx,ny,nz); 
  fprintf (fp,"P=%6.3f Q=%6.3f R=%6.3f\n",P,Q,R); 
  fprintf (fp,"bx=%6.3f by=%6.3f bz=%6.3f\n",bx,by,bz); 
  fprintf (fp,"liter=%i lsweep=%i\n",liter,lsweep); 
  fprintf (fp,"alpha=%6.3f aF=%6.3f\n",alpha,aF); 
  fclose(fp);
  printf ("Script file grid.io written \n\n\n"); 
  printf ("nx=%i ny=%i nz=%i\n",nx,ny,nz); 
  printf ("P=%6.3f Q=%6.3f R=%6.3f\n",P,Q,R); 
  printf ("bx=%6.3f by=%6.3f bz=%6.3f\n",bx,by,bz); 
  printf ("liter=%f lsweep=%f\n",liter,lsweep); 
  printf ("alpha=%6.3f aF=%6.3f\n",alpha,aF); 
  return;
}

patch(ix1,iy1,iz1,ix2,iy2,iz2)
     int ix1, iy1, iz1, ix2, iy2, iz2;
{
#include "grid.h"
  ixf = ix1;
  iyf = iy1;
  izf = iz1;
  ixl = ix2;
  iyl = iy2;
  izl = iz2;
  return;
}

