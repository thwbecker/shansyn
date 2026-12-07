/* part of the shansyn spherical harmonics package, see COPYRIGHT for license */
/* $Id: plotlegendre.c,v 1.7 2001/05/19 15:51:57 becker Exp becker $ */
#include "shansyn.h"
/*
  
  driver routine for various Legendre function implementations
  main purpose is visualization and benchmarking

  
*/

void gauleg_orig(COMP_PRECISION ,COMP_PRECISION ,
		COMP_PRECISION *,COMP_PRECISION *,
		int );
#define PLG_OUTPUT_FORMAT "%22.15e %22.15e\n"
/* above this size (MB), the full Legendre table is not computed and
   single functions are evaluated instead */
#define PLG_TABLE_MB_MAX 500.0

int main(int argc, char *argv[] )
{
  COMP_PRECISION *y, *p,fac,*abscissas,*weights,z,*dptheta,dummy,dz,table_mb;
  int lmax,l,m,i,j,nlat,lmsize,form;
  switch(argc){
  case 5:{
    sscanf(argv[1],"%i",&l);
    sscanf(argv[2],"%i",&m);
    sscanf(argv[3],"%i",&nlat); 
    sscanf(argv[4],"%i",&form);
    break;
  }case 4:{
    sscanf(argv[1],"%i",&l);
    sscanf(argv[2],"%i",&m);
    sscanf(argv[3],"%i",&nlat);
    form=0;
    break;
  }
  case 3:{
    sscanf(argv[1],"%i",&l);
    sscanf(argv[2],"%i",&m);
    nlat=101;form=0;
    break;
  }
  default:{
    fprintf(stderr,"%s l m [n, 100] [form, 0]\n",argv[0]);
    fprintf(stderr,"\t prints associated Legendre function X_l^m (cos(theta))\n");
    fprintf(stderr,"\t at n evenly spaced points from -1 <= cos(theta) <= 1\n");
    fprintf(stderr,"\t output is in the format\n\n");
    fprintf(stderr,"\t cos(theta) X_l^m\n\n");
    fprintf(stderr,"\t form: 0 for physical normalization, X_l^m as in Dahlen and Tromp\n");
    fprintf(stderr,"\t       1 for geodetical normalization\n");
    fprintf(stderr,"\t       2 for Gauss quadrature points with weights\n");
    fprintf(stderr,"\t       3 for physical normalization, single points\n");
    fprintf(stderr,"\t       4 dP_l^m/d (ArcCos(x)), first derivatives\n");
    fprintf(stderr,"\t       5 physical normalization at n evenly spaced colatitudes,\n");
    fprintf(stderr,"\t         output is colatitude (degrees) X_l^m\n");
    fprintf(stderr,"\t       6 check with l+1 point Gauss-Legendre quadrature (exact for\n");
    fprintf(stderr,"\t         these products), output is\n");
    fprintf(stderr,"\t         l m 2pi int X_lm^2 dx - 1   2pi int X_lm X_l-1,m dx\n");
    exit(-1);
  }}
  if(m > l || m < 0 || l < 0){
    fprintf(stderr,"%s: l=%i and m=%i is nonsense\n",argv[0],l,m);
    exit(-1);
  }
  if(nlat<2){
    nlat=2;
    fprintf(stderr,"%s: increasing nlat to %i\n",argv[0],nlat);
  }
  lmax=l;
  lmsize= (int)((((float)lmax)+1.0)*(((float)lmax)+2)/2.0);
  if(form == 5){
    legendre_colatitude_profile(l,m,nlat);
    return 0;
  }
  if(form == 6){
    legendre_quadrature_check(l,m);
    return 0;
  }
  if(form == 1){
    fac  = pow(-1.0,(COMP_PRECISION)m);
    fac *= TWO_SQRT_PI;
    if(m != 0)
      fac *= sqrt(2.0);
  }else{
    fac = 1.0;
  }
  if(form == 2){
    fprintf(stderr,"%s: Assoc. Legendre Pol_{%i}^{%i}, Gauss quad. points\n",argv[0],l,m);
    if(((abscissas=(COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*(lmax+1)))==NULL)||
       ((weights=(COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*(lmax+1)))==NULL)){
      fprintf(stderr,"%s: memerror for Gauss\n",argv[0]);exit(-1);}
    gauleg_orig(1.0,-1.0,abscissas-1,weights-1,lmax+1);
    for(i=0;i<lmax+1;i++)
      fprintf(stdout,PLG_OUTPUT_FORMAT,*(abscissas+i),*(weights+i));
  }else{
    if(form != 3){
      y=(COMP_PRECISION *)calloc(sizeof(COMP_PRECISION),nlat);
      /* y coordinate */
      if((y=(COMP_PRECISION *)calloc(nlat,sizeof(COMP_PRECISION)))==NULL)
	{fprintf(stderr,"memerror\n");exit(-1);};
      j=nlat-1;
      for(i=0;i<nlat;i++)
	*(y+i)=-1.0+(COMP_PRECISION)i/(COMP_PRECISION)j*2.0;
      
      /*
	 the full table holds all l' <= l, m' <= l' at all points;
	 for large l, evaluate the single function instead
      */
      table_mb = (COMP_PRECISION)lmsize * (COMP_PRECISION)nlat *
	(COMP_PRECISION)sizeof(COMP_PRECISION)/ONE_MEGABYTE;
      p = NULL;
      if(table_mb <= PLG_TABLE_MB_MAX)
	p = (COMP_PRECISION *)calloc(lmsize*nlat,sizeof(COMP_PRECISION));
      if(p == NULL){
	fprintf(stderr,"%s: switching to single function mode\n",argv[0]);
	if(form == 4){
	  fprintf(stderr,"%s: will only calculate derivatives for Legendre table\n",argv[0]);
	  exit(-1);
	}
	for(j=0;j < nlat;j++)
	  fprintf(stdout,PLG_OUTPUT_FORMAT,y[j],fac*slgndr(l,m,y[j]));
	return 0;
      }else{
	plgndr(y,nlat,p,lmax);
	if(form == 4){
	  fprintf(stderr,"%s: calculating derivatives, dP_lm/d theta, for l=%i m=%i\n",argv[0],l,m);
	  if((dptheta=(COMP_PRECISION *)calloc(lmsize*nlat,sizeof(COMP_PRECISION)))==NULL){
	    fprintf(stderr,"%s: not enough memory for second table for dP/dtheta\n",argv[0]);
	    exit(-1);
	  }
	  pdtheta_lgndr(y,nlat,p,dptheta,lmax,&dummy,0);
	  for(j=0;j<nlat;j++)
	    fprintf(stdout,PLG_OUTPUT_FORMAT,*(y+j),DPTHETA(l, m, j));
	  return 0;
	}
      }
      if(form == 1)
	fprintf(stderr,"%s: Assoc. Legendre Pol_{%i}^{%i}, geodetic convention\n",argv[0],l,m);
      else
	fprintf(stderr,"%s: Assoc. Legendre Pol_{%i}^{%i}, physical convention\n",argv[0],l,m);
      for(j=0;j<nlat;j++)
	fprintf(stdout,PLG_OUTPUT_FORMAT,*(y+j),fac*P(l, m, j));
    }else{
      fprintf(stderr,"%s: Assoc. Legendre Pol_{%i}^{%i}, physical convention\n",argv[0],l,m);
      dz=2.0/(COMP_PRECISION)(nlat-1);
      for(z= -1.0;z <= 1.0+1.0e-14;z += dz)
	fprintf(stdout,PLG_OUTPUT_FORMAT,z, slgndr(l,m,z));
    }
  } 
  return 0;
}

/*
  X_lm at n evenly spaced colatitudes from 0 to 180 degrees, single
  function evaluation (memory and cost O(n l))
*/
void legendre_colatitude_profile(int l, int m, int n)
{
  int i;
  COMP_PRECISION theta,dtheta;
  dtheta = 180.0/(COMP_PRECISION)(n-1);
  for(i=0;i < n;i++){
    theta = (COMP_PRECISION)i * dtheta;
    fprintf(stdout,PLG_OUTPUT_FORMAT,theta,slgndr(l,m,cos(DEG2RAD(theta))));
  }
}

/*
  normalization and orthogonality check with an l+1 point
  Gauss-Legendre quadrature, which is exact for polynomials up to
  degree 2l+1 in x = cos(theta), and therefore for X_lm^2 and
  X_lm X_l-1,m

  writes l m 2pi int X_lm^2 dx - 1   2pi int X_lm X_l-1,m dx

  both should be zero up to rounding
*/
void legendre_quadrature_check(int l, int m)
{
  int i,n;
  COMP_PRECISION *x,*w,norm,overlap,xlm,xlm1;
  n = l + 1;
  x = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*n);
  w = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*n);
  if(!x || !w)
    MEMERROR;
  gauleg_orig(-1.0,1.0,x-1,w-1,n);
  norm = overlap = 0.0;
  for(i=0;i < n;i++){
    xlm = slgndr(l,m,x[i]);
    norm += w[i] * xlm * xlm;
    if(l-1 >= m){
      xlm1 = slgndr(l-1,m,x[i]);
      overlap += w[i] * xlm * xlm1;
    }
  }
  fprintf(stdout,"%i %i %22.15e %22.15e\n",l,m,TWOPI*norm-1.0,TWOPI*overlap);
  free(x);
  free(w);
}
