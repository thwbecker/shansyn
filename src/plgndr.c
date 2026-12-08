/* part of the shansyn spherical harmonics package, see COPYRIGHT for license */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <limits.h>
#include "shansyn.h"
/* 
   this source file holds all Legendre funciton routines,
   some are very specialized and operate on blocks of 
   data or include Gauss integration weights

   part of shana and shsyn

   (C) Thorsten Becker, thwbecker@post.harvard.edu


   Calculate associated Legendre polynomials of max order 
   lmax for vector x. Recursion formula modified from, e.g., 
   Numerical Recipes. Normalization follows, 
   e.g., Dahlen and Tromp, for fully normalized, physics 
   convention (integral over unit sphere = 1).
   
   X_l^m = ( (2l+1)/4/pi (l-m)!/(l+m)! )^0.5 P'_l^m 
   P'_l^m = (-1)^m * (1-z^2)^{m/2} d^m/dz^m P_l(z)
   P_l(z)= 1 / 2^l / l! d^l/dz^l (z^2-1)^l 

   Routine calculates and stores all functions in P, 
   intended to be called once.
*/

/* 1/(2*sqrt(pi)) */
#define NORM_FAC_FOR_ALL_M 0.28209479177387814347403972578039

/* 
   Legendre functions 
*/

/*
  
  routine to create a whole array P(l,m,j) that holds
  the Legendre function of order l,m for the j-th point
  in latitudinal (y) direction

  y is given as cos(theta)

*/

/*
  exponent step for the extended range scaling, see plgndr()
*/
#define PLG_EXP 480

/*
  recursion coefficients, cached for the lmax of the last call so
  that repeated calls (e.g. one latitude ring at a time) do not
  recompute the square roots
*/
static int plg_lmax_cached = -1;
static COMP_PRECISION *plg_f1 = NULL, *plg_f2 = NULL, *plg_cmm = NULL, *plg_cmp1 = NULL;

/*
  compute and cache the recursion coefficients of plgndr() for
  lmax, unless they are cached for that lmax already
*/
void plgndr_init_coeff(int lmax)
{
  int l,m,lmsize,twol,lpm,lmm,ip;
  COMP_PRECISION fact1,fact2;
  if(lmax == plg_lmax_cached)
    return;
  lmsize = (lmax+1)*(lmax+2)/2;
  free(plg_f1);
  free(plg_f2);
  free(plg_cmm);
  free(plg_cmp1);
  plg_f1   = (COMP_PRECISION *)calloc(lmsize,sizeof(COMP_PRECISION));
  plg_f2   = (COMP_PRECISION *)calloc(lmsize,sizeof(COMP_PRECISION));
  plg_cmm  = (COMP_PRECISION *)calloc(lmax+1,sizeof(COMP_PRECISION));
  plg_cmp1 = (COMP_PRECISION *)calloc(lmax+1,sizeof(COMP_PRECISION));
  if(!plg_f1 || !plg_f2 || !plg_cmm || !plg_cmp1)
    MEMERROR;
  plg_cmm[0] = 1.0;
  for(m=0;m <= lmax;m++){
    /* P_mm = - sin(theta) sqrt((2m+1)/(2m)) P_{m-1,m-1} */
    if(m > 0)
      plg_cmm[m] = sqrt(((COMP_PRECISION)(2*m+1))/((COMP_PRECISION)(2*m)));
    /* P_{m+1,m} = cos(theta) sqrt(2m+3) P_mm */
    plg_cmp1[m] = sqrt((COMP_PRECISION)(3+2*m));
    for(l=m+2,twol=2*m+4;l <= lmax;l++,twol += 2){
      lpm = l+m;
      lmm = l-m;
      ip = POSLM(l,m);
      /* Sqrt((-1 + 4*Power(L,2))/(Power(L,2) - Power(M,2))) */
      fact1  = (COMP_PRECISION)(twol+1)*(COMP_PRECISION)(twol-1);
      fact1 /= (COMP_PRECISION)lpm*(COMP_PRECISION)lmm;
      plg_f1[ip] = sqrt(fact1);
      /* Sqrt(((1 + 2*L)*(-1 + L - M)*(-1 + L + M))/((-3 + 2*L)*(L - M)*(L + M))) */
      fact2  = ((COMP_PRECISION)(twol+1)*(COMP_PRECISION)(lmm-1)*(COMP_PRECISION)(lpm-1));
      fact2 /= ((COMP_PRECISION)(twol-3)*(COMP_PRECISION)(lmm)*(COMP_PRECISION)(lpm));
      plg_f2[ip] = sqrt(fact2);
    }
  }
  plg_lmax_cached = lmax;
}

/*

  routine to create a whole array P(l,m,j) that holds
  the Legendre function of order l,m for the j-th point
  in latitudinal (y) direction

  y is given as cos(theta)

  P_mm = (-1)^m sin(theta)^m * ... underflows in double precision
  for large m away from the equator, which made the standard
  recursion fail for l larger than about 1850. Here, P_mm and the
  recursion in l are carried with a separate power of two exponent
  e (value = s * 2^e) until the values are representable again.

*/
void  plgndr(COMP_PRECISION *y, int nlat,
	     COMP_PRECISION *p, int lmax)
{
  COMP_PRECISION som,yj,pmm,s0,s1,s2,big,small;
  int j,l,m,lmsize,e,epmm,ip;
  lmsize = (lmax+1)*(lmax+2)/2;
  plgndr_init_coeff(lmax);
  big   = ldexp(1.0, PLG_EXP);
  small = ldexp(1.0,-PLG_EXP);
  for(j=0;j < nlat;j++){  /* loop over all y */
    yj  = y[j];
    som = sqrt((1.0-yj)*(1.0+yj)); /* |sin(theta)| */
    pmm  = NORM_FAC_FOR_ALL_M;
    epmm = 0;
    for(m=0;m <= lmax;m++){ /* loop over all m */
      /* P m m, scaled as pmm * 2^epmm */
      if(m > 0){
	pmm *= -som * plg_cmm[m];
	if((pmm != 0.0) && (fabs(pmm) < small)){
	  pmm  *= big;
	  epmm -= PLG_EXP;
	}
      }
      e = epmm;
      s0 = pmm;
      P(m,m,j) = (e == 0)?(s0):(ldexp(s0,e));
      if(m == lmax)
	continue;
      /* P m+1 m */
      s1 = yj * plg_cmp1[m] * s0;
      P(m+1,m,j) = (e == 0)?(s1):(ldexp(s1,e));
      /*
	the rest, i.e. P l m up to P lmax m from stable recurrence
	formula P_l^m= fact1 * x * P_{l-1}^m - fact2 * P_{l-2}^m
      */
      for(l=m+2;l <= lmax;l++){
	ip = POSLM(l,m);
	s2  = (yj * plg_f1[ip] * s1);
	s2 -= (     plg_f2[ip] * s0);
	if((e < 0) && (fabs(s2) > big)){
	  /* values are getting representable, scale back */
	  s2 *= small;
	  s1 *= small;
	  e  += PLG_EXP;
	}
	P(l,m,j) = (e == 0)?(s2):(ldexp(s2,e));
	s0 = s1;
	s1 = s2;
      }
    }
  }
}
/*

  same as above but we calculate the Legendre functions
  at the actual Gauss integration abcissae values
  also include the weighting factor for Gaussian quadrature
  
  nr_gauss_pts should be set to lmax+1

  the abscissae values are output to absc(0...nr_gauss_pts-1)

*/
void  plgndr_g(COMP_PRECISION *p, int lmax,
	       int nr_gauss_pts,
	       COMP_PRECISION *absc)
{
  COMP_PRECISION *w;
  int i,l,m,lmsize;
  lmsize= (int)((((COMP_PRECISION)lmax)+1.0)*
		(((COMP_PRECISION)lmax)+2)/2.0);
  if((w=(COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*nr_gauss_pts))
     ==NULL){
    fprintf(stderr,"memerror in plgndr_g for w\n");
    exit(-1);
  }
  // obtain abscissae values
  // call numerical recipes style, with shifted index
  gauleg_orig(-1.0,1.0,absc-1,w-1,nr_gauss_pts);
  // get Legendre functions at the Gauss points
  plgndr(absc, nr_gauss_pts,p,lmax);
  // scale with weight
  for(i=0;i<nr_gauss_pts;i++)
    for(l=0;l<=lmax;l++)
      for(m=0;m<=l;m++)
	P(l,m,i) *= w[i];
  free(w);
}

/* 
   this version takes a twodimensional array of 
   coordinates and uses the second
   for the y WHILE THE COSINE HAS TO BE TAKEN HERE 
   (special case of plgndr)

   y is given as a 2D array with phi, theta
*/

void  plgndr2(DATA_PRECISION *y, int nlat, COMP_PRECISION *p, int lmax)
{ 
  COMP_PRECISION *x;
  int j;
  x = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*nlat);
  if(!x)
    MEMERROR;
  for(j=0;j < nlat;j++)
    x[j] = cos((COMP_PRECISION)y[j*2+1]);
  plgndr(x,nlat,p,lmax);
  free(x);
}
/*

  routine calculates single value of legendre function
  of order l,m at point x

*/

COMP_PRECISION slgndr(int l,int m, COMP_PRECISION x)
{
  COMP_PRECISION pll,pmm,pmmp1,som,fact1,fact2,big,small;
  int i,ll,twol,lpm,lmm,e;
#ifdef DEBUG
  if (m < 0 || m > l || fabs(x) > 1.0){
    fprintf(stderr,"slgndr: bad arguments");
    exit(-1);
  }
#endif
  big   = ldexp(1.0, PLG_EXP);
  small = ldexp(1.0,-PLG_EXP);
  e = 0;			/* values are s * 2^e, see plgndr */
  pmm = NORM_FAC_FOR_ALL_M;
  if (m > 0) {
    som = sqrt((1.0-x)*(1.0+x));
    for(i=1;i <= m;i++){
      pmm *= -som * sqrt(((COMP_PRECISION)(2*i+1))/((COMP_PRECISION)(2*i)));
      if((pmm != 0.0) && (fabs(pmm) < small)){
	pmm *= big;
	e   -= PLG_EXP;
      }
    }
  }
  if (l == m)
    return ldexp(pmm,e);
  pmmp1 = x*sqrt((COMP_PRECISION)(3+2*m))*pmm;
  if (l == (m+1))
    return ldexp(pmmp1,e);
  pll = 0.0;
  for (ll=m+2,twol=2*m+4;ll <= l;ll++,twol += 2) {
    lpm = ll+m;
    lmm = ll-m;
    fact1  = (COMP_PRECISION)(twol+1)*(COMP_PRECISION)(twol-1);
    fact1 /= (COMP_PRECISION)lpm*(COMP_PRECISION)lmm;
    fact1  = sqrt(fact1);
    fact2  = ((COMP_PRECISION)(twol+1)*(COMP_PRECISION)(lmm-1)*(COMP_PRECISION)(lpm-1));
    fact2 /= ((COMP_PRECISION)(twol-3)*(COMP_PRECISION)(lmm)*(COMP_PRECISION)(lpm));
    fact2  = sqrt(fact2);
    pll  = (x * fact1 * pmmp1);
    pll -= (    fact2 * pmm  );
    if((e < 0) && (fabs(pll) > big)){
      pll   *= small;
      pmmp1 *= small;
      e     += PLG_EXP;
    }
    pmm   = pmmp1;
    pmmp1 = pll;
  }
  return ldexp(pll,e);
}
/* 
   calculate the derivative factors for the Legendre 
   functions 
   
   sort of, since we are really calculating

   d X_lm / d theta where 

   X_lm = NormFac(l,m) P_lm(cos(theta))

   as in B.58 of Dahlen and Tromp

   therefore, P_lm=X_lm/NormFac(l,m) and dP_lm(\mu)/d \mu = 
   - 1/(NormFac(l,m) *sin(theta)) d X_lm(theta)/dtheta
   
   if calc_second is set, calculate second derivatives

   y is given as cos(theta)

*/
/*

  this is not well tested

  - we want a more elegant way to deal with y= +/-1 arguments
  
  - stability of this routine has to be established

*/


void  pdtheta_lgndr(COMP_PRECISION *y, int nlat, COMP_PRECISION *p, 
		    COMP_PRECISION *dptheta, int lmax, 
		    COMP_PRECISION *dp2theta,int calc_second)
{
  COMP_PRECISION fact1,fact2,*trigf;
  int l,j,m,lmsize,twol,lmm,lpm;
  lmsize= (int)((((COMP_PRECISION)lmax)+1.0)*(((COMP_PRECISION)lmax)+2)/2.0);
  if(calc_second){
    /* second derivatives were never implemented for lmax >= 2,
       and no program requests them */
    fprintf(stderr,"pdtheta_lgndr: second derivatives are not implemented\n");
    exit(-1);
  }
  trigf=(COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*nlat);
  if(!trigf)
    MEMERROR;
  for(j=0;j<nlat;j++){
    trigf[j]=1.0-SQUARE(y[j]);
    if(trigf[j] <= EPS_COMP_PREC)
      trigf[j]=EPS_COMP_PREC;
    trigf[j]= 1.0/sqrt(trigf[j]);
    //fprintf(stderr,"%22.16e %22.16e \n",y[j],trigf[j]);
  }
  if(lmax < 2){
    for(j=0;j<nlat;j++){
      DPTHETA(0,0,j) = 0.0;
      if(lmax == 1){
	DPTHETA(1,0,j) =  -trigf[j] * ( SQRT_THREE * P(0,0,j) - y[j] * P(1,0,j));
	DPTHETA(1,1,j) =   trigf[j] * y[j] * P(1,1,j);
      }
    }
  }else{
    for(j=0;j<nlat;j++){  /* loop over all y */
      DPTHETA(0,0,j) = 0.0;
      DPTHETA(1,0,j) =  -trigf[j] * ( SQRT_THREE * P(0,0,j) - y[j] * P(1,0,j));
      DPTHETA(1,1,j) =   trigf[j] * y[j] * P(1,1,j);
      for(l=2,twol=4;
	  l<=lmax;
	  l++,twol += 2){ /* loop over all l for m=0 and m=l */
	/* 
	   for l 0 use  
	   dX_l0/dtheta= -l/sqrt(1-y^2) {sqrt((2l+1)(2l-1)) X_l-1,0 - y X_l,0}
	*/
	DPTHETA(l,0,j)  = sqrt(((COMP_PRECISION)(twol+1))/((COMP_PRECISION)(twol-1))) * P(l-1,0,j);
	DPTHETA(l,0,j) -= (y[j] * P(l,0,j));
	DPTHETA(l,0,j) *= -trigf[j] * ((COMP_PRECISION)l);
	/*

	  d X_ll /d theta = l cot(theta) X_ll 
	  = l X_ll y/sqrt(1-y^2)
	  from B.123
	*/
	DPTHETA(l,l,j) =  trigf[j] * y[j] * ((COMP_PRECISION)l) * P(l,l,j);
	/* 
	   l m  from B.120, which says
	   d X_lm/d theta = 1/2 sqrt((l-m)(l+m+1)) X_l,m+1 - 1/2 sqrt ((l+m)(l-m+1)) X_l, m-1
	*/
	for(m=1;m<l;m++){ /* loop over all m from 1 to lmax-1 */
	  lmm=l-m;
	  lpm=l+m;
	  fact1=sqrt((COMP_PRECISION)(lmm*(lpm+1)));
	  fact2=sqrt((COMP_PRECISION)(lpm*(lmm+1)));
	  DPTHETA(l,m,j)  = 0.5 * ( fact1 * P(l,m+1,j) - fact2 * P(l,m-1,j));
	}
#ifdef DEBUG
	/* check floating exceptions */
	for(m=0;m<=l;m++)
	  if(!finite(DPTHETA(l,m,j))){
	    fprintf(stderr,"pdtheta_lgndr: j: %i y: %g l: %i m: %i DP: %g Pmp1: %g Pmm1: %g \n",
		    j,y[j],l,m,DPTHETA(l,m,j),P(l,m+1,j),P(l,m-1,j));
	    exit(-1);
	  }
#endif
      }
    }
  }
  free(trigf);
}
