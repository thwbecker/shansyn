/* part of the shansyn spherical harmonics package, see COPYRIGHT for license */
/*

  cubic spline interpolation

  written for shansyn in 2026, replaces the Numerical Recipes based
  spline() and splint(); the tridiagonal system is solved with LAPACK

*/
#include "shansyn.h"

/* LAPACK: solution of a general tridiagonal system */
extern void dgtsv_(int *, int *, double *, double *, double *, double *,
		   int *, int *);

#define SPLINE_NATURAL 0.99e30

/*
  second derivatives y2[0...n-1] of the cubic spline through x[i],
  y[i], i = 0...n-1, with x increasing. yp1 and ypn are the first
  derivatives at the ends; if they are >= 0.99e30, the second
  derivative is zero there (natural spline).
*/
void spline(COMP_PRECISION *x, COMP_PRECISION *y, int n,
	    COMP_PRECISION yp1, COMP_PRECISION ypn, COMP_PRECISION *y2)
{
  int i,nrhs,info;
  COMP_PRECISION *dl,*d,*du,h0,h1;
  if(n < 2){
    fprintf(stderr,"spline: need at least two points\n");
    exit(-1);
  }
  dl = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*(n-1));
  du = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*(n-1));
  d  = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*n);
  if(!dl || !du || !d)
    MEMERROR;
  /* first row */
  h0 = x[1] - x[0];
  if(yp1 >= SPLINE_NATURAL){
    d[0] = 1.0;
    du[0] = 0.0;
    y2[0] = 0.0;
  }else{
    d[0] = 2.0*h0;
    du[0] = h0;
    y2[0] = 6.0*((y[1] - y[0])/h0 - yp1);
  }
  /* interior rows: h_{i-1} y2_{i-1} + 2 (h_{i-1} + h_i) y2_i + h_i y2_{i+1} = rhs */
  for(i=1;i < n-1;i++){
    h0 = x[i] - x[i-1];
    h1 = x[i+1] - x[i];
    dl[i-1] = h0;
    d[i] = 2.0*(h0 + h1);
    du[i] = h1;
    y2[i] = 6.0*((y[i+1] - y[i])/h1 - (y[i] - y[i-1])/h0);
  }
  /* last row */
  h0 = x[n-1] - x[n-2];
  if(ypn >= SPLINE_NATURAL){
    dl[n-2] = 0.0;
    d[n-1] = 1.0;
    y2[n-1] = 0.0;
  }else{
    dl[n-2] = h0;
    d[n-1] = 2.0*h0;
    y2[n-1] = 6.0*(ypn - (y[n-1] - y[n-2])/h0);
  }
  nrhs = 1;
  dgtsv_(&n,&nrhs,dl,d,du,y2,&n,&info);
  if(info != 0){
    fprintf(stderr,"spline: LAPACK dgtsv error %i\n",info);
    exit(-1);
  }
  free(dl);
  free(d);
  free(du);
}

/*
  value *y at x of the cubic spline through xa[i], ya[i], i =
  0...n-1, with the second derivatives y2a from spline(); the
  interval is found by bisection
*/
void splint(COMP_PRECISION *xa, COMP_PRECISION *ya, COMP_PRECISION *y2a,
	    int n, COMP_PRECISION x, DATA_PRECISION *y)
{
  int lo,hi,mid;
  COMP_PRECISION h,a,b;
  lo = 0;
  hi = n - 1;
  while(hi - lo > 1){
    mid = (hi + lo)/2;
    if(xa[mid] > x)
      hi = mid;
    else
      lo = mid;
  }
  h = xa[hi] - xa[lo];
  if(h == 0.0){
    fprintf(stderr,"splint: identical x values\n");
    exit(-1);
  }
  a = (xa[hi] - x)/h;
  b = (x - xa[lo])/h;
  *y = (DATA_PRECISION)(a*ya[lo] + b*ya[hi] +
			((a*a*a - a)*y2a[lo] + (b*b*b - b)*y2a[hi])*h*h/6.0);
}
#undef SPLINE_NATURAL
