/* part of the shansyn spherical harmonics package, see COPYRIGHT for license */
/*

  Gauss-Legendre quadrature points and weights

  written for shansyn in 2026, replaces the Numerical Recipes gauleg
  based gauleg_orig()

*/
#include "shansyn.h"

#define GAUSS_LEGENDRE_EPS 1.0e-15
#define GAUSS_LEGENDRE_MAXIT 100

/*
  Legendre polynomial P_n(z) and its derivative, from the three term
  recurrence (k+1) P_{k+1} = (2k+1) z P_k - k P_{k-1}
*/
void legendre_pn(int n, COMP_PRECISION z, COMP_PRECISION *pn,
		 COMP_PRECISION *dpn)
{
  int k;
  COMP_PRECISION p0,p1,p2;
  p0 = 1.0;
  p1 = z;
  if(n == 0){
    *pn = 1.0;
    *dpn = 0.0;
    return;
  }
  for(k=1;k < n;k++){
    p2 = ((COMP_PRECISION)(2*k+1)*z*p1 - (COMP_PRECISION)k*p0)/(COMP_PRECISION)(k+1);
    p0 = p1;
    p1 = p2;
  }
  *pn = p1;
  /* P_n' = n (z P_n - P_{n-1})/(z^2 - 1) */
  *dpn = (COMP_PRECISION)n*(z*p1 - p0)/((z - 1.0)*(z + 1.0));
}

/*
  points x[0...n-1] and weights w[0...n-1] of the n point
  Gauss-Legendre rule for the interval x1...x2. The points are the
  roots z of P_n, found by Newton's method from the first guesses
  cos(pi (i+3/4)/(n+1/2)), and the weights are 2/((1-z^2) P_n'(z)^2),
  with P_n' evaluated at the final root; both are scaled to x1...x2.
  The points are ordered from x1 to x2.
*/
void gauss_legendre(COMP_PRECISION x1, COMP_PRECISION x2,
		    COMP_PRECISION *x, COMP_PRECISION *w, int n)
{
  int i,it,nhalf;
  COMP_PRECISION z,dz,pn,dpn,xm,xl;
  xm = 0.5*(x2 + x1);
  xl = 0.5*(x2 - x1);
  nhalf = (n + 1)/2;
  for(i=0;i < nhalf;i++){
    z = cos(PI*((COMP_PRECISION)i + 0.75)/((COMP_PRECISION)n + 0.5));
    it = 0;
    do{
      legendre_pn(n,z,&pn,&dpn);
      dz = pn/dpn;
      z -= dz;
      it++;
    }while((fabs(dz) > GAUSS_LEGENDRE_EPS) && (it < GAUSS_LEGENDRE_MAXIT));
    legendre_pn(n,z,&pn,&dpn);
    x[i] = xm - xl*z;
    x[n-1-i] = xm + xl*z;
    w[i] = 2.0*xl/(((1.0 - z)*(1.0 + z))*dpn*dpn);
    w[n-1-i] = w[i];
  }
}
#undef GAUSS_LEGENDRE_EPS
#undef GAUSS_LEGENDRE_MAXIT
