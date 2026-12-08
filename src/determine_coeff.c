/* part of the shansyn spherical harmonics package, see COPYRIGHT for license */
#include "shansyn.h"
/*

  determine coefficients for base function base_func
  with damping weights dfunc(i,n) where i the local mode
  (e.g, all unity, or 0 for i==0 (constant))

  c = coefficients [0...m-1]

  WARNING:
  
  y(x) is function given, y[0...ndata-1...ndata+2m-1] 

  (last 2m parameters set to zero for damping)

  x1, x2: limits of interval to be interpolated
  lamda: norm damping parameter, give in fractions of RMS
  omega: roughness damping
  size: output model size, length of c
  vr: variance reduction 1-misfit^2/length(y)^2


*/
#define FUNC(x1,x2,x3,x4,x5) ((*func)(x1,x2,x3,x4,x5))
#define DFUNC(i,j,k) ((*dfunc)(i,j,k))

/*
  coefficients c of m radial base functions (func) fitted to the
  ndata values y(x) in x1...x2, with norm (lambda) and roughness
  (omega) damping, by singular value decomposition; returns the
  model and data sizes and chi^2
*/
void determine_coeff(COMP_PRECISION *c,int m,
		     COMP_PRECISION *x,COMP_PRECISION *y, 
		     int ndata,
		     COMP_PRECISION x1, COMP_PRECISION x2,
		     COMP_PRECISION lambda,
		     COMP_PRECISION omega,
		     COMP_PRECISION *modelsize, 
		     COMP_PRECISION *datasize,
		     COMP_PRECISION *chi2,
		     COMP_PRECISION (*func)(COMP_PRECISION,
					    COMP_PRECISION,
					    COMP_PRECISION *,
					    int,
					    COMP_PRECISION),
		     COMP_PRECISION (*dfunc)(int,int,int))
						 
{
  COMP_PRECISION *a,tmp,rms;
  int i,j,k,ndatam,ndatamm;
  static int warned=0;
  if((ndata < m)&&(!warned)){
    fprintf(stderr,"determine_coeff: nr of data (%i) < order (%i)\n",
	    ndata,m);
    warned=1;
  } 
  if(ndata<1){
    fprintf(stderr,"determine_coeff: need at least one data point, n: %i\n",
	    ndata);
    exit(-1);
  }
  ndatam=ndata+m;// for norm
  ndatamm=ndatam+m;// and roughness
  a=(COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*m*ndatamm);
  if(!a)
    MEMERROR;
  // assemble matrix for least squares fit
  *datasize = 0.0;
  for(i=0;i<ndata;i++){
    for(j=0;j<m;j++){
      for(k=0;k<m;k++)
	c[k]=(k == j)?(1.0):(0.0);
      *(a+j*ndatamm+i) = FUNC(x1,x2,c,m,x[i]);
    }
    *datasize += y[i]*y[i];
  }
  rms= sqrt(*datasize/(COMP_PRECISION)ndata);
  // scale lambda and omega scaling factors to RMS of signal
  lambda *= rms;
  omega  *= rms;
  // norm damping
  for(k=0,i=ndata;i<ndatam;i++,k++)
    for(j=0;j<m;j++){
      *(a+j*ndatamm+i) = DFUNC(k,j,m)*lambda;
    }
  // roughness damping
  for(k=0,i=ndatam;i<ndatamm;i++,k++)
    for(j=0;j<m;j++){
      if(j == k)
	*(a+j*ndatamm+i) = omega*CHEBEV_DER_INT_FUNC(x1,x2,j);
      else
	*(a+j*ndatamm+i) = 0.0;
    }
  svd_solver(a,c,y,ndatamm,m);
  free(a);
  // solution vector length
  for(*modelsize=0.0,i=0;i<m;i++)
    *modelsize += c[i]*c[i];
  // chi2 
  for(*chi2=0.0,i=0;i<ndata;i++){
    tmp=FUNC(x1,x2,c,m,x[i]) - y[i];
    *chi2 += tmp*tmp;
  }
}

/*
  
  least squares solution by singular value decomposition (LAPACK)

*/
void svd_solver(COMP_PRECISION *a, 
		COMP_PRECISION *x,
		COMP_PRECISION *y,
		int ndata, int m)
{
  /*
    least squares solution x[0...m-1] of a x = y, with a given as an
    ndata by m matrix in column major (Fortran) order, by singular value
    decomposition a = U S V^T (LAPACK dgesvd); singular values below
    1e-8 times the largest are set to zero. a is overwritten.
    (2026, replaces the Numerical Recipes svdcmp and svbksb)
  */
  COMP_PRECISION *s,*u,*vt,*work,wkopt,smax,smin,tk;
  int i,j,k,lwork,info,ldu,mn;
  char jobu,jobvt;
  mn = (ndata < m)?(ndata):(m);
  ldu = ndata;
  s  = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*mn);
  u  = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*ndata*mn);
  vt = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*mn*m);
  if(!s || !u || !vt)
    MEMERROR;
  jobu = 'S';
  jobvt = 'S';
  /* workspace query */
  lwork = -1;
  dgesvd_(&jobu,&jobvt,&ndata,&m,a,&ndata,s,u,&ldu,vt,&mn,&wkopt,&lwork,&info);
  lwork = (int)wkopt;
  work = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*lwork);
  if(!work)
    MEMERROR;
  dgesvd_(&jobu,&jobvt,&ndata,&m,a,&ndata,s,u,&ldu,vt,&mn,work,&lwork,&info);
  if(info != 0){
    fprintf(stderr,"svd_solver: LAPACK dgesvd error %i\n",info);
    exit(-1);
  }
  smax = 0.0;
  for(k=0;k < mn;k++){
    if(s[k] > smax)
      smax = s[k];
  }
  /* cutoff value for singular values */
  smin = smax*1.0e-8;
  /* x = V diag(1/s) U^T y */
  for(j=0;j < m;j++)
    x[j] = 0.0;
  for(k=0;k < mn;k++){
    if(s[k] < smin)
      continue;
    tk = 0.0;
    for(i=0;i < ndata;i++)
      tk += u[k*ldu+i]*y[i];
    tk /= s[k];
    for(j=0;j < m;j++)
      x[j] += tk*vt[j*mn+k];
  }
  free(s);
  free(u);
  free(vt);
  free(work);
}

