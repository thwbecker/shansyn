/* part of the shansyn spherical harmonics package, see COPYRIGHT for license */
/*

  statistics: incomplete gamma and beta functions, Pearson and
  Spearman correlation with significance, and straight line fits

  written for shansyn in 2026, replaces the Numerical Recipes based
  routines in spear.c, fitxy.c, and nr_utils.c. The definitions of the
  output quantities are those of the previous routines.

*/
#include "shansyn.h"

#define STATS_EPS 1.0e-15
#define STATS_TINY 1.0e-300
#define STATS_MAXIT 1000
#define STATS_BIG 1.0e30

/*
  regularized lower incomplete gamma function P(a,x) by its series,
  for x < a + 1
*/
COMP_PRECISION incgamma_p_series(COMP_PRECISION a, COMP_PRECISION x)
{
  int n;
  COMP_PRECISION term,sum,ap;
  if(x <= 0.0)
    return 0.0;
  ap = a;
  term = 1.0/a;
  sum = term;
  for(n=0;n < STATS_MAXIT;n++){
    ap += 1.0;
    term *= x/ap;
    sum += term;
    if(fabs(term) < fabs(sum)*STATS_EPS)
      break;
  }
  return sum*exp(-x + a*log(x) - lgamma(a));
}

/*
  regularized upper incomplete gamma function Q(a,x) by its continued
  fraction (modified Lentz algorithm), for x >= a + 1
*/
COMP_PRECISION incgamma_q_cfrac(COMP_PRECISION a, COMP_PRECISION x)
{
  int i;
  COMP_PRECISION b,c,d,h,an,del;
  b = x + 1.0 - a;
  c = 1.0/STATS_TINY;
  d = 1.0/b;
  h = d;
  for(i=1;i <= STATS_MAXIT;i++){
    an = -(COMP_PRECISION)i*((COMP_PRECISION)i - a);
    b += 2.0;
    d = an*d + b;
    if(fabs(d) < STATS_TINY)
      d = STATS_TINY;
    c = b + an/c;
    if(fabs(c) < STATS_TINY)
      c = STATS_TINY;
    d = 1.0/d;
    del = d*c;
    h *= del;
    if(fabs(del - 1.0) < STATS_EPS)
      break;
  }
  return exp(-x + a*log(x) - lgamma(a))*h;
}

/*
  regularized upper incomplete gamma function Q(a,x) = 1 - P(a,x)
*/
COMP_PRECISION incgamma_q(COMP_PRECISION a, COMP_PRECISION x)
{
  if((x < 0.0) || (a <= 0.0)){
    fprintf(stderr,"incgamma_q: invalid arguments a %g x %g\n",a,x);
    exit(-1);
  }
  if(x < a + 1.0)
    return 1.0 - incgamma_p_series(a,x);
  else
    return incgamma_q_cfrac(a,x);
}

/*
  continued fraction for the incomplete beta function (modified Lentz
  algorithm), converges for x < (a+1)/(a+b+2)
*/
COMP_PRECISION incbeta_cfrac(COMP_PRECISION a, COMP_PRECISION b,
			     COMP_PRECISION x)
{
  int m,m2;
  COMP_PRECISION aa,c,d,h,del,qab,qap,qam;
  qab = a + b;
  qap = a + 1.0;
  qam = a - 1.0;
  c = 1.0;
  d = 1.0 - qab*x/qap;
  if(fabs(d) < STATS_TINY)
    d = STATS_TINY;
  d = 1.0/d;
  h = d;
  for(m=1;m <= STATS_MAXIT;m++){
    m2 = 2*m;
    /* even step */
    aa = (COMP_PRECISION)m*(b - (COMP_PRECISION)m)*x/((qam + (COMP_PRECISION)m2)*(a + (COMP_PRECISION)m2));
    d = 1.0 + aa*d;
    if(fabs(d) < STATS_TINY)
      d = STATS_TINY;
    c = 1.0 + aa/c;
    if(fabs(c) < STATS_TINY)
      c = STATS_TINY;
    d = 1.0/d;
    h *= d*c;
    /* odd step */
    aa = -(a + (COMP_PRECISION)m)*(qab + (COMP_PRECISION)m)*x/((a + (COMP_PRECISION)m2)*(qap + (COMP_PRECISION)m2));
    d = 1.0 + aa*d;
    if(fabs(d) < STATS_TINY)
      d = STATS_TINY;
    c = 1.0 + aa/c;
    if(fabs(c) < STATS_TINY)
      c = STATS_TINY;
    d = 1.0/d;
    del = d*c;
    h *= del;
    if(fabs(del - 1.0) < STATS_EPS)
      break;
  }
  return h;
}

/*
  regularized incomplete beta function I_x(a,b), using the symmetry
  I_x(a,b) = 1 - I_{1-x}(b,a) where the continued fraction converges
  slowly
*/
COMP_PRECISION incbeta(COMP_PRECISION a, COMP_PRECISION b, COMP_PRECISION x)
{
  COMP_PRECISION front;
  if((x < 0.0) || (x > 1.0)){
    fprintf(stderr,"incbeta: x (%g) not in 0...1\n",x);
    exit(-1);
  }
  if((x == 0.0) || (x == 1.0))
    return x;
  front = exp(lgamma(a + b) - lgamma(a) - lgamma(b) +
	      a*log(x) + b*log(1.0 - x));
  if(x < (a + 1.0)/(a + b + 2.0))
    return front*incbeta_cfrac(a,b,x)/a;
  else
    return 1.0 - front*incbeta_cfrac(b,a,1.0 - x)/b;
}

/*
  two sided significance of a correlation r of n values, from Student's
  t = r sqrt(df/((1-r)(1+r))), df = n - 2, i.e. I_{df/(df+t^2)}(df/2,1/2);
  small values mean that r is significant
*/
COMP_PRECISION corr_significance(COMP_PRECISION r, int n)
{
  COMP_PRECISION df,t,fac;
  df = (COMP_PRECISION)(n - 2);
  if(df <= 0.0)
    return 1.0;
  fac = (1.0 - r)*(1.0 + r);
  if(fac <= 0.0)
    return 0.0;
  t = r*sqrt(df/fac);
  return incbeta(0.5*df,0.5,df/(df + t*t));
}

/*
  Pearson's (linear) correlation of x[0...n-1] and y[0...n-1]; the
  means are removed if remove_mean is set, else r = sum xy /
  sqrt(sum x^2 sum y^2), as appropriate for expansion coefficients.
  *prob is the significance, see corr_significance()
  */
COMP_PRECISION pearson_corr(COMP_PRECISION *x, COMP_PRECISION *y, int n,
			    int remove_mean, COMP_PRECISION *prob)
{
  int i;
  COMP_PRECISION ax,ay,sxx,syy,sxy,xt,yt,r;
  ax = ay = 0.0;
  if(remove_mean){
    for(i=0;i < n;i++){
      ax += x[i];
      ay += y[i];
    }
    ax /= (COMP_PRECISION)n;
    ay /= (COMP_PRECISION)n;
  }
  sxx = syy = sxy = 0.0;
  for(i=0;i < n;i++){
    xt = x[i] - ax;
    yt = y[i] - ay;
    sxx += xt*xt;
    syy += yt*yt;
    sxy += xt*yt;
  }
  r = sxy/sqrt(sxx*syy);
  *prob = corr_significance(r,n);
  return r;
}

/* value and original position, for sorting */
struct stats_ranked {
  COMP_PRECISION value;
  int index;
};

int stats_compare_ranked(const void *a, const void *b)
{
  const struct stats_ranked *ra,*rb;
  ra = (const struct stats_ranked *)a;
  rb = (const struct stats_ranked *)b;
  if(ra->value < rb->value)
    return -1;
  if(ra->value > rb->value)
    return 1;
  return 0;
}

/*
  ranks 1...n of x[0...n-1], ties get the mean of their ranks
*/
void stats_ranks(COMP_PRECISION *x, int n, COMP_PRECISION *rank)
{
  int i,j,k;
  struct stats_ranked *s;
  COMP_PRECISION mean_rank;
  s = (struct stats_ranked *)malloc(sizeof(struct stats_ranked)*n);
  if(!s)
    MEMERROR;
  for(i=0;i < n;i++){
    s[i].value = x[i];
    s[i].index = i;
  }
  qsort(s,(size_t)n,sizeof(struct stats_ranked),stats_compare_ranked);
  i = 0;
  while(i < n){
    j = i;
    while((j + 1 < n) && (s[j+1].value == s[i].value))
      j++;
    mean_rank = 0.5*((COMP_PRECISION)(i + 1) + (COMP_PRECISION)(j + 1));
    for(k=i;k <= j;k++)
      rank[s[k].index] = mean_rank;
    i = j + 1;
  }
  free(s);
}

/*
  Spearman's rank correlation of x[0...n-1] and y[0...n-1], i.e. the
  linear correlation of the ranks (mean ranks for ties); *prob is the
  significance, see corr_significance()
*/
COMP_PRECISION spearman_corr(COMP_PRECISION *x, COMP_PRECISION *y, int n,
			     COMP_PRECISION *prob)
{
  COMP_PRECISION *rx,*ry,rs;
  rx = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*n);
  ry = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*n);
  if(!rx || !ry)
    MEMERROR;
  stats_ranks(x,n,rx);
  stats_ranks(y,n,ry);
  rs = pearson_corr(rx,ry,n,1,prob);
  free(rx);
  free(ry);
  return rs;
}

/*
  correlation of x[0...n-1] and y[0...n-1], mode 1: Pearson (means not
  removed), mode 2: Spearman rank; *prob is one minus the significance,
  i.e. the probability that the null hypothesis can be rejected, higher
  is better
*/
COMP_PRECISION corr_sub(COMP_PRECISION *x, COMP_PRECISION *y, int n,
			COMP_PRECISION *prob, int mode)
{
  COMP_PRECISION corr,sig;
  switch(mode){
  case 1:
    corr = pearson_corr(x,y,n,0,&sig);
    break;
  case 2:
    corr = spearman_corr(x,y,n,&sig);
    break;
  default:
    fprintf(stderr,"corr_sub: mode %i undefined\n",mode);
    exit(-1);
    break;
  }
  *prob = 1.0 - sig;
  return corr;
}

/*
  straight line fit y = a + b x to x[0...n-1], y[0...n-1] by least
  squares; if mwt is set, the errors sig[i] of y are used as weights
  and q is the goodness of fit Q((n-2)/2, chi^2/2); else, the
  uncertainties are scaled with the misfit and q = 1
*/
void linreg_fit(COMP_PRECISION *x, COMP_PRECISION *y, int n,
		COMP_PRECISION *sig, int mwt,
		COMP_PRECISION *a, COMP_PRECISION *b,
		COMP_PRECISION *siga, COMP_PRECISION *sigb,
		COMP_PRECISION *chi2, COMP_PRECISION *q)
{
  int i;
  COMP_PRECISION s,sx,sy,stt,wt,t,xm,res,sigdat;
  s = sx = sy = 0.0;
  for(i=0;i < n;i++){
    wt = (mwt)?(1.0/(sig[i]*sig[i])):(1.0);
    s += wt;
    sx += x[i]*wt;
    sy += y[i]*wt;
  }
  xm = sx/s;
  stt = 0.0;
  *b = 0.0;
  for(i=0;i < n;i++){
    t = (mwt)?((x[i] - xm)/sig[i]):(x[i] - xm);
    stt += t*t;
    *b += t*((mwt)?(y[i]/sig[i]):(y[i]));
  }
  *b /= stt;
  *a = (sy - sx*(*b))/s;
  *siga = sqrt((1.0 + sx*sx/(s*stt))/s);
  *sigb = sqrt(1.0/stt);
  *chi2 = 0.0;
  for(i=0;i < n;i++){
    res = y[i] - (*a) - (*b)*x[i];
    if(mwt)
      res /= sig[i];
    *chi2 += res*res;
  }
  if(mwt){
    *q = (n > 2)?(incgamma_q(0.5*(COMP_PRECISION)(n - 2),0.5*(*chi2))):(1.0);
  }else{
    *q = 1.0;
    sigdat = (n > 2)?(sqrt((*chi2)/(COMP_PRECISION)(n - 2))):(0.0);
    *siga *= sigdat;
    *sigb *= sigdat;
  }
}

/*
  chi^2 of a line with slope angle theta (b = tan(theta)) for errors in
  x and y, with the intercept chosen to minimize chi^2; returns the
  intercept in *a and sum of the weights in *wsum
*/
COMP_PRECISION fitexy_chi2(COMP_PRECISION theta, COMP_PRECISION *x,
			   COMP_PRECISION *y, COMP_PRECISION *sx,
			   COMP_PRECISION *sy, int n,
			   COMP_PRECISION *a, COMP_PRECISION *wsum)
{
  int i;
  COMP_PRECISION b,w,sw,swx,swy,chi2,res;
  b = tan(theta);
  sw = swx = swy = 0.0;
  for(i=0;i < n;i++){
    w = b*b*sx[i]*sx[i] + sy[i]*sy[i];
    w = (w < 1.0/STATS_BIG)?(STATS_BIG):(1.0/w);
    sw += w;
    swx += w*x[i];
    swy += w*y[i];
  }
  *a = (swy - b*swx)/sw;
  *wsum = sw;
  chi2 = 0.0;
  for(i=0;i < n;i++){
    w = b*b*sx[i]*sx[i] + sy[i]*sy[i];
    w = (w < 1.0/STATS_BIG)?(STATS_BIG):(1.0/w);
    res = y[i] - (*a) - b*x[i];
    chi2 += w*res*res;
  }
  return chi2;
}

/*
  angle at which chi^2 reaches the level target, searching from theta0
  in steps dtheta (positive or negative) and refining by bisection;
  returns 0 and the angle in *theta if found within pi/2
*/
int fitexy_crossing(COMP_PRECISION theta0, COMP_PRECISION dtheta,
		    COMP_PRECISION target, COMP_PRECISION *x,
		    COMP_PRECISION *y, COMP_PRECISION *sx,
		    COMP_PRECISION *sy, int n, COMP_PRECISION *theta)
{
  int i,nstep;
  COMP_PRECISION t0,t1,tm,a,ws;
  nstep = (int)(0.5*PI/fabs(dtheta));
  t0 = theta0;
  for(i=1;i <= nstep;i++){
    t1 = theta0 + (COMP_PRECISION)i*dtheta;
    if(fitexy_chi2(t1,x,y,sx,sy,n,&a,&ws) > target){
      /* bisection between t0 (below) and t1 (above) */
      while(fabs(t1 - t0) > 1.0e-12){
	tm = 0.5*(t0 + t1);
	if(fitexy_chi2(tm,x,y,sx,sy,n,&a,&ws) > target)
	  t1 = tm;
	else
	  t0 = tm;
      }
      *theta = 0.5*(t0 + t1);
      return 0;
    }
    t0 = t1;
  }
  return 1;
}

/*
  straight line fit y = a + b x with errors sigx, sigy in both
  coordinates: minimizes chi^2 = sum (y - a - b x)^2/(sigy^2 + b^2
  sigx^2). As in the previous routine, y is first scaled by
  sqrt(var(x)/var(y)), the slope is parameterized by its angle, the
  uncertainties of a and b are from the points where chi^2 increases by
  one (with a re-optimized), siga including 1/sum(w), and q =
  Q((n-2)/2, chi^2/2). The minimum is found by golden section search.
*/
void linreg_fitexy(COMP_PRECISION *x, COMP_PRECISION *y, int n,
		   COMP_PRECISION *sigx, COMP_PRECISION *sigy,
		   COMP_PRECISION *a, COMP_PRECISION *b,
		   COMP_PRECISION *siga, COMP_PRECISION *sigb,
		   COMP_PRECISION *chi2, COMP_PRECISION *q)
{
  int i,k;
  COMP_PRECISION *ys,*sys,mx,my,vx,vy,scale,a0,b0,da,db,dq,chi2q,
    t0,t1,t2,t3,f1,f2,golden,amin,wsum,tp,tm,ap,am,dummy;
  ys = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*n);
  sys = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*n);
  if(!ys || !sys)
    MEMERROR;
  /* scale y such that both coordinates have similar variance */
  mx = my = 0.0;
  for(i=0;i < n;i++){
    mx += x[i];
    my += y[i];
  }
  mx /= (COMP_PRECISION)n;
  my /= (COMP_PRECISION)n;
  vx = vy = 0.0;
  for(i=0;i < n;i++){
    vx += (x[i] - mx)*(x[i] - mx);
    vy += (y[i] - my)*(y[i] - my);
  }
  scale = sqrt(vx/vy);
  for(i=0;i < n;i++){
    ys[i] = y[i]*scale;
    sys[i] = sigy[i]*scale;
  }
  /* first guess from a weighted fit with the combined errors */
  for(i=0;i < n;i++)
    sys[i] = sqrt(sigx[i]*sigx[i] + sys[i]*sys[i]);
  linreg_fit(x,ys,n,sys,1,&a0,&b0,&da,&db,&chi2q,&dq);
  for(i=0;i < n;i++)
    sys[i] = sigy[i]*scale;
  /*
     golden section search for the minimum of chi^2(theta) in an
     interval of +/- pi/4 around the first guess, refined until the
     interval is small
  */
  golden = 0.5*(sqrt(5.0) - 1.0);
  t0 = atan(b0) - 0.25*PI;
  t3 = atan(b0) + 0.25*PI;
  for(k=0;k < 2;k++){
    t1 = t3 - golden*(t3 - t0);
    t2 = t0 + golden*(t3 - t0);
    f1 = fitexy_chi2(t1,x,ys,sigx,sys,n,&dummy,&wsum);
    f2 = fitexy_chi2(t2,x,ys,sigx,sys,n,&dummy,&wsum);
    while(fabs(t3 - t0) > 1.0e-12){
      if(f1 < f2){
	t3 = t2;
	t2 = t1;
	f2 = f1;
	t1 = t3 - golden*(t3 - t0);
	f1 = fitexy_chi2(t1,x,ys,sigx,sys,n,&dummy,&wsum);
      }else{
	t0 = t1;
	t1 = t2;
	f1 = f2;
	t2 = t0 + golden*(t3 - t0);
	f2 = fitexy_chi2(t2,x,ys,sigx,sys,n,&dummy,&wsum);
      }
    }
    /* if the minimum is at the edge, search again around it */
    tm = 0.5*(t0 + t3);
    if((fabs(tm - (atan(b0) - 0.25*PI)) > 1.0e-6) &&
       (fabs(tm - (atan(b0) + 0.25*PI)) > 1.0e-6))
      break;
    t0 = tm - 0.25*PI;
    t3 = tm + 0.25*PI;
    b0 = tan(tm);
  }
  tm = 0.5*(t0 + t3);
  *chi2 = fitexy_chi2(tm,x,ys,sigx,sys,n,&amin,&wsum);
  *q = (n > 2)?(incgamma_q(0.5*(COMP_PRECISION)(n - 2),0.5*(*chi2))):(1.0);
  /* uncertainties from chi^2 = chi^2_min + 1 on both sides */
  if((fitexy_crossing(tm, 1.0e-3,*chi2 + 1.0,x,ys,sigx,sys,n,&tp) == 0) &&
     (fitexy_crossing(tm,-1.0e-3,*chi2 + 1.0,x,ys,sigx,sys,n,&t1) == 0)){
    fitexy_chi2(tp,x,ys,sigx,sys,n,&ap,&dummy);
    fitexy_chi2(t1,x,ys,sigx,sys,n,&am,&dummy);
    db = sqrt(0.5*((tp - tm)*(tp - tm) + (t1 - tm)*(t1 - tm)));
    da = sqrt(0.5*((ap - amin)*(ap - amin) + (am - amin)*(am - amin)) + 1.0/wsum);
    *sigb = db/(scale*cos(tm)*cos(tm));
    *siga = da/scale;
  }else{
    *sigb = *siga = STATS_BIG;
  }
  *a = amin/scale;
  *b = tan(tm)/scale;
  free(ys);
  free(sys);
}
#undef STATS_EPS
#undef STATS_TINY
#undef STATS_MAXIT
#undef STATS_BIG
