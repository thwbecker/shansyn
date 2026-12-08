/* part of the shansyn spherical harmonics package, see COPYRIGHT for license */
/*

  complex fast Fourier transform, radix 2, in place

  written for shansyn in 2026, replaces the Numerical Recipes four1
  based dfour1()

*/
#include "shansyn.h"

/* twiddle factors exp(2 pi i k/n), k = 0...n/2-1, for the last n used */
static int fft_n_cached = 0;
static COMP_PRECISION *fft_cos = NULL, *fft_sin = NULL;

/*
  compute and cache cos(2 pi k/n) and sin(2 pi k/n) for k < n/2
*/
void fft_init_twiddles(int n)
{
  int k;
  COMP_PRECISION ang;
  if(n == fft_n_cached)
    return;
  free(fft_cos);
  free(fft_sin);
  fft_cos = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*(n/2+1));
  fft_sin = (COMP_PRECISION *)malloc(sizeof(COMP_PRECISION)*(n/2+1));
  if(!fft_cos || !fft_sin)
    MEMERROR;
  for(k=0;k <= n/2;k++){
    ang = TWOPI*(COMP_PRECISION)k/(COMP_PRECISION)n;
    fft_cos[k] = cos(ang);
    fft_sin[k] = sin(ang);
  }
  fft_n_cached = n;
}

/*
  data holds n complex values, real and imaginary parts interleaved,
  data[2k] and data[2k+1], k = 0...n-1, with n a power of two. On
  output, data_j = sum_{k=0}^{n-1} data_k exp(isign 2 pi i j k / n),
  isign = 1 or -1, not normalized. Iterative Cooley-Tukey algorithm
  with a bit reversal permutation.
*/
void fft_complex(COMP_PRECISION *data, int n, int isign)
{
  int i,j,k,bit,len,half,step,i1,i2;
  COMP_PRECISION wr,wi,ur,ui,vr,vi,tmp;
  if((n < 1) || (n & (n-1))){
    fprintf(stderr,"fft_complex: n (%i) has to be a power of two\n",n);
    exit(-1);
  }
  fft_init_twiddles(n);
  /* bit reversal permutation */
  j = 0;
  for(i=1;i < n;i++){
    bit = n >> 1;
    while(j & bit){
      j ^= bit;
      bit >>= 1;
    }
    j |= bit;
    if(i < j){
      tmp = data[2*i];
      data[2*i] = data[2*j];
      data[2*j] = tmp;
      tmp = data[2*i+1];
      data[2*i+1] = data[2*j+1];
      data[2*j+1] = tmp;
    }
  }
  /* butterflies of increasing length */
  for(len=2;len <= n;len <<= 1){
    half = len >> 1;
    step = n/len;
    for(i=0;i < n;i += len){
      for(k=0;k < half;k++){
	wr = fft_cos[k*step];
	wi = (isign > 0)?(fft_sin[k*step]):(-fft_sin[k*step]);
	i1 = i + k;
	i2 = i1 + half;
	vr = wr*data[2*i2]   - wi*data[2*i2+1];
	vi = wr*data[2*i2+1] + wi*data[2*i2];
	ur = data[2*i1];
	ui = data[2*i1+1];
	data[2*i1]   = ur + vr;
	data[2*i1+1] = ui + vi;
	data[2*i2]   = ur - vr;
	data[2*i2+1] = ui - vi;
      }
    }
  }
}
