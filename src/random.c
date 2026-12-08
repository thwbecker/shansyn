/* part of the shansyn spherical harmonics package, see COPYRIGHT for license */
/*

  uniform random numbers

  written for shansyn in 2026, replaces the Numerical Recipes ran1()

*/
#include "shansyn.h"
#include <stdint.h>

/*
  uniform random deviate in (0,1); a negative *seed (re)initializes
  the generator from its value. 64 bit xorshift generator with a
  multiplicative output scrambling (xorshift64*), state seeded with the
  splitmix64 mixing function.
*/
double uniform_random(long *seed)
{
  static uint64_t state = 0x9e3779b97f4a7c15ULL;
  uint64_t z;
  double u;
  if(*seed < 0){
    z = (uint64_t)(-(*seed)) + 0x9e3779b97f4a7c15ULL;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    z = z ^ (z >> 31);
    state = (z == 0)?(0x9e3779b97f4a7c15ULL):(z);
    *seed = 1;
  }
  do{
    state ^= state >> 12;
    state ^= state << 25;
    state ^= state >> 27;
    z = state * 0x2545f4914f6cdd1dULL;
    u = (double)(z >> 11) * (1.0/9007199254740992.0);
  }while(u == 0.0);
  return u;
}
