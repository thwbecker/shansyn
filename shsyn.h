/* part of the shansyn spherical harmonics package, see COPYRIGHT for license */
/* $Id: shsyn.h,v 1.5 2009/04/16 00:55:53 becker Exp becker $ */
#include "shansyn.h"

#ifndef BE_VERBOSE
 #define BE_VERBOSE FALSE
#endif
#ifndef WPF
 #define WPF TRUE
#endif 



/* names of binary files for velocity output */

#define FIRST_VEL_OUT  "vec_p.grd" /* is in x or phi direction */
#define SECOND_VEL_OUT "vec_t.grd" /* is in -y or theta direction  */

/* io matters */
#define IN_FILE stdin
#define OUT_FILE stdout

/*
   in sum mode, use the chirp-z FFT evaluation along latitude rings
   for lmax >= this value, direct summation below
*/
#ifndef SHSYN_CHIRP_MIN_L
#define SHSYN_CHIRP_MIN_L 48
#endif
/* sum modes */
#define SUM_OVER_L_AND_M 0
#define FFT_SUM 1
/* output modes */
#define ASCII_STDOUT 0
#define ONE_GRD 1
#define BINARY_STDOUT 2
#define TWO_GRDS 3
#define GRADIENT 4
/* default methods */
#define DEF_SUM_MODE SUM_OVER_L_AND_M
#define DEF_OUT_MODE ASCII_STDOUT
/* default values for expansion  */
#define XMINS 0.0
#define XMAXS 360.0
#define YMINS -90.0
#define YMAXS 90.0
#define DEF_INC 1.0




