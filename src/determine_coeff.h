/* part of the shansyn spherical harmonics package, see COPYRIGHT for license */

// which to use?

//#define CHEBEV_FUNC chebev
//#define CHEBEV_DER_INT_FUNC chebev_der_int
#define CHEBEV_FUNC norm_chebev
#define CHEBEV_DER_INT_FUNC norm_chebev_der_int

COMP_PRECISION chebnorm(int );
COMP_PRECISION chebev(COMP_PRECISION ,COMP_PRECISION ,
		      COMP_PRECISION *,int ,COMP_PRECISION );
COMP_PRECISION norm_chebev(COMP_PRECISION ,COMP_PRECISION ,
			   COMP_PRECISION *,int ,COMP_PRECISION );

COMP_PRECISION cheb_norm_damping(int, int ,int );
COMP_PRECISION chebev_der_int(COMP_PRECISION,COMP_PRECISION,int);
COMP_PRECISION norm_chebev_der_int(COMP_PRECISION,COMP_PRECISION,int);

void determine_coeff(COMP_PRECISION *,int ,
		     COMP_PRECISION *,COMP_PRECISION *, 
		     int ,COMP_PRECISION , COMP_PRECISION ,
		     COMP_PRECISION ,COMP_PRECISION ,
		     COMP_PRECISION *,  COMP_PRECISION *, 
		     COMP_PRECISION *,
		     COMP_PRECISION (*)(COMP_PRECISION,
					COMP_PRECISION,
					COMP_PRECISION *,
					int,
					COMP_PRECISION),
		     COMP_PRECISION (*)(int,int,int));

void svd_solver(COMP_PRECISION *, 
		COMP_PRECISION *,
		COMP_PRECISION *,
		int ,int );
COMP_PRECISION spline_base(COMP_PRECISION ,COMP_PRECISION ,
			   COMP_PRECISION *,int ,COMP_PRECISION );

COMP_PRECISION spline_norm_damping(int ,int ,int);

#define splhsetup splhsetup_
#define splh splh_
/* LAPACK singular value decomposition */
extern void dgesvd_(char *, char *, int *, int *, double *, int *, double *,
		    double *, int *, double *, int *, double *, int *, int *);

void splhsetup(COMP_PRECISION *,COMP_PRECISION *,
	       COMP_PRECISION *,COMP_PRECISION *, 
	       int *);
COMP_PRECISION splh(int *,COMP_PRECISION *,COMP_PRECISION *,
		    COMP_PRECISION *,int *,COMP_PRECISION *);

