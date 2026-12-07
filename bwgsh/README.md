# bwgsh: generalized spherical harmonics for azimuthal anisotropy

Programs to expand maps of scalar fields and of 2-psi and 4-psi
azimuthal anisotropy into scalar and generalized spherical harmonics,
and to synthesize such maps from the coefficients.

## Origin and credits

The original routines (rotmx2.f, ylmv4.f, choles.f, xyz2gsh.f,
gsh2xyz.f, xyz2aniso.f, aniso2xyz.f, prec.h) are from the code of Lapo
Boschi and J. H. Woodhouse, as distributed by Lapo Boschi (SPICE
web site, "form" subdirectory, 2006), with minor changes by Thorsten
Becker (2006). The generalized spherical harmonic parameterization is
described in

> Boschi, L., and J. H. Woodhouse, Surface wave ray-tracing and
> azimuthal anisotropy: a generalized spherical harmonic approach,
> Geophys. J. Int., 164, 569-578, 2006.

The original notes are in [read.me](read.me). The original code does
not include a license statement, see ../COPYRIGHT.

The 2026 revision (bug fixes, double precision, run time allocation,
the new programs xyz2gsh_quad and gsh2xyz_fast, tests, and this file)
was written with Claude, an AI assistant by Anthropic, working with
Thorsten Becker. rotmx2.f is unchanged.

## Programs

| program | origin | purpose |
|---|---|---|
| gsh2xyz | original | synthesis: coefficients to a regular grid, evaluating all basis functions at every point (ylmv4) |
| gsh2xyz_fast | new | same input, grid, and output as gsh2xyz, organized by latitude rings |
| xyz2gsh | original | analysis by least squares, for any set of points, with optional damping |
| xyz2gsh_quad | new | analysis by quadrature, for regular global grids, no damping |
| xyz2aniso | original | fast azimuth and amplitude (or vector components) from 2-psi or 4-psi component grids |
| aniso2xyz | original | the two 2-psi or 4-psi components from amplitude and fast azimuth grids |

All programs ask for their input on stdin, so they can be run with,
e.g., printf. The original programs work as before, see "What changed"
below; xyz2gsh_quad and gsh2xyz_fast are additions, not replacements.

### gsh2xyz and gsh2xyz_fast

    printf "model.gsh\n1\n1\n-1\n" | gsh2xyz_fast

asks for the coefficient file, the grid increment in degrees, a scale
factor for the output, and the degree up to which to expand (-1 for
all). The output, model.gsh.xyz, holds "lon lat value" for the scalar
term or "lon lat e1 e2" for the 2-psi and 4-psi terms, at cell centers
from -90+dx/2 to 90-dx/2 and longitudes 0 to 360-dx. Both programs
write the same coordinates; the values agree to rounding (about 1e-14
relative in the tests).

### xyz2gsh

    printf "20\n2\nmodel.gsh.xyz\nout.gsh\n0.01\n1\n" | xyz2gsh

asks for lmax, the term (0, 2, or 4), the input file, the output file,
a damping factor, and whether the damping should depend on degree
(0/1). The data can be any set of points. The coefficients are the
damped least squares solution, from the normal equations solved by a
Cholesky factorization; all points are weighted equally. The misfit
and variance reduction are written to stderr, a summary line to
stdout.

### xyz2gsh_quad

    printf "20\n2\nmodel.gsh.xyz\nout.gsh\n" | xyz2gsh_quad

asks for lmax, the term, the input file, and the output file (file
names are read as whole lines and may contain "/"). The input has to
be a regular global grid, in any line order: equally spaced longitudes
covering 360 degrees (a repeated column at 360 is ignored), and
latitudes either at cell centers, as written by gsh2xyz, or including
the poles. The coefficients are the projections of the data onto the
basis functions, computed with Fejer's first rule (cell centers) or
the Clenshaw-Curtis rule (poles included) in latitude. For a field
that is band limited to lmax, this is exact up to rounding as long as
lmax <= (nlat-1)/2; the program warns otherwise.

### Which analysis program to use

- regular global grid, no damping: xyz2gsh_quad, which is exact and
  fast
- irregular data, regional data, or damped fits: xyz2gsh
- data with power above lmax: xyz2gsh_quad returns the projection,
  i.e. the coefficients up to lmax of the full field; xyz2gsh fits all
  points with equal weight, and the degrees above lmax then leak into
  the solution (22-27% coefficient error in a test with power up to
  degree 30 analyzed to degree 12, on a 2 degree grid)

## File formats and conventions

Coefficient files start with a line "lmax term", followed by the
coefficients in any layout (xyz2gsh and xyz2gsh_quad write five per
line). The number of coefficients is (lmax+1)^2 for the scalar term,
(lmax-1)(2 lmax+6) for the 2-psi term, and (lmax-3)(2 lmax+10) for the
4-psi term. They are ordered by degree l, then order m, as in ylmv4:

- scalar term, l = 0...lmax: for m = 0 one coefficient (cos), for
  m > 0 two (cos, sin). With c = sqrt(2l+1)/(2 sqrt(pi)), the basis
  functions are c d^l_0m(theta) cos(m phi) and c d^l_0m(theta)
  sin(m phi), i.e. without the factor sqrt(2) for m > 0 that
  orthonormal real harmonics have (as noted in ylmv4.f).
- 2-psi (N = 2, l >= 2) and 4-psi (N = 4, l >= 4) terms: for m = 0 two
  coefficients (a1, a2), for m > 0 four (a1, a2, b1, b2). With
  dp = d^l_Nm(theta) and dm = d^l_N,-m(theta) from rotmx2, the basis
  functions (c_pp, c_tp) are

      a1: (-c dp cos(m phi), -c dp sin(m phi))
      a2: ( c dp sin(m phi), -c dp cos(m phi))
      b1: (-c dm cos(m phi),  c dm sin(m phi))
      b2: (-c dm sin(m phi), -c dm cos(m phi))

  see the comments in ylmv4.f for c_pp, c_tp and the 2-psi and 4-psi
  tensors. These functions are orthonormal on the sphere under the
  inner product int (c_pp c'_pp + c_tp c'_tp) dOmega, which xyz2gsh_quad
  uses.

The grid files written by gsh2xyz and gsh2xyz_fast, and read by
xyz2gsh and xyz2gsh_quad, hold "lon lat value" or "lon lat e1 e2";
for the 2-psi term, the components are the negatives of c_pp and c_tp
(both programs handle this sign in the same way).

## What changed in 2026

Fixed (affects results or stability of the original programs):

- double precision throughout (prec.h, ylmv4.f, xyz2gsh.f, gsh2xyz.f,
  choles.f); round trips gsh2xyz -> xyz2gsh recover random
  coefficients to about 1e-14 relative instead of about 1e-5
- arrays are allocated at run time: there are no fixed limits on lmax
  (was 40 in xyz2gsh and 55 in gsh2xyz) or on the number of data points
  (was 35000), and xyz2gsh no longer keeps the full matrix A in memory
  (about 0.9 GB before, independent of the problem size)
- xyz2gsh passed an undeclared single precision scalar as the double
  precision workspace of ylmv4 (memory corruption)
- gsh2xyz had a coefficient array that was too small for 2-psi and
  4-psi models with lmax >= 39 (crash), and its "interrupt expansion
  at l=" option had no effect
- points at the south pole stopped ylmv4 (via rotmx2) because the
  colatitude computed for -90 degrees slightly exceeded the value of pi
  used in rotmx2; such points now use that value, all other results
  are bit for bit the same
- xyz2gsh writes the coefficients with 15 digits instead of 7
- the makefile determines ARCH as the main Makefile does, binaries go
  to ../bin/$ARCH/

Sped up, with new programs (the original ones are kept):

- xyz2gsh_quad replaces the least squares solution by quadrature on
  regular global grids. Forming the normal equations costs about
  ncoef^2 operations per datum, i.e. about lmax^6 for global grids,
  and the Cholesky factorization ncoef^3. The quadrature needs Fourier
  sums along each latitude ring (about nlat nlon lmax operations) and
  one call of rotmx2 per ring and degree, i.e. about lmax^3 in total.
  For 2-psi with lmax = 40 on a 2 degree grid, xyz2gsh took about 190 s
  and xyz2gsh_quad 0.03 s; lmax = 110 on a 0.75 degree grid took 0.3 s.
  Both agree to about 1e-14 for band limited data.
- gsh2xyz_fast replaces the per point evaluation of all basis
  functions (ylmv4, about lmax^2 operations per point) by sums over
  degree once per latitude ring and Fourier series along the ring,
  about lmax^3 in total for a global grid. For 2-psi with lmax = 110
  on a 0.75 degree grid, gsh2xyz took 104 s and gsh2xyz_fast 0.55 s,
  with values agreeing to about 1e-14 relative.

Not changed: rotmx2.f. Its d^l_mN(theta), N = 0, 2, 4, were checked
for orthonormality with Gauss-Legendre quadrature, with errors of
about 1e-12 up to l = 1000.

All times are from the test machine and give an idea of the scaling
only.

## Building and testing

    cd bwgsh
    make

builds the programs into ../bin/$ARCH/ (gfortran and LAPACK/BLAS, see
the makefile). From the main directory,

    bash tests/run_bwgsh_tests.sh

runs round trip tests: random coefficients for all three terms are
expanded with gsh2xyz and analyzed with xyz2gsh and xyz2gsh_quad, the
two analyses are compared with each other, xyz2gsh_quad is checked for
a field with power above lmax, and the output of gsh2xyz_fast is
compared with that of gsh2xyz.
