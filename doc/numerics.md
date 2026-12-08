# Numerical methods, accuracy, and performance

## Analysis (shana)

For global, regularly spaced grids, shana first computes Fourier sums
along each latitude ring and then sums over latitude with the
associated Legendre functions, which are computed one ring at a time.
The cost scales as about lmax^3, and the memory needed for the
Legendre functions as lmax^2. Integration modes in latitude:

- 0: simple summation with sin(theta) weights ("trapezoidal").
- 1 (default): Clenshaw-Curtis weights (grid line registration, poles
  included) or Fejer's first rule (pixel registration). For a field
  that is band limited to lmax, this is exact up to rounding as long
  as lmax <= (nlat-1)/2.
- 2: spline interpolation onto lmax+1 Gauss points and Gauss-Legendre
  quadrature. This is only accurate if the data have no power above
  lmax.
- 3: least squares, see below.

In tests with exactly band limited synthetic fields stored as single
precision grids, mode 1 recovered the coefficients with relative RMS
errors of about 1e-9 to 1e-8, for scalar and vector fields and both
registrations. Modes 0 and 2 gave about 1e-4 to 1e-3 in the same
tests. For a field with power up to degree 80 on a 1 degree grid,
analyzed to degree 20, mode 1 gave about 1e-8, mode 0 about 7e-4, and
mode 2 errors larger than 100%, because the interpolation onto lmax+1
latitudes aliases the higher degrees. These numbers are from the test
setups in tests/; other data may behave differently.

As a rough guide to run times, degree 180 on a 0.5 degree grid took
about 0.2 s, degree 360 on a 0.25 degree grid about 1 s on the test
machine.

## Least squares (shana mode 3)

shana can write the A matrix for |Ax - y| -> 0 for point data and, if
compiled with LAPACK support, solve the least squares problem in
double precision, with optional norm or roughness damping. For grid
input, the squared residuals are weighted by sin(theta), proportional
to the cell area, and the redundant 360 degree column of grid line
registered grids is not used. For global grids of data with power
above lmax, this approximates the projection of mode 1; in the tests,
the least squares coefficients then differed from the exact ones by
about 1e-2, mode 1 by 1e-8 or less.

## Synthesis (shsyn)

shsyn sums over l for each latitude and then evaluates the Fourier
series along the latitude. In the default sum mode (0), this is done
on the requested grid, by direct summation for small lmax and by a
chirp-z (Bluestein) FFT for larger lmax, so that arbitrary spacing and
regional bounds can be used. The FFT mode (1) uses radix-2 FFTs and
resets the number of points to powers of two, i.e. the grid spacing
differs from the one requested. Vector and gradient output work in
both modes.

## Legendre functions

The fully normalized associated Legendre functions are computed with
the standard recursion in l, with a separate power of two exponent for
small values so that sin(theta)^m does not underflow. In tests, they
agreed with SHTOOLS to about 6e-11 up to degree 2700, and with the
same recursion in 60 digit arithmetic to about 2e-11 up to degree
5000. Without the exponent scaling (versions before 2026), results
were inaccurate above degree ~1850. examples/06_legendre.sh plots
functions at degree 4000 and checks their normalization with
Gauss-Legendre quadrature (plotlegendre form 6); the errors were about
1e-15 to 1e-13 up to degree 4000.

The Gauss-Legendre weights (src/gauss_legendre.c, used by shana mode 2
and plotlegendre) had relative errors up to ~1e-6 near the poles for
about 1000 points in versions before 2026; for 1000 points, they now
agree with weights computed in 40 digit arithmetic to about 2e-11.

## Numerical libraries

The routines that were based on Numerical Recipes were replaced in 2026
by original code or LAPACK: a radix-2 FFT (fft.c), Gauss-Legendre
points (gauss_legendre.c), cubic splines with LAPACK dgtsv (spline.c),
singular value decomposition with LAPACK dgesvd (determine_coeff.c),
incomplete gamma and beta functions, Pearson and Spearman correlation,
and straight line fits (stats.c), Chebyshev sums (chebyshev.c), and a
random number generator (random.c). In the tests, the results agreed
with the previous ones to rounding, except for the fit with errors in
both coordinates (linreg_fitexy, used by cmodellinreg), which is now
computed to a tighter tolerance: its coefficients changed by about
1e-4 and their uncertainties by up to ~3e-3, relative, and agree to
about 1e-8 with a reference computation with scipy.

Grids are read and written in single precision, which limits the
accuracy of round trips to about 1e-8 relative.
