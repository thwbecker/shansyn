# Conventions

## Coordinates

theta is colatitude (0 at the north pole), phi is longitude, positive
to the east. Input and output coordinates are in degrees, longitude and
latitude.

## Real spherical harmonics

All programs use real, fully normalized spherical harmonics in the
"physical" convention of Dahlen and Tromp (Theoretical Global
Seismology, Princeton University Press, 1998, Appendix B). A scalar
field is expanded as

    f(theta,phi) = sum_{l=0}^{lmax} [ A_l0 X_l0(theta)
                   + sqrt(2) sum_{m=1}^{l} X_lm(theta) (A_lm cos(m phi) + B_lm sin(m phi)) ]

with

    X_lm(theta) = sqrt( (2l+1)/(4 pi) (l-m)!/(l+m)! ) P_lm(cos(theta))
    P_lm(x)     = (-1)^m (1-x^2)^(m/2) d^m/dx^m P_l(x)

i.e. including the Condon-Shortley phase (-1)^m. The basis functions
are orthonormal on the unit sphere: the integral of their square over
the sphere is unity. In the tests in tests/check_independent.py,
these coefficients are the same as the SHTOOLS coefficients for the
'ortho' normalization with csphase=-1.

abconvert converts to other normalizations, see abconvert -h and
doc/programs.md.

## Power and correlation

abconvert computes the power per degree and unit area as

    sigma_l^2 = sum_{m=0}^{l} (A_lm^2 + B_lm^2) / (2l+1)

for the coefficients above. For orthonormalized coefficients, this
differs from, e.g., the SHTOOLS 'per_l' spectrum by a factor of
4 pi/(2l+1). Correlations per degree are computed from the A_lm, B_lm
pairs of two expansions.

## Vector fields

Tangential vector fields are expanded into poloidal (spheroidal) and
toroidal parts with coefficients AP_lm, BP_lm and AT_lm, BT_lm. With
Y_P and Y_T the scalar functions formed from these coefficients as
above, and k = 1/sqrt(l(l+1)) applied per degree,

    u_theta = k [ d_theta Y_P + 1/sin(theta) d_phi Y_T ]
    u_phi   = k [ 1/sin(theta) d_phi Y_P - d_theta Y_T ]

summed over l >= 1. The program comments refer to this as the
convention of Dahlen and Tromp (1998). u_theta points south, u_phi
east. On the poles, the meridional limits along each longitude are
used.

shsyn out_mode 4 writes the gradient of a scalar field on the unit
sphere, 1/sin(theta) d_phi f (vec_p.grd) and d_theta f (vec_t.grd).
Analyzed with shana, a gradient has poloidal coefficients
sqrt(l(l+1)) A_lm, sqrt(l(l+1)) B_lm and no toroidal part.

A rigid rotation u = omega x r is a toroidal degree 1 field, see
examples/02_vector_field.sh.
