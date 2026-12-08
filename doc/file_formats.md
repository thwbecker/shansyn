# File formats

## Coefficient files (.ab)

ASCII, as written by shana and read by shsyn, abconvert and others.
The first line holds lmax, then there is one line per (l, m), ordered
l = 0...lmax and, for each l, m = 0...l:

    lmax
    A_00 B_00
    A_10 B_10
    A_11 B_11
    A_20 B_20
    ...

B_l0 is always zero. See doc/conventions.md for the normalization.

abconvert writes other normalizations and layouts, see abconvert -h.
For example, output 1 ("geodetic norm.") writes the coefficients in the
4 pi normalization without the Condon-Shortley phase, i.e. multiplied
by (-1)^m/sqrt(4 pi), as one column with all A values followed by all
B values and no lmax line; input format 2 expects a different layout,
so output 1 is not meant to be read back directly. Output 9 writes the
same values as "l m A B" lines.

## Vector coefficient files

Same ordering, with poloidal and toroidal coefficients on each line:

    lmax
    AP_00 BP_00 AT_00 BT_00
    AP_10 BP_10 AT_10 BT_10
    ...

The l = 0 line is zero. shana writes this format for the vector grid
input vec_p (see below), shsyn reads it for out_mode 3.

## Grids

shana reads GMT/netCDF grids, given without the .grd ending, e.g.
"shana 30 topo" reads topo.grd. The grids have to cover the globe:
longitudes 0...360 (or -180...180) with or without the repeated
column at 360, and latitudes -90...90 (grid line registration, poles
included) or -90+dy/2...90-dy/2 (pixel registration or cell centers).

For vector fields, the name vec_p makes shana read u_phi (east) from
vec_p.grd and u_theta (south) from vec_t.grd. shsyn writes these two
files for out_mode 3 (vector field) and 4 (gradient).

shsyn writes grid line registered grids, and the file expansion.par
with xmin dx xmax ymin dy ymax nlon nlat of the output.

Other input modes of shana (binary or ASCII blocks, lon lat value
points, contours) are listed in shana -h, see doc/programs.md.

## Layered models (.m.ab)

Models of, e.g., seismic velocity anomalies at several depths, as used
by extract_layer, cmodelcorr, cmodelpower and related programs. The
first number n determines the radial representation:

- 0 < n < 1000: n discrete layers. For each layer, the depth in km is
  given, followed by a coefficient block in the .ab format (lmax line
  and coefficients). Layers have to be sorted from the largest depth
  to the smallest:

      n
      depth_1
      lmax
      A_00 B_00
      ...
      depth_2
      lmax
      ...

- n < 0: Chebyshev polynomials of order -n in depth.
- n > 1000: splines of order n-1000 in depth.

For the latter two, dmin and dmax (km) follow n once, then a
coefficient block for each radial function. Between discrete layers,
the model is interpolated linearly (see extract_layer -h for
extrapolation and averaging options).

Programs ending in _gsh read generalized spherical harmonics (GSH)
expansions with an additional type flag per layer, see
src/read_she_model.c.
