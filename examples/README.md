# Examples

Each script runs in its own work directory, examples/work/<name>/ by
default, and writes a PDF figure there. The scripts take the binary
directory and the work directory as optional arguments, e.g.

    bash examples/01_scalar_field.sh bin/x86_64 /tmp/ex1

GMT plotting settings are taken from examples/gmt.conf, which is copied
into the work directory.

| script | data | content |
|---|---|---|
| 01_scalar_field.sh | synthetic | synthesis, analysis, recovery of the coefficients, power spectrum, truncation |
| 02_vector_field.sh | synthetic | rigid rotation plus a gradient field, separation into toroidal and poloidal parts |
| 03_layered_model.sh | synthetic | layered models, extract_layer, power and correlation with depth, radial correlation |
| 04_earth_relief.sh | GMT remote data (@earth_relief_30m_g) | power spectrum of topography, degree 30 map |
| 05_tomography.sh | two tomography models from the SEATREE repository on GitHub | maps at 2800 km, correlation with depth |
| 06_legendre.sh | none | associated Legendre functions at degree 4000, underflow of the unscaled recursion, normalization check |

Examples 04 and 05 download data and need an internet connection (05
also needs curl). Both can also be given local files, see the comments
at the top of the scripts.

    make examples                       # runs 01 to 03 and 06
    bash examples/run_all.sh bin/x86_64 1   # runs all six
