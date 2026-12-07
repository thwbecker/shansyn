#!/bin/bash
#
# example 1: analysis and synthesis of a scalar field (offline)
#
# - random coefficients with power ~ l^-2 up to degree 60
# - synthesis on a 1 degree grid (shsyn), analysis (shana), and a
#   check that the coefficients are recovered
# - power spectra (abconvert), and a field truncated at degree 20
#
# usage: 01_scalar_field.sh [binary directory] [work directory]
#
sdir=$(cd $(dirname $0); pwd)
bdir=${1-$sdir/../bin/$(uname -m | awk '{print(tolower($1))}')}
work=${2-$sdir/work/01_scalar_field}
set -e
bdir=$(cd $bdir; pwd)
mkdir -p $work
cp $sdir/gmt.conf $work/
cd $work

lmax=60
ltrunc=20
# random coefficients, A_lm and B_lm ~ N(0,1)/(l+1), B_l0 = 0, in the
# ASCII format of shana and shsyn: lmax, then one "A B" line per (l,m)
awk -v l=$lmax 'function rnd(){seed=(seed*16807)%2147483647;return seed/2147483647}
	BEGIN{seed=1+1;for(k=0;k<10;k++)rnd();print(l);
	for(i=0;i<=l;i++)for(m=0;m<=i;m++){
	    a=(rnd()+rnd()+rnd()-1.5)*2/(i+1);
	    b=(m==0)?0:(rnd()+rnd()+rnd()-1.5)*2/(i+1);
	    printf("%22.15e %22.15e\n",a,b)}}' > field.ab

# synthesis on a 1 degree, grid line registered, global grid
$bdir/shsyn 1 0 field < field.ab 2> /dev/null
# analysis with the default (quadrature) mode
$bdir/shana $lmax field 2> /dev/null > field_analyzed.ab
paste field_analyzed.ab field.ab | awk 'NR>1{for(i=1;i<=2;i++){d=$i-$(i+2);s+=d*d;r+=$(i+2)^2}}
	END{printf("relative RMS coefficient error after synthesis and analysis: %.2e\n",sqrt(s/r))}'

# power per degree and unit area, sum_m (A^2+B^2)/(2l+1)
$bdir/abconvert 2 < field.ab 2> /dev/null > power.dat
# truncated field: analysis to ltrunc, synthesis on the same grid
$bdir/shana $ltrunc field 2> /dev/null > field_l$ltrunc.ab
$bdir/shsyn 1 0 field_l$ltrunc < field_l$ltrunc.ab 2> /dev/null
gmt grdmath field.grd field_l$ltrunc.grd SUB = residual.grd

# figure
gmt begin scalar_field
gmt grd2cpt field.grd -Croma -E21 -Z -D
gmt grdimage field.grd -JW0/6 -Bxa60 -Bya30 -B+t"l@-max@- = $lmax"
gmt colorbar -DJBC+w4/0.15+o0/0.3 -Bxaf
gmt grdimage field_l$ltrunc.grd -Bxa60 -Bya30 -B+t"l@-max@- = $ltrunc" -Y-4.3
gmt colorbar -DJBC+w4/0.15+o0/0.3 -Bxaf
awk 'NR>1 && $2>0{print($1,$2)}' power.dat | \
    gmt plot -JX6l/3l -R1/$lmax/1e-5/2 -Bxa1f3+l"degree l" -Bya1pf3+l"power" -W1.5p -Y-4.5
gmt end
echo "example 1: results in $work"
