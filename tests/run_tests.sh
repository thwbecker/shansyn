#!/bin/bash
#
# round trip tests for shsyn and shana, using only the shansyn
# binaries and awk
#
# usage: run_tests.sh [binary directory] [lmax]
#
# synthesizes band limited fields from random coefficients with
# shsyn and analyzes them with shana; the relative RMS coefficient
# errors are limited by the single precision grid files, the
# tolerance used here is 1e-6
#
bdir=${1-bin/$(uname -m | awk '{print(tolower($1))}')}
lmax=${2-30}
tol=1e-6

if [ ! -x $bdir/shana ] || [ ! -x $bdir/shsyn ]; then
    echo "$0: need shana and shsyn in $bdir"
    exit 1
fi
bdir=$(cd $bdir; pwd)
tmp=$(mktemp -d)
cd $tmp
nfail=0
ntest=0

# random coefficients: lmax, then A B per line, B_l0 = 0
# arguments: lmax seed ncolumn-pairs (1 or 2) zero_l0
randab(){
    awk -v l=$1 -v s=$2 -v nc=$3 -v z=$4 'function rnd(){seed=(seed*16807)%2147483647;return seed/2147483647}
	BEGIN{seed=s+1;for(k=0;k<10;k++)rnd();print(l);
	for(i=0;i<=l;i++)for(m=0;m<=i;m++){
	    line="";
	    for(k=0;k<nc;k++){
		a=2*rnd()-1;b=(m==0)?0:2*rnd()-1;
		if(z && i==0){a=0;b=0}
		line=line sprintf("%22.15e %22.15e ",a,b)}
	    print(line)}}'
}
# relative RMS difference of all numbers after the first line
relerr(){
    paste $1 $2 | awk 'NR>1{n=NF/2;for(i=1;i<=n;i++){d=$i-$(i+n);s+=d*d;r+=$(i+n)*$(i+n)}}
	END{if(r>0)printf("%.2e",sqrt(s/r));else print "nan"}'
}
check(){			# label error
    ntest=$((ntest+1))
    if awk -v e=$2 -v t=$tol 'BEGIN{exit !(e!="nan" && e+0 < t+0)}'; then
	printf "PASS %-62s %s\n" "$1" $2
    else
	printf "FAIL %-62s %s\n" "$1" $2
	nfail=$((nfail+1))
    fi
}

randab $lmax 1 1 0 > c.ab
randab $lmax 2 2 1 > cv.ab

# scalar, grid line registered 1 degree grid including the poles
$bdir/shsyn 1 0 s 2> /dev/null < c.ab
$bdir/shana $lmax s 2> /dev/null > a.ab
check "scalar, grid line 1 deg, shsyn sum -> shana default" $(relerr a.ab c.ab)

# scalar, pixel center layout
$bdir/shsyn 1 0 p 0.5 359.5 -89.5 89.5 2> /dev/null < c.ab
$bdir/shana $lmax p 2> /dev/null > a.ab
check "scalar, cell centers 1 deg, shsyn sum -> shana default" $(relerr a.ab c.ab)

# scalar, chirp-z summation (lmax >= 48 by default) on a 0.5 deg grid
randab 60 3 1 0 > c60.ab
$bdir/shsyn 0.5 0 s60 2> /dev/null < c60.ab
$bdir/shana 60 s60 2> /dev/null > a.ab
check "scalar, lmax 60, 0.5 deg, shsyn sum -> shana default" $(relerr a.ab c60.ab)

# scalar, FFT mode output grid
$bdir/shsyn 1 1 f 2> /dev/null < c.ab
$bdir/shana $lmax f 2> /dev/null > a.ab
check "scalar, shsyn FFT -> shana default" $(relerr a.ab c.ab)

# vector field, poloidal and toroidal, grid including the poles
$bdir/shsyn 1 0 3 2> /dev/null < cv.ab
$bdir/shana $lmax vec_p 2> /dev/null > a.ab
check "vector, grid line 1 deg, shsyn sum -> shana default" $(relerr a.ab cv.ab)

# vector field, FFT mode output (cell centers)
$bdir/shsyn 1 1 3 2> /dev/null < cv.ab
$bdir/shana $lmax vec_p 2> /dev/null > a.ab
check "vector, shsyn FFT -> shana default" $(relerr a.ab cv.ab)

# gradient of a scalar: poloidal coefficients sqrt(l(l+1)) A, B
awk 'NR==1{print;l=0;m=0;next}{f=sqrt(l*(l+1));
	printf("%22.15e %22.15e %22.15e %22.15e\n",$1*f,$2*f,0,0);
	m++;if(m>l){l++;m=0}}' c.ab > cg.ab
$bdir/shsyn 1 0 4 2> /dev/null < c.ab
$bdir/shana $lmax vec_p 2> /dev/null > a.ab
check "gradient, shsyn -> shana default (poloidal)" $(relerr a.ab cg.ab)

# power per degree and unit area, sum_m (A^2+B^2)/(2l+1)
$bdir/abconvert 2 < c.ab 2> /dev/null > pw.dat
awk 'BEGIN{l=0;m=0}NR==1{next}{p[l]+=$1^2+$2^2;m++;if(m>l){l++;m=0}}
	END{for(i=0;i<l;i++)printf("%d %.15e\n",i,p[i]/(2*i+1))}' c.ab > pw_ref.dat
check "abconvert power spectrum" $(paste pw.dat pw_ref.dat | awk '{d=$2-$4;s+=d*d;r+=$4*$4}END{printf("%.2e",sqrt(s/r))}')

# physical (output 4) and geodetic (output 9) normalization, both as
# "l m A B": the geodetic coefficients are (-1)^m/sqrt(4 pi) times the
# physical ones (4 pi normalization without the Condon-Shortley phase)
$bdir/abconvert 4 < c.ab 2> /dev/null > phys.dat
$bdir/abconvert 9 < c.ab 2> /dev/null > geod.dat
check "abconvert physical vs geodetic normalization" $(paste phys.dat geod.dat | \
    awk 'BEGIN{f=1/sqrt(16*atan2(1,1))}{s=($2%2)?-f:f;d1=$7-s*$3;d2=$8-s*$4;e+=d1*d1+d2*d2;r+=$7*$7+$8*$8}
	END{if(r>0)printf("%.2e",sqrt(e/r));else print "nan"}')

# model file with two layers; extract_layer at a layer depth returns
# that layer, halfway between layers the linear interpolation
randab $lmax 6 1 0 > c2.ab
( echo 2; echo 1000; cat c2.ab; echo 500; cat c.ab ) > m.m.ab
$bdir/extract_layer m.m.ab 500 2> /dev/null > a.ab
check "extract_layer at a layer depth" $(relerr a.ab c.ab)
paste c.ab c2.ab | awk 'NR==1{print $1;next}{printf("%22.15e %22.15e\n",($1+$3)/2,($2+$4)/2)}' > cmid.ab
$bdir/extract_layer m.m.ab 750 2> /dev/null > a.ab
check "extract_layer between layers (linear)" $(relerr a.ab cmid.ab)

# Legendre functions beyond degree ~1850, where the unscaled recursion
# failed: normalization and orthogonality with Gauss-Legendre quadrature
lt=2500
err=$(for m in 0 600 1200 1800 2400 2500; do $bdir/plotlegendre $lt $m 2 6 2> /dev/null; done | \
    awk 'BEGIN{mx=0}{a=$3+0;b=$4+0;if(a<0)a=-a;if(b<0)b=-b;if(a>mx)mx=a;if(b>mx)mx=b}END{printf("%.2e",mx*1e5)}')
check "Legendre functions l=$lt, 1e5 x max quadrature error" $err

# least squares, only if compiled with LAPACK support
lmls=8
randab $lmls 4 1 0 > cl.ab
$bdir/shsyn 4 0 sl 2> /dev/null < cl.ab
if $bdir/shana $lmls sl 3 2> ls.err > a.ab; then
    check "scalar least squares, grid line 4 deg" $(relerr a.ab cl.ab)
    randab $lmls 5 2 1 > clv.ab
    $bdir/shsyn 4 0 3 0 360 -90 90 2> /dev/null < clv.ab
    $bdir/shana $lmls vec_p 3 2> /dev/null > a.ab
    check "vector least squares, grid line 4 deg" $(relerr a.ab clv.ab)
else
    echo "SKIP least squares (shana not compiled with LAPACK support?)"
fi

cd - > /dev/null
rm -rf $tmp
echo "$ntest tests, $nfail failed"
exit $nfail
