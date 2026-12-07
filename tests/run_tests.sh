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
    awk -v l=$1 -v s=$2 -v nc=$3 -v z=$4 'BEGIN{srand(s);print(l);
	for(i=0;i<=l;i++)for(m=0;m<=i;m++){
	    line="";
	    for(k=0;k<nc;k++){
		a=2*rand()-1;b=(m==0)?0:2*rand()-1;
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
