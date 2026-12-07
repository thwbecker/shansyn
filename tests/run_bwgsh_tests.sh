#!/bin/bash
#
# round trip tests for the bwgsh programs: random scalar, 2phi, and
# 4phi coefficients are expanded on a grid with gsh2xyz and recovered
# with xyz2gsh (least squares, no damping) and xyz2gsh_quad
# (quadrature); the two are also compared with each other, and
# xyz2gsh_quad is checked for a field with power above lmax, for which
# it should return the exact (truncated) coefficients; the output of
# gsh2xyz_fast is compared with that of gsh2xyz
#
# usage: run_bwgsh_tests.sh [binary directory]
#
# the bwgsh binaries are built with "cd bwgsh; make" and written to
# bin/$ARCH/, as for the main Makefile
#
bdir=${1-bin/$(uname -m | awk '{print(tolower($1))}')}
tol=1e-10
if [ ! -x $bdir/gsh2xyz ] || [ ! -x $bdir/xyz2gsh ] || [ ! -x $bdir/xyz2gsh_quad ] || [ ! -x $bdir/gsh2xyz_fast ]; then
    echo "$0: need gsh2xyz, gsh2xyz_fast, xyz2gsh, and xyz2gsh_quad in $bdir"
    exit 1
fi
bdir=$(cd $bdir; pwd)
tmp=$(mktemp -d)
cd $tmp
nfail=0
ntest=0
# relative RMS difference of the coefficients after the header line,
# comparing the first n values of the second file with the first
relerr(){
    awk 'NR==FNR{if(FNR>1)for(i=1;i<=NF;i++)c[++n]=$i;next}FNR>1{for(i=1;i<=NF;i++){k++;d=$i-c[k];s+=d*d;r+=c[k]^2}}
	END{if(r>0)printf("%.2e",sqrt(s/r));else print "nan"}' $1 $2
}
check(){			# label error
    ntest=$((ntest+1))
    if awk -v e=$2 -v t=$tol 'BEGIN{exit !(e!="nan" && e+0 < t+0)}'; then
	printf "PASS %-50s %s\n" "$1" $2
    else
	printf "FAIL %-50s %s\n" "$1" $2
	nfail=$((nfail+1))
    fi
}
for case in "0 8 4" "2 8 4" "4 8 4" "0 16 3" "2 16 3" "4 16 3"; do
    set -- $case
    alpha=$1
    lmax=$2
    dx=$3
    # coefficients: lmax alpha, then ncoef values
    awk -v l=$lmax -v a=$alpha 'function rnd(){seed=(seed*16807)%2147483647;return seed/2147483647}
	BEGIN{seed=l*7+a+1;for(k=0;k<10;k++)rnd();
	n=(a==0)?(l+1)^2:((a==2)?(l-1)*(2*l+6):(l-3)*(2*l+10));
	print l,a;for(i=0;i<n;i++)printf("%22.15e\n",2*rnd()-1)}' > m.gsh
    printf "m.gsh\n$dx\n1\n-1\n" | $bdir/gsh2xyz > /dev/null 2>&1
    printf "$lmax\n$alpha\nm.gsh.xyz\nout.gsh\n0\n0\n" | $bdir/xyz2gsh > /dev/null 2>&1
    printf "$lmax\n$alpha\nm.gsh.xyz\nout_q.gsh\n" | $bdir/xyz2gsh_quad > /dev/null 2>&1
    check "xyz2gsh, term $alpha, lmax $lmax, $dx deg grid" $(relerr m.gsh out.gsh)
    check "xyz2gsh_quad, term $alpha, lmax $lmax, $dx deg grid" $(relerr m.gsh out_q.gsh)
    check "xyz2gsh_quad vs xyz2gsh, term $alpha, lmax $lmax" $(relerr out.gsh out_q.gsh)
    rm -f m.gsh m.gsh.xyz out.gsh out_q.gsh
done
# power above lmax: model to degree 16, analysis to degree 8
for alpha in 0 2 4; do
    awk -v l=16 -v a=$alpha 'function rnd(){seed=(seed*16807)%2147483647;return seed/2147483647}
	BEGIN{seed=a+5;for(k=0;k<10;k++)rnd();
	n=(a==0)?(l+1)^2:((a==2)?(l-1)*(2*l+6):(l-3)*(2*l+10));
	print l,a;for(i=0;i<n;i++)printf("%22.15e\n",2*rnd()-1)}' > m.gsh
    printf "m.gsh\n3\n1\n-1\n" | $bdir/gsh2xyz > /dev/null 2>&1
    printf "8\n$alpha\nm.gsh.xyz\nout_q.gsh\n" | $bdir/xyz2gsh_quad > /dev/null 2>&1
    check "xyz2gsh_quad, term $alpha, power to 16, lmax 8" $(relerr m.gsh out_q.gsh)
    # gsh2xyz_fast: same coordinates, values relative to the maximum
    mv m.gsh.xyz slow.xyz
    printf "m.gsh\n3\n1\n-1\n" | $bdir/gsh2xyz_fast > /dev/null 2>&1
    err=$(paste slow.xyz m.gsh.xyz | awk '{n=NF/2;if($1!=$(n+1)||$2!=$(n+2))bad=1;
	for(i=3;i<=n;i++){d=$i-$(i+n);if(d<0)d=-d;v=$i<0?-$i:$i;if(d>md)md=d;if(v>mx)mx=v}}
	END{if(bad||NR==0)print "nan";else printf("%.2e",md/mx)}')
    check "gsh2xyz_fast vs gsh2xyz, term $alpha, lmax 16" $err
    rm -f m.gsh m.gsh.xyz out_q.gsh slow.xyz
done
cd - > /dev/null
rm -rf $tmp
echo "$ntest tests, $nfail failed"
exit $nfail
