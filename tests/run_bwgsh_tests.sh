#!/bin/bash
#
# round trip tests for the bwgsh programs: random scalar, 2phi, and
# 4phi coefficients are expanded on a grid with gsh2xyz and recovered
# with xyz2gsh (least squares, no damping)
#
# usage: run_bwgsh_tests.sh [binary directory]
#
# the bwgsh binaries are built with "cd bwgsh; make" and written to bin/
#
bdir=${1-bin}
tol=1e-10
if [ ! -x $bdir/gsh2xyz ] || [ ! -x $bdir/xyz2gsh ]; then
    echo "$0: need gsh2xyz and xyz2gsh in $bdir"
    exit 1
fi
bdir=$(cd $bdir; pwd)
tmp=$(mktemp -d)
cd $tmp
nfail=0
ntest=0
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
    err=$(awk 'NR==FNR{if(FNR>1)c[++n]=$1;next}FNR>1{for(i=1;i<=NF;i++){k++;d=$i-c[k];s+=d*d;r+=c[k]^2}}
	END{if(r>0)printf("%.2e",sqrt(s/r));else print "nan"}' m.gsh out.gsh)
    ntest=$((ntest+1))
    if awk -v e=$err -v t=$tol 'BEGIN{exit !(e!="nan" && e+0 < t+0)}'; then
	printf "PASS %-50s %s\n" "term $alpha, lmax $lmax, $dx deg grid" $err
    else
	printf "FAIL %-50s %s\n" "term $alpha, lmax $lmax, $dx deg grid" $err
	nfail=$((nfail+1))
    fi
    rm -f m.gsh m.gsh.xyz out.gsh
done
cd - > /dev/null
rm -rf $tmp
echo "$ntest tests, $nfail failed"
exit $nfail
