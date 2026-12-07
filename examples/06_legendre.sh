#!/bin/bash
#
# example 6: fully normalized associated Legendre functions at high
# degree (offline)
#
# (a) X_lm(theta) for l = 4000 and several m, scaled to their maximum
# (b) log10 |X_lm| for l = 4000, m = 3000; shaded where the starting
#     value of the recursion, P_mm = sin(theta)^m / (2 sqrt(pi)),
#     is below the smallest normalized double (~2.2e-308). Versions
#     before 2026 underflowed there and returned zero or inaccurate
#     values, also where X_lm itself is of order one. The current
#     version carries a separate power of two exponent.
# (c) 2 pi int X_lm^2 dx - 1, computed with an l+1 point
#     Gauss-Legendre quadrature (exact for this product), for l =
#     1000...4000 and all m
#
# uses plotlegendre form 5 (evenly spaced colatitudes) and form 6
# (quadrature check)
#
# usage: 06_legendre.sh [binary directory] [work directory]
#
sdir=$(cd $(dirname $0); pwd)
bdir=${1-$sdir/../bin/$(uname -m | awk '{print(tolower($1))}')}
work=${2-$sdir/work/06_legendre}
set -e
bdir=$(cd $bdir; pwd)
mkdir -p $work
cp $sdir/gmt.conf $work/
cd $work

l=4000
mlist="0 1000 2000 3000 3900"
# about 20 points per wavelength at the equator
n=$((10*l+1))

# (a) profiles, scaled to their maximum absolute value
for m in $mlist; do
    $bdir/plotlegendre $l $m $n 5 2> /dev/null > x.$m.dat
    awk 'BEGIN{mx=0}{v=$2+0;if(v<0)v=-v;if(v>mx)mx=v}END{print mx}' x.$m.dat > max.$m
done
# (b) log10 of the absolute value, and the underflow band of the
# unscaled recursion, log10(sin(theta)^m/(2 sqrt(pi))) < log10(2.2e-308)
mb=3000
awk '{v=$2+0;if(v<0)v=-v;if(v>0)print($1,log(v)/log(10))}' x.$mb.dat > log.$mb.dat
awk -v m=$mb 'BEGIN{d2r=atan2(1,1)/45;lim=-307.65266-log(0.5/sqrt(4*atan2(1,1)))/log(10);
	for(t=0.01;t<90;t+=0.01)if(m*log(sin(t*d2r))/log(10)>=lim){print t;exit}}' > tc.dat
tc=$(cat tc.dat)
# (c) quadrature check for all degrees l in the list, m sampled
for lq in 1000 2000 3000 4000; do
    for i in $(seq 0 16); do
	m=$((i*lq/16))
	if [ $m -gt $lq ]; then m=$lq; fi
	$bdir/plotlegendre $lq $m 2 6 2> /dev/null
    done > check.$lq.dat
done
echo "largest |2 pi int X_lm^2 dx - 1|: $(cat check.*.dat | awk 'BEGIN{mx=0}{v=$3+0;if(v<0)v=-v;if(v>mx)mx=v}END{printf("%.2e",mx)}')"
echo "largest |2 pi int X_lm X_l-1,m dx|: $(cat check.*.dat | awk 'BEGIN{mx=0}{v=$4+0;if(v<0)v=-v;if(v>mx)mx=v}END{printf("%.2e",mx)}')"

gmt begin legendre
# (a)
gmt basemap -JX6/3 -R0/180/-1.2/10.8 -Bxa30f10+l"colatitude [@.]" -Byf1 -BWSen+t"X@-lm@- for l = $l, scaled to their maximum"
off=0
for m in $mlist; do
    awk -v f=$(cat max.$m) -v o=$off '{print($1,$2/f+o)}' x.$m.dat | gmt plot -W0.25p
    echo "181 $off m = $m" | gmt text -F+jLM+f10p -N
    off=$((off+2))
done
# (b)
gmt basemap -JX6/2.5 -R0/90/-330/10 -Bxa15f5+l"colatitude [@.]" -Bya100f50+l"log@-10@-|X@-lm@-|" -BWSen+t"l = $l, m = $mb" -Y-3.9
echo -e "0 -330\n$tc -330\n$tc 10\n0 10" | gmt plot -Glightgray
echo -e "0 -307.65\n90 -307.65" | gmt plot -W0.75p,-
gmt plot log.$mb.dat -W0.5p
echo "2 -300 smallest normal double" | gmt text -F+jLB+f9p
echo "$tc -60 unscaled recursion underflows " | gmt text -F+jRM+f9p
# (c)
gmt basemap -JX6/2.5l -R0/1/1e-16/1e-10 -Bxa0.2f0.1+l"m/l" -Bya1pf3+l"|2@~p@~@~\362@~X@-lm@-@+2@+dx - 1|" -BWSen+t"normalization, Gauss-Legendre quadrature" -Y-3.6
sym=(c s t i)
col=("#0072BD" "#D95319" "#77AC30" "#7E2F8E")
k=0
for lq in 1000 2000 3000 4000; do
    awk -v l=$lq '{v=$3+0;if(v<0)v=-v;if(v<1e-16)v=1e-16;print($2/l,v)}' check.$lq.dat | \
	gmt plot -S${sym[$k]}0.08i -G${col[$k]} -W0.25p
    echo "0.03 $(echo $k | awk '{print 3e-11/10^(0.5*$1)}') l = $lq" | gmt text -F+jLM+f9p -N
    echo "0.015 $(echo $k | awk '{print 3e-11/10^(0.5*$1)}')" | gmt plot -S${sym[$k]}0.08i -G${col[$k]} -W0.25p
    k=$((k+1))
done
gmt end
echo "example 6: results in $work"
