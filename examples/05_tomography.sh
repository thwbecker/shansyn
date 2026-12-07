#!/bin/bash
#
# example 5: comparison of two seismic tomography models (remote data)
#
# downloads two shear wave velocity models in the .m.ab format from the
# SEATREE repository on GitHub (needs an internet connection and curl;
# see that repository for the model references), maps them at 2800 km
# depth, and computes their correlation as a function of depth
#
# usage: 05_tomography.sh [binary directory] [work directory] [model 1] [model 2]
#
# model 1 and 2 are file names in the SEATREE tomography directory, or
# local files
#
sdir=$(cd $(dirname $0); pwd)
bdir=${1-$sdir/../bin/$(uname -m | awk '{print(tolower($1))}')}
work=${2-$sdir/work/05_tomography}
mod1=${3-s40rts.31.m.ab}
mod2=${4-semucb-wm1.31.m.ab}
url=https://raw.githubusercontent.com/thwbecker/seatree/master/legacy/python/data/hc/tomography
set -e
bdir=$(cd $bdir; pwd)
mkdir -p $work
cp $sdir/gmt.conf $work/
for m in $mod1 $mod2; do
    if [ -s $m ]; then
	cp $m $work/
    elif [ ! -s $work/$(basename $m) ]; then
	curl -sfL -o $work/$m $url/$m
    fi
done
mod1=$(basename $mod1)
mod2=$(basename $mod2)
cd $work

z=2800
for m in $mod1 $mod2; do
    $bdir/extract_layer $m $z 2> /dev/null > $m.$z.ab
    $bdir/shsyn 1 0 $m.$z < $m.$z.ab 2> /dev/null
done
# depth rms_1 rms_2 r_tot r_8 r_20 r_tot^w r_1 ... r_lmax
$bdir/cmodelcorr $mod1 $mod2 100 2850 50 2> /dev/null > corr.dat

gmt begin tomography
gmt makecpt -Cvik -T-2/2 -I
gmt grdimage $mod1.$z.grd -JW0/4.5 -Bxa60 -Bya30 -B+t"$mod1"
gmt grdimage $mod2.$z.grd -Bxa60 -Bya30 -B+t"$mod2" -Y-3.1
gmt colorbar -DJBC+w3.5/0.15+o0/0.3 -Bxa1f0.5+l"@~d@~v@-S@- at $z km"
awk '{print($4,$1)}' corr.dat | gmt plot -JX2/-5.25 -R0/1/0/2900 -Bxa0.5f0.1+l"correlation" -Bya500f100+l"depth [km]" -BWeSn -W1.5p -X5.2
awk '{print($5,$1)}' corr.dat | gmt plot -W1p,-
echo "0.05 2750 r@-tot@- (solid), r@-8@- (dashed)" | gmt text -F+jLM+f9p
gmt end
echo "example 5: results in $work"
