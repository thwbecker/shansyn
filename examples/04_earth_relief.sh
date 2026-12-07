#!/bin/bash
#
# example 4: power spectrum of Earth's topography (remote data)
#
# downloads GMT's 30 arc minute, grid line registered relief grid
# (@earth_relief_30m_g, from the GMT data server on first use; needs
# an internet connection), expands it to degree 180, which is the
# highest degree for which the default quadrature is exact on this
# grid, computes the power spectrum, and synthesizes a degree 30
# version
#
# usage: 04_earth_relief.sh [binary directory] [work directory] [grid]
#
# grid can be any global geographic grid that GMT can read, e.g. a
# local file instead of the remote data set; it is resampled to a 0.5
# degree grid with grdsample (no filtering)
#
sdir=$(cd $(dirname $0); pwd)
bdir=${1-$sdir/../bin/$(uname -m | awk '{print(tolower($1))}')}
work=${2-$sdir/work/04_earth_relief}
grid=${3-@earth_relief_30m_g}
set -e
bdir=$(cd $bdir; pwd)
mkdir -p $work
cp $sdir/gmt.conf $work/
cd $work

lmax=180
ltrunc=30
# resample to 0/360 longitudes, 0.5 degree grid line registration,
# and convert to km
gmt grdsample $grid -R0/360/-90/90 -I0.5 -fg -Gtmp.grd
gmt grdmath tmp.grd 1000 DIV = topo.grd
rm tmp.grd
$bdir/shana $lmax topo 2> /dev/null > topo.ab
$bdir/abconvert 2 < topo.ab 2> /dev/null > power.dat
$bdir/shana $ltrunc topo 2> /dev/null > topo_l$ltrunc.ab
$bdir/shsyn 0.5 0 topo_l$ltrunc < topo_l$ltrunc.ab 2> /dev/null

gmt begin earth_relief
gmt makecpt -Cgeo -T-8/8
gmt grdimage topo_l$ltrunc.grd -JW0/6 -Bxa60 -Bya30 -B+t"topography, l@-max@- = $ltrunc"
gmt colorbar -DJBC+w4/0.15+o0/0.3 -Bxa2f1+l"km"
awk 'NR>1 && $2>0{print($1,$2)}' power.dat | \
    gmt plot -JX6l/3l -R1/$lmax/1e-6/1 -Bxa1f3+l"degree l" -Bya1pf3+l"power [km@+2@+]" -W1.5p -Y-4.6
gmt end
echo "example 4: results in $work"
