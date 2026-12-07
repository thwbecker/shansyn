#!/bin/bash
#
# example 2: poloidal and toroidal parts of a vector field (offline)
#
# - a rigid rotation about an Euler pole (purely toroidal, degree 1),
#   computed with gmt grdmath from u = omega x r
# - plus the gradient of a scalar field (purely poloidal), computed
#   with shsyn (out_mode 4)
# - shana separates the two parts; the toroidal part is synthesized
#   again (shsyn out_mode 3) and compared with the rigid rotation
#
# vector grids: vec_p.grd holds u_phi (east), vec_t.grd holds u_theta
# (south). see doc/conventions.md for the vector harmonics.
#
# usage: 02_vector_field.sh [binary directory] [work directory]
#
sdir=$(cd $(dirname $0); pwd)
bdir=${1-$sdir/../bin/$(uname -m | awk '{print(tolower($1))}')}
work=${2-$sdir/work/02_vector_field}
set -e
bdir=$(cd $bdir; pwd)
mkdir -p $work
cp $sdir/gmt.conf $work/
cd $work

lmax=12
reg="-R0/360/-90/90 -I1"
# Euler pole latitude, longitude (degrees) and rotation rate
latp=60
lonp=30
omega=1
sinlp=$(echo $latp | awk '{print(sin($1*atan2(1,1)/45))}')
coslp=$(echo $latp | awk '{print(cos($1*atan2(1,1)/45))}')
# rigid rotation, u_east = omega (sin(latp) cos(lat) - cos(latp) sin(lat) cos(lon-lonp))
#                 u_north = omega cos(latp) sin(lon-lonp), u_theta = -u_north
gmt grdmath $reg $sinlp Y COSD MUL $coslp Y SIND MUL X $lonp SUB COSD MUL SUB $omega MUL = rot_p.grd
gmt grdmath $reg X $lonp SUB SIND $coslp MUL $omega MUL NEG = rot_t.grd

# gradient of a random scalar field (written by shsyn to vec_p.grd, vec_t.grd)
awk -v l=$lmax 'function rnd(){seed=(seed*16807)%2147483647;return seed/2147483647}
	BEGIN{seed=2+1;for(k=0;k<10;k++)rnd();print(l);
	for(i=0;i<=l;i++)for(m=0;m<=i;m++){
	    a=(rnd()-0.5)/(i+1)^2;b=(m==0)?0:(rnd()-0.5)/(i+1)^2;
	    printf("%22.15e %22.15e\n",a,b)}}' > scalar.ab
$bdir/shsyn 1 0 4 < scalar.ab 2> /dev/null
gmt grdmath vec_p.grd = grad_p.grd
gmt grdmath vec_t.grd = grad_t.grd

# total field
gmt grdmath rot_p.grd grad_p.grd ADD = vec_p.grd
gmt grdmath rot_t.grd grad_t.grd ADD = vec_t.grd

# analysis: lmax, then AP BP AT BT per (l,m) line
$bdir/shana $lmax vec_p 2> /dev/null > total.ab
echo "degree 1 poloidal (AP BP) and toroidal (AT BT) coefficients, m = 0, 1:"
awk 'NR==3 || NR==4' total.ab
# poloidal coefficients of a gradient are sqrt(l(l+1)) times the scalar ones
awk 'NR==FNR{if(FNR>1){l=int((sqrt(8*(FNR-2)+1)-1)/2);f=sqrt(l*(l+1));a[FNR]=$1*f;b[FNR]=$2*f};next}
	FNR>1{d1=$1-a[FNR];d2=$2-b[FNR];s+=d1*d1+d2*d2;r+=a[FNR]^2+b[FNR]^2}
	END{printf("poloidal part vs. gradient of the scalar field, relative RMS error: %.2e\n",sqrt(s/r))}' scalar.ab total.ab
awk 'NR>2{l=int((sqrt(8*(NR-2)+1)-1)/2);if(l>1)s+=$3^2+$4^2;else r+=$3^2+$4^2}
	END{printf("toroidal power above degree 1 relative to degree 1: %.2e\n",s/r)}' total.ab

# synthesis of the toroidal part only, compared with the rigid rotation
awk 'NR==1{print;next}{printf("0 0 %s %s\n",$3,$4)}' total.ab > toroidal.ab
$bdir/shsyn 1 0 3 < toroidal.ab 2> /dev/null
gmt grdmath vec_p.grd rot_p.grd SUB ABS vec_t.grd rot_t.grd SUB ABS MAX = misfit.grd
echo "max |toroidal synthesis - rigid rotation|: $(gmt grdinfo -C misfit.grd | cut -f7)"

# figure: total field and its toroidal part
gmt grdmath grad_p.grd rot_p.grd ADD = tot_e.grd
gmt grdmath grad_t.grd rot_t.grd ADD NEG = tot_n.grd
gmt grdmath rot_t.grd NEG = rot_n.grd
gmt begin vector_field
gmt grdvector tot_e.grd tot_n.grd -R0/360/-75/75 -JW0/6 -Ix15 -Q0.06i+e+n0.25 -Gblack -W0.75p -S4i -Bxa60 -Bya30 -BWesn+t"total field"
gmt grdvector rot_p.grd rot_n.grd -Ix15 -Q0.06i+e+n0.25 -Gblack -W0.75p -S4i -Bxa60 -Bya30 -BWesn+t"toroidal part (rigid rotation)" -Y-3.9
echo $lonp $latp | gmt plot -Sa0.2 -Gred -W0.5p
gmt end
echo "example 2: results in $work"
