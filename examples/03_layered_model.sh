#!/bin/bash
#
# example 3: layered spherical harmonic models (offline)
#
# builds two synthetic, tomography-style models in the .m.ab format
# (see doc/file_formats.md) and uses the model tools:
#   extract_model_depths, extract_layer, cmodelpower, cmodelcorr,
#   cradialcorr
#
# model 1: at each depth z, a mix of a "shallow" and a "deep" random
#          field, weights depending linearly on z
# model 2: model 1 plus white (flat spectrum) noise whose amplitude
#          increases with depth
#
# usage: 03_layered_model.sh [binary directory] [work directory]
#
sdir=$(cd $(dirname $0); pwd)
bdir=${1-$sdir/../bin/$(uname -m | awk '{print(tolower($1))}')}
work=${2-$sdir/work/03_layered_model}
set -e
bdir=$(cd $bdir; pwd)
mkdir -p $work
cp $sdir/gmt.conf $work/
cd $work

lmax=20
# random coefficients: seed, amplitude exponent
randab(){
    awk -v l=$lmax -v s=$1 -v p=$2 'function rnd(){seed=(seed*16807)%2147483647;return seed/2147483647}
	BEGIN{seed=s+1;for(k=0;k<10;k++)rnd();print(l);
	for(i=0;i<=l;i++)for(m=0;m<=i;m++){
	    a=(rnd()-0.5)/(i+1)^p;b=(m==0)?0:(rnd()-0.5)/(i+1)^p;
	    printf("%15.7e %15.7e\n",a,b)}}'
}
randab 1 1.0 > shallow.ab
randab 2 1.5 > deep.ab
randab 3 0.0 > noise.ab
# discrete layers have to be sorted from the largest depth to the smallest
depths="2850 2500 2000 1500 1000 700 400 200 100"
nl=$(echo $depths | wc -w)
for mod in 1 2; do
    echo $nl > model$mod.m.ab
    for z in $depths; do
	echo $z >> model$mod.m.ab
	paste shallow.ab deep.ab noise.ab | awk -v z=$z -v mod=$mod \
	    'NR==1{print($1);next}{f=z/2850;n=(mod==2)?0.03*(1+z/1000):0;
	     printf("%15.7e %15.7e\n",(1-f)*$1+f*$3+n*$5,(1-f)*$2+f*$4+n*$6)}' >> model$mod.m.ab
    done
done

echo "model depths: $($bdir/extract_model_depths model1.m.ab 2> /dev/null | awk '{printf("%s ",$2)}')"
# a layer at 1200 km, interpolated linearly between 1500 and 1000 km
$bdir/extract_layer model1.m.ab 1200 2> /dev/null > layer1200.ab
$bdir/shsyn 1 0 layer1200 < layer1200.ab 2> /dev/null
# RMS and power per degree as a function of depth
$bdir/cmodelpower model1.m.ab 100 2800 100 2> /dev/null > power1.dat
# correlation of the two models as a function of depth, columns are
# depth rms_1 rms_2 r_tot r_8 r_20 r_tot^w r_1 ... r_lmax
$bdir/cmodelcorr model1.m.ab model2.m.ab 100 2800 100 2> /dev/null > corr12.dat
# radial correlation function of model 1, z_1 z_2 r_8 r_20 r_total
$bdir/cradialcorr model1.m.ab 1 100 2800 100 2> /dev/null > radcorr1.dat

gmt begin layered_model
gmt grd2cpt layer1200.grd -Croma -E21 -Z -D
gmt grdimage layer1200.grd -JW0/6 -Bxa60 -Bya30 -B+t"model 1 at 1200 km"
gmt colorbar -DJBC+w4/0.15+o0/0.3 -Bxaf
awk '{print($4,$1)}' corr12.dat | gmt plot -JX2.5/-3.5 -R0/1/0/2900 -Bxa0.5f0.1+l"correlation" -Bya500f100+l"depth [km]" -W1.5p -Y-4.6
awk '{print($5,$1)}' corr12.dat | gmt plot -W1p,-
echo "0.05 2750 r@-tot@- (solid), r@-8@- (dashed)" | gmt text -F+jLM+f10p
awk '$1!="total"{print($3,$1)}' power1.dat | gmt plot -JX2.5/-3.5 -R0/0.5/0/2900 -Bxa0.2f0.1+l"RMS" -Bya500f100 -BwESn -W1.5p -X3.3
gmt end
echo "example 3: results in $work"
