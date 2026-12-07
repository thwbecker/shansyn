#!/bin/bash
#
# run the example scripts
#
# usage: run_all.sh [binary directory] [remote, 0]
#
# remote = 1 also runs the examples that download data (04 and 05)
#
sdir=$(cd $(dirname $0); pwd)
bdir=${1-$sdir/../bin/$(uname -m | awk '{print(tolower($1))}')}
remote=${2-0}
list="01_scalar_field 02_vector_field 03_layered_model 06_legendre"
if [ $remote -eq 1 ]; then
    list="$list 04_earth_relief 05_tomography"
fi
nfail=0
for e in $list; do
    echo "--- $e"
    if ! bash $sdir/$e.sh $bdir; then
	echo "$e failed"
	nfail=$((nfail+1))
    fi
done
exit $nfail
