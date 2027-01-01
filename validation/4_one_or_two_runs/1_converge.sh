#!/bin/bash
# DMFT loop at U/t = 6, T/t = 1/3 without the four-point measurement, then freeze the bath
. "$(dirname "$0")/params.sh"; mkdir -p $W/dmft $W/bath; cd $W/dmft; common > p.ini
dca p.ini --dca.G0_OMEGA_INPUT=start.h5 --dca.G0_OMEGA_OUTPUT=out_bath.h5 --sc.MAX_IT=${ITER:-12} --MAX_TIME=${SECONDS_PER_ITERATION:-40} > log 2>&1; echo "exit $?" > finished
cp out_bath.h5 ../bath/G0.h5; (cd ../bath; sha256sum G0.h5 > SHA256SUMS)
