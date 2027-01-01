#!/bin/bash
# time per sample: all ranks, parts of equal sweeps, the three settings alternated
. "$(dirname "$0")/params.sh"; cd $W; mkdir -p rates
one() { d=rates/$1_$2; rm -rf $d; mkdir $d; cd $d; common > p.ini; export CTAUX_PARTS=3 CTAUX_PART_SWEEPS=$3; shift 3
  dca p.ini --dca.G0_OMEGA_INPUT=$W/bath/G0.h5 --dca.G0_OMEGA_OUTPUT=next.h5 --sc.MAX_IT=1 --MAX_TIME=3600 "$@" > log 2>&1; cd ../..; echo "$d load $(cut -d' ' -f1 /proc/loadavg) $(grep 'ends at' $d/log | sed 's/.*at//' | tr '\n' ' ')"; }
for r in ${REPEATS:-1 2 3}; do one off $r ${A:-400}; one N32 $r ${B:-150} $FOUR --ctaux.NOMEGA4=32; one N64 $r ${C:-40} $FOUR --ctaux.NOMEGA4=64; done
