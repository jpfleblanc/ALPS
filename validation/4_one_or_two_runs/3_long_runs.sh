#!/bin/bash
# usage: 3_long_runs.sh PARTS_ON SWEEPS_ON PARTS_OFF SWEEPS_OFF (published: 120 1500 90 2650). Two long runs from the frozen bath, each cut into consecutive parts:
# on: with the four-point measurement (NOMEGA4 = 32); off: without it.
. "$(dirname "$0")/params.sh"; cd $W
go() { d=$1; export CTAUX_PARTS=$2 CTAUX_PART_SWEEPS=$3; shift 3; mkdir $d || exit 1; cd $d; common > p.ini
  dca p.ini --dca.G0_OMEGA_INPUT=$W/bath/G0.h5 --dca.G0_OMEGA_OUTPUT=next.h5 --sc.MAX_IT=1 --MAX_TIME=100000 "$@" > log 2>&1; echo "exit $?" > finished; cd ..; }
go on $1 $2 $FOUR --ctaux.NOMEGA4=32
go off $3 $4
(cd bath && sha256sum -c SHA256SUMS)
