#!/bin/bash
# ALPS opendf on the input file of the original chain, so that only the dual-fermion programs differ. At most 4 runs at a time, about 5 minutes each.
# usage: same_input.sh       needs $DATA/old_code from "chain.sh original"; output: $DATA/same_input
set -e; I=${DATA:?}/old_code/4_opendf_input/qmc_output.h5; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; [ -r "$I" ]
for nb in 1 4; do for b in 0 1; do d=$DATA/same_input/nb${nb}_bubble$b; mkdir -p "$d"
  (cd "$d"; "${ALPS_BIN:?}/opendf" --lattice=square --kpts=32 --df_sc_cutoff=1e-8 --df_sc_iter=100 --df_sc_mix=0.5 --nbosonic=$nb --add_lattice_bubble=$b --input="$I" --output=output.h5 > log 2>&1; echo "nb=$nb bubble=$b exit $?") &
done; done; wait
