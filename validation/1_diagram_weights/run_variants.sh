#!/bin/bash
# The input of the original chain (U/t = 2, T/t = 1/3) through the builds of build_variants.sh. 3 runs side by side, about 5 minutes.
# usage: run_variants.sh INPUT.h5 VARIANTS OUT    e.g. $DATA/old_code/4_opendf_input/qmc_output.h5 variants $DATA/variants
I=$(realpath "$1"); V=$(realpath "$2"); mkdir -p "$3"; O=$(realpath "$3"); export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for v in bubble_undone weight_undone both_undone; do mkdir -p $O/$v
( cd $O/$v; nice $V/$v/opendf --lattice=square --kpts=32 --nbosonic=4 --df_sc_cutoff=1e-8 --df_sc_iter=100 --df_sc_mix=0.5 --add_lattice_bubble=1 --input=$I --output=$O/$v/output.h5 > log 2>&1; echo "exit $?" > finished ) & done; wait
