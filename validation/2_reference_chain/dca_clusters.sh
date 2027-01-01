#!/bin/bash
# DCA self-energies on larger clusters, 8 iterations each. usage: dca_clusters.sh [CLUSTER ...]     Output: $DATA/dca/<cluster>
# The published values come from the original dmft and ctaux_mpi (used if ORIGINAL_DMFT is set). The ALPS programs run the same calculation, but were not used for them.
set -e; : "${DATA:?}" "${CLUSTERS:?}" "${NP:=7}"; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
declare -A T=([4A]=60 [8A]=120 [16B]=240 [18A]=240 [20A]=300 [26B]=480 [32A]=600 [50A]=1200)   # seconds per iteration
if [ -n "$ORIGINAL_DMFT" ]; then LOOP=$ORIGINAL_DMFT; SOLVER=${ORIGINAL_CTAUX:?}; else LOOP=${ALPS_BIN:?}/dca; SOLVER=$ALPS_BIN/ctaux; fi
for c in ${@:-4A 8A 16B 18A 20A 26B 32A 50A}; do
  mkdir -p "$DATA/dca/$c"; cd "$DATA/dca/$c"; printf '1\n0 0 1\n1 0 1\n' > histogram_final
  cat > dca.param <<P
SC_LOOP=DCA
U=2
t=1
MU=0
BETA=3
N=256
NMATSUBARA=256
FLAVORS=2
SEED=42
MAX_TIME=${SECONDS_PER_ITERATION:-${T[$c]}}
sc.MAX_IT=8
sc.SELFCONSISTENCY_CONVERGENCE=1e-10
dca.LATTICE=Betts2D-$c
dca.LATTICE_LIBRARY=$CLUSTERS
dca.SITES=${c%?}
dca.L=64
dca.G0_OMEGA_INPUT=G0_omega_input
dca.G0_OMEGA_OUTPUT=G0_omega_output
ctaux.THERMALIZATION=1000
ctaux.FOURPOINT_MEAS_TYPE=NONE
solver.SOLVER=mpirun -n $NP $SOLVER
solver.INFILE_H5GF=in.h5gf
solver.OUTFILE_H5GF=out.h5gf
P
  [ -z "$ORIGINAL_DMFT" ] || printf 'H=0\nG0_OMEGA_OUTPUT=G0_omega_output\nctaux.NSELF=256\nTmin=1\nTmax=2\nREAD_WL_FILE=true\n' >> dca.param
  "$LOOP" dca.param > log 2>&1; echo "$c done"
done
