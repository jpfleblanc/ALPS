#!/bin/bash
# The complete calculation at U/t = 2, T/t = 1/3, half filling, with the ALPS programs or with the original ones.
# usage: chain.sh alps|original      Output: $DATA/new_code or $DATA/old_code. For a short trial (the bath is then not converged, which opendf would refuse):
# T1=3 T4=10 ITER=2 KPTS=8 NB=1 EXTRA=--ctaux_bath_tolerance=1 chain.sh alps
set -e; code=$1; : "${DATA:?}" "${CLUSTERS:?}" "${NP:=7}"; T1=${T1:-300}; T4=${T4:-3600}; ITER=${ITER:-12}; KPTS=${KPTS:-32}; last=$((ITER - 1))
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
DF="--kpts=$KPTS --df_sc_cutoff=1e-8 --df_sc_iter=100 --df_sc_mix=0.5"
param() { cat <<P                              # $1 seconds per iteration, $2 iterations, $3 four-point measurement
SC_LOOP=DCA
U=2
t=1
MU=0
BETA=3
N=1024
NMATSUBARA=1024
FLAVORS=2
SEED=42
MAX_TIME=$1
sc.MAX_IT=$2
sc.SELFCONSISTENCY_CONVERGENCE=1e-10
dca.LATTICE=Betts2D-1A
dca.LATTICE_LIBRARY=$CLUSTERS
dca.SITES=1
dca.L=64
dca.G0_OMEGA_INPUT=G0_omega_input
dca.G0_OMEGA_OUTPUT=G0_omega_output
ctaux.THERMALIZATION=1000
ctaux.FOURPOINT_MEAS_TYPE=$3
solver.SOLVER=mpirun -n $NP $SOLVER
solver.INFILE_H5GF=in.h5gf
solver.OUTFILE_H5GF=out.h5gf
P
[ $3 = NONE ] || printf 'ctaux.NOMEGA4=64\nctaux.NOMEGA4_BOSE=3\n'
# The original ctaux needs H and G0_OMEGA_OUTPUT. Its Wang-Landau weights are switched off by a file with unit weights.
[ $code = alps ] || printf 'H=0\nG0_OMEGA_OUTPUT=G0_omega_output\nctaux.NSELF=1024\nTmin=1\nTmax=2\nREAD_WL_FILE=true\n'; }
case $code in
alps) D=$DATA/new_code; LOOP=${ALPS_BIN:?}/dca; SOLVER=$ALPS_BIN/ctaux;;
original) D=$DATA/old_code; LOOP=${ORIGINAL_DMFT:?}; SOLVER=${ORIGINAL_CTAUX:?};;
*) sed -n 2,4p "$0"; exit 1;; esac
mkdir -p "$D"/{1_dmft,2_fourpoint}
cd "$D/1_dmft"; printf '1\n0 0 1\n1 0 1\n' > histogram_final; param $T1 $ITER NONE > dmft.param; "$LOOP" dmft.param > log 2>&1
# one iteration from the converged bath, with the four-point measurement
cd ../2_fourpoint; cp ../1_dmft/histogram_final .; cp ../1_dmft/G0_omega_output G0_omega_input; param $T4 1 MEAS_SPIN_CHANNEL_VERTEX > vertex.param; "$LOOP" vertex.param > log 2>&1
if [ $code = original ]; then
  mkdir -p ../3_vertex ../4_opendf_input
  cd ../3_vertex; "${ORIGINAL_INVERTER:?}" --param ../2_fourpoint/vertex.param --lattice="$CLUSTERS" --sim=../2_fourpoint/sim.h5 --sigma=../1_dmft/selfenergy_$last --lattice_size=1 --lattice_name=Betts2D-1A --task=chi > log 2>&1
  cd ../4_opendf_input; python3 "${ORIGINAL_CONVERTER:?}" --vertex=../3_vertex/vert_F_phpp --gw ../1_dmft/G_omega_$last --sigma ../1_dmft/selfenergy_$last --mu 0 > log 2>&1
fi
for nb in ${NB:-1 4}; do for b in 0 1; do
  mkdir -p ../5_opendf/nb${nb}_bubble$b; cd ../5_opendf/nb${nb}_bubble$b
  if [ $code = alps ]; then "$ALPS_BIN/opendf" --lattice=square $DF --nbosonic=$nb --add_lattice_bubble=$b --output=output.h5 --input_format=ctaux --input=../../2_fourpoint/sim.h5 --ctaux_greens=../../2_fourpoint/Greens_0.h5 --ctaux_one_particle=../../1_dmft/Greens_$last.h5 $EXTRA > log 2>&1
  else "${ORIGINAL_BIN:?}/hub_df_cubic2d" --mu=0 --t=1 $DF --nbosonic=$nb --add_lattice_bubble=$b --output=output.h5 --input=../../4_opendf_input/qmc_output.h5 > log 2>&1; fi
  cd ..
done; done
echo "$code chain finished in $D"
