# common settings, sourced by the scripts of this folder
# PARTS_BIN: bin folder of an ALPS build with ctaux_parts.patch applied (git apply, made for 7944f688f)
W=${DATA:?}/one_or_two; : "${PARTS_BIN:?}" "${CLUSTERS:?}" "${NP:=7}"; mkdir -p $W
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PATH=$PARTS_BIN:$PATH
common() { cat <<P
BETA=3
MU=0
U=6
t=1
N=1024
NMATSUBARA=1024
SEED=42
dca.LATTICE=Betts2D-1A
dca.LATTICE_LIBRARY=$CLUSTERS
dca.SITES=1
dca.L=64
ctaux.THERMALIZATION=1000
solver.SOLVER=mpirun -n $NP $PARTS_BIN/ctaux
solver.INFILE_H5GF=in.h5
solver.OUTFILE_H5GF=out.h5
P
}
FOUR="--ctaux.FOURPOINT_MEAS_TYPE=MEAS_SPIN_CHANNEL_VERTEX --ctaux.FOURPOINT_CHANNELS=PH --ctaux.NOMEGA4_BOSE=3"
