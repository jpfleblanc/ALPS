#!/bin/bash
# Builds the three versions of ctaux, each with sampling_time.patch (time limit on the sampling and sample counts, nothing else), and writes the solver input.
# usage: prepare.sh ALPS_CLONE [CMake options]   ALPS_CLONE: clone of jpfleblanc/ALPS. Needs $DATA/new_code/1_dmft (chain.sh alps) for the converged bath.
# A: before the speed-up, B: faster binning, C: B with the option of a simple error for G4. Both changes are in the OpenDF branch now.
set -e; R=$(realpath "$1"); shift; here=$(cd "$(dirname "$0")" && pwd); O=${DATA:?}/g4_error; : "${CLUSTERS:?}"; mkdir -p "$O/input"; cd "$O"
for v in A:7944f688f B:0854c7bc2 C:b82c43e1e; do
  [ -d src ] || git -C "$R" worktree add --detach "$O/src" ${v#*:}
  (cd src; git checkout -q -- .; git checkout -q --detach ${v#*:}; git apply "$here/sampling_time.patch")
  [ -e build/CMakeCache.txt ] || cmake -S src -B build -DCMAKE_BUILD_TYPE=Release -DALPS_BUILD_APPLICATIONS=ON -DALPS_BUILD_TESTING=OFF -DALPS_ENABLE_MPI=ON -DALPS_ENABLE_NFFT=ON -DALPS_ENABLE_OPENMP=OFF "$@"
  cmake --build build -j ${JOBS:-4} --target ctaux; mkdir -p bin/${v%%:*}; cp -a build/bin/ctaux build/lib/*.so* bin/${v%%:*}/
done
cd input; cat > common.param <<P
SC_LOOP=DCA
U=2
t=1
MU=0
BETA=3
N=1024
NMATSUBARA=1024
FLAVORS=2
MAX_TIME=36000
dca.LATTICE=Betts2D-1A
dca.LATTICE_LIBRARY=$CLUSTERS
dca.SITES=1
dca.L=64
solver.INFILE_H5GF=in.h5gf
solver.OUTFILE_H5GF=out.h5gf
P
# dca writes the solver input and starts a "solver" that only keeps it; dca then stops with an error, which is expected
printf '#!/bin/sh\ncp in.h5gf kept.h5gf; exit 1\n' > keep.sh; chmod +x keep.sh; cp "$DATA/new_code/1_dmft/G0_omega_output" bath.h5
"${ALPS_BIN:?}/dca" common.param --solver.SOLVER=./keep.sh --dca.G0_OMEGA_INPUT=bath.h5 --dca.G0_OMEGA_OUTPUT=next.h5 --sc.MAX_IT=1 --ctaux.THERMALIZATION=0 > dca.log 2>&1 || true
mv kept.h5gf in.h5gf
# ctaux wants these keys of dca to exist, but does not use them
printf 'solver.SOLVER=none\ndca.G0_OMEGA_INPUT=unused\ndca.G0_OMEGA_OUTPUT=unused\nsc.MAX_IT=1\n' >> common.param
 echo "ready in $O"
