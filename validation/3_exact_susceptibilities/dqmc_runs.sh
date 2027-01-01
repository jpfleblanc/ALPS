#!/bin/bash
# All DQMC chains behind the exact values, JOBS (4) at a time. Results: $DATA/exact/dqmc_data
# Build first: g++ -O3 -march=native -std=c++17 -I /usr/include/eigen3 dqmc.cpp -o dqmc
cd "$(dirname "$0")"; P=$PWD/dqmc; D=${DATA:?}/exact/dqmc_data; [ -x "$P" ] || { sed -n 3p "$0"; exit 1; }; mkdir -p "$D"; export P D OMP_NUM_THREADS=1
# columns: L beta slices warmup sweeps_per_block blocks seed name
grep -v '^#' <<L | xargs -P ${JOBS:-4} -L 1 sh -c 'nice $P $0 $1 2 $2 $3 $4 $5 $6 > $D/$7.txt'
12 3 30 200 20 120 1 L12_b3_S30
12 3 60 200 20 60 1 L12_b3_S60
12 3 60 200 20 90 2 L12_b3_S60_seed2
12 3 60 200 20 90 3 L12_b3_S60_seed3
16 3 30 100 10 60 1 L16_b3_S30
16 3 60 100 10 43 2 L16_b3_S60_seed2
8 3 30 300 50 120 1 L8_b3_S30
8 3 60 300 50 120 1 L8_b3_S60
8 2 20 300 50 120 1 L8_b2_S20
8 2 40 300 50 120 1 L8_b2_S40
12 2 20 200 20 100 1 L12_b2_S20
L
