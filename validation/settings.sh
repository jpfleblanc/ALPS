# Edit, then: . ./settings.sh
export ALPS_BIN=/path/to/alps-build/bin        # dca, ctaux, opendf, opendf_atomic (CMake: -DALPS_ENABLE_MPI=ON -DALPS_ENABLE_NFFT=ON)
export CLUSTERS=/path/to/alps/src/apps/dmft/dca/libcluster/cluster.xml
export DATA=/path/to/data                      # all results go here; the complete set needs about 5 GB
export NP=7                                    # MPI processes of ctaux
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
# The original programs. Only needed for the comparisons with them; see README.md for the sources.
# export ORIGINAL_BIN=/path/to/opendf/bin      # hub_df_cubic2d, hub_df_triangular, generate_atomic (CQMP/opendf df9499e)
# export ORIGINAL_DMFT=/path/to/dmft ORIGINAL_CTAUX=/path/to/ctaux_mpi ORIGINAL_INVERTER=/path/to/inverter
# export ORIGINAL_CONVERTER=/path/to/parse_alpscore_data_2024.py
