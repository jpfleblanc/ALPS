# Long checks of OpenDF in ALPS

The scripts behind the numbers and figures in [pull request 13](https://github.com/jpfleblanc/ALPS/pull/13) and its issues. They are not part of ALPS and do not run in its tests: you start them by hand. Each script begins with its usage.

## Start

```sh
cp settings.sh my_settings.sh      # edit the paths
. ./my_settings.sh
python3 1_diagram_weights/first_second_order.py
```

- **ALPS:** the branch of the pull request, built with `-DALPS_ENABLE_MPI=ON -DALPS_ENABLE_NFFT=ON`. The published results were made with `7944f688f`. On 13 small inputs, `opendf` still gave the same results at `bcec40fca`.
- **Python 3.9 or newer** with numpy, scipy, h5py and matplotlib. `mpirun` for the `ctaux` runs, g++ and Eigen for part 3.
- **The original programs** are only needed to compare with them. They are not included here. Without them, parts 4 and 5, the short checks and the ALPS half of part 2 still run.

| Program | Source |
|---|---|
| `hub_df_cubic2d`, `hub_df_triangular`, `generate_atomic` | [CQMP/opendf](https://github.com/CQMP/opendf) `df9499e` |
| `dmft` | CQMP/DMFT `dcf1f43` |
| `ctaux_mpi` | CTAUX_SUB_NGS `fe58a6a` |
| `inverter` | CQMP/inverter `424dac9` |
| `parse_alpscore_data_2024.py` | the group's converter script, not published |

Times are for 7 processes on an 8-core Ryzen 7 5800X. All `ctaux` runs use seed 42; their results also depend on how many samples fit into the time limit.

## Short checks

| Script | What it checks | Time | Result |
|---|---|---|---|
| `1_diagram_weights/first_second_order.py` | first- and second-order weights against direct sums | 40 s | #3: ALPS 0.99995 and 3e-6, original 0.49998 and 5e-2 |
| `1_diagram_weights/atomic_vertex.py` | atomic vertex against exact diagonalization | 2 s | #3: ALPS 3e-14, original 15 % off at Ω ≠ 0 |
| `1_diagram_weights/divergence.sh` | what is reported without convergence or for a divergent ladder | 10 s | #3: exit codes |
| `3_exact_susceptibilities/spin_field_ed.py "3,2,4 3,0,4"` | DMFT spin susceptibility from a staggered field and exact diagonalization; uses nothing of ALPS | 10 s | 1.8714 at U/t = 2, T/t = 1/3 |
| `3_exact_susceptibilities/dqmc_check.py` | the DQMC program against U = 0 and a 2×2 cluster | 30 s | deviations within the errors |

## 1. Diagram weights, each correction alone (#3)

1. `build_variants.sh ALPS_BUILD variants`: `opendf` with one or both corrections undone (Ninja build, `7944f688f`). 1 minute.
2. `ALPS_BIN=$PWD/variants/weight_undone python3 first_second_order.py`, and the same for the other builds.
3. `same_atom_input.py`: all versions on the Hubbard atom as input. Seconds.
4. `run_variants.sh INPUT variants $DATA/variants`, then `separate.py`: the effect on Σ and the susceptibilities at U/t = 2. 5 minutes. Needs the input file of the original chain (part 2).

## 2. Reference chain at U/t = 2, T/t = 1/3 (#4, #10)

| Step | Time | Gives |
|---|---|---|
| `chain.sh original`, `chain.sh alps` | 2 h each, then `opendf`: 10 to 20 min | `$DATA/old_code`, `$DATA/new_code` |
| `same_input.sh` | 5 min | ALPS `opendf` on the input file of the original chain |
| `dca_clusters.sh` | 7 h, of which 50A 2 h 40 min | `$DATA/dca`, clusters of 4 to 50 sites |
| `compare_g4.py`, `compare_df.py` | seconds | the stage-by-stage numbers in #10 |
| `plot_series.py`, `plot_pr_figure.py`, `plot_pr_cut.py` | seconds | figures 1, 2, 3 |
| `susc.py`, `sigma_maps.py` | seconds | figures 6 and 10 |
| `extrapolate.py` | seconds | DCA for infinite cluster size |

## 3. Exact susceptibilities (#4)

1. `dqmc_runs.sh`: all determinant quantum Monte Carlo chains, about 1.5 hours with 4 at a time. Then `dqmc_result.py`: spin χ(π,π) = 1.846(3).
2. `df_total.py`, `finite_size.py`: DF and DMFT extrapolated in the number of frequencies, 15 minutes. Needs part 2.
3. `exact_figure.py`: figure 7. `pr_figure.py`: figure 7b, the same data with clearer labels: "DMFT" in figure 7 is `opendf` without dual-fermion iterations.

## 4. One `ctaux` run or two, U/t = 6 (#5)

1. Build ALPS `7944f688f` with `ctaux_parts.patch`, which writes one long run in consecutive parts. Set `PARTS_BIN` to its `bin` folder.
2. `1_converge.sh` (8 min), `2_rates.sh` (2 min), `3_long_runs.sh 120 1500 90 2650` (1 h, 1.5 GB).
3. `analyse.py 30` (10 min), then `summary.py`: figure 8.

## 5. Error of G4 and speed (#8, #12)

1. `prepare.sh ALPS_CLONE`: builds `ctaux` before the speed-up, after it, and with the simple error. 10 minutes. Needs `chain.sh alps`.
2. `series.py`, `series.py samples`, `series.py extend`: runs of 10 to 1280 s, about 2 h 15 min on an idle machine, 1.6 GB.
3. `analyse.py`, `figure.py`, `figure_samples.py`, `zero_check.py`: figures 4 and 5, and the ratio of binned to simple error.
4. `series.py speed`: time per sample of the three versions, 10 minutes.
5. `opendf_speed.py INPUT`: `opendf` alone, with MPI (needs a build of the current branch), and the original program. 1 minute for a small input, made for example by `opendf_atomic --U=2 --beta=1 --nfermionic=10 --nbosonic=1 --output=atom.h5` and `EXTRA=--inp_section=atomic`.

**Not reproduced here:**
- The `ctaux` timings of the original code and of the single blocks in #12 were made with time lines added to the sources. For ALPS they are on the branch [`ctaux-speed-timers`](https://github.com/jpfleblanc/ALPS/tree/ctaux-speed-timers).
- The table in #8 was made with another input (five bosonic frequencies). `opendf_speed.py` repeats the comparison, not the exact numbers.
- The U/t = 2 points in figure 8 are typed in from an earlier test.
