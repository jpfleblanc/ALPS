"""usage: opendf_speed.py INPUT.h5 [repeats]   Wall time of ALPS opendf alone and with mpirun on 1, 2, 4, 8 processes, and of the original program if $ORIGINAL_BIN is set.
INPUT.h5: a file in the opendf layout, for example $DATA/old_code/4_opendf_input/qmc_output.h5, or from opendf_atomic (see README.md). KPTS, NBOSONIC and EXTRA (more options) come from the environment.
Every program does the same work: converge to 1e-8, then the susceptibilities. Runs one at a time; use an idle machine. Checks that all ALPS runs save the same numbers."""
import os, shutil, statistics, subprocess, sys, tempfile, time
import h5py, numpy as np
inp, rep = os.path.abspath(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 3
opt = [f"--kpts={os.environ.get('KPTS', 32)}", f"--nbosonic={os.environ.get('NBOSONIC', 1)}", "--df_sc_cutoff=1e-8", "--input=" + inp, *os.environ.get("EXTRA", "").split()]
alps = [os.environ["ALPS_BIN"] + "/opendf", "--lattice=square"]; cases = {"ALPS, serial": alps}
# opendf divides its work since beb1f7753; an older or serial build started with mpirun would only repeat it
mpi = b"Running on " in open(alps[0], "rb").read()
if not mpi: print("this opendf has no MPI: serial only")
if mpi and shutil.which("mpirun"): cases |= {f"ALPS, {n} processes": ["mpirun", "--bind-to", "core", "-n", str(n), *alps] for n in (1, 2, 4, 8) if n <= (os.cpu_count() or 1)}
if os.environ.get("ORIGINAL_BIN"): cases["original"] = [os.environ["ORIGINAL_BIN"] + "/hub_df_cubic2d"]
T, S = {c: [] for c in cases}, {}
with tempfile.TemporaryDirectory() as d:
    for r in range(rep):
        for c, cmd in cases.items():
            out = d + "/o.h5"
            if os.path.exists(out): os.remove(out)
            t = time.perf_counter(); p = subprocess.run(cmd + opt + ["--output=" + out], cwd=d, capture_output=True, text=True); T[c].append(time.perf_counter() - t)
            if p.returncode: sys.exit(f"{c}: exit {p.returncode}\n{p.stderr[-800:]}")
            with h5py.File(out) as f: S[c] = f["df/sigma_lat/data"][()]
ref = statistics.median(T["ALPS, serial"])
for c, t in T.items(): print(f"{c:20s} median {statistics.median(t):8.3f} s  [{min(t):.3f}, {max(t):.3f}]  speed-up against serial {ref / statistics.median(t):5.2f}  largest difference in Sigma {abs(S[c] - S['ALPS, serial']).max():.1e}")
