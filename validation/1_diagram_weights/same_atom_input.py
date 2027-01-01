# SPDX-License-Identifier: MIT
"""usage: same_atom_input.py   ($ALPS_BIN, $ORIGINAL_BIN; optional $BOTH_UNDONE: folder variants/both_undone of build_variants.sh)
Original program, ALPS, and ALPS with both corrections undone on one identical input: the Hubbard atom as impurity,
written by opendf_atomic. If the last one reproduces the original, nothing else changed the numbers.
"""
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

from dfio import read, run

NAMES = ("sigma_d", "sigma_lat", "glat", "gloc", "spin_susc_W0.000000_k", "charge_susc_W0.000000_k",
         "delta_update")


def one(c, which, d):
    """Fields of one program for one case, or its refusal."""
    tag = f"{d}/{c['U']}_{c['beta']}_{which}"
    os.makedirs(tag)  # the programs write a convergence file into the working directory
    env = dict(os.environ, ALPS_BIN=os.environ["BOTH_UNDONE"] if which == "undone" else os.environ["ALPS_BIN"])
    try:
        run("original" if which == "original" else "ALPS", "square", c["inp"], tag + "/out.h5", env=env,
            inp_section="atomic", kpts=8, nbosonic=c["nb"], df_sc_cutoff=1e-12, df_sc_iter=60)
    except RuntimeError as e:
        return str(e).splitlines()[0]
    return {n: read(tag + "/out.h5", "/df/" + n) for n in NAMES}


def main():
    cases = [dict(U=2, beta=1, nb=4), dict(U=4, beta=1, nb=1)]
    programs = ("original", "ALPS") + (("undone",) if os.environ.get("BOTH_UNDONE") else ())
    bad = 0
    with tempfile.TemporaryDirectory() as d, ThreadPoolExecutor(4) as pool:
        for i, c in enumerate(cases):
            c["inp"] = f"{d}/in{i}.h5"
            subprocess.run([os.environ["ALPS_BIN"] + "/opendf_atomic", f"--U={c['U']}", f"--beta={c['beta']}",
                            "--nfermionic=10", f"--nbosonic={c['nb']}", f"--output={c['inp']}"], check=True,
                           stdout=subprocess.DEVNULL)
        jobs = {(i, w): pool.submit(one, c, w, d) for i, c in enumerate(cases) for w in programs}
        for i, c in enumerate(cases):
            r = {w: jobs[i, w].result() for w in programs}
            print(f"U={c['U']} beta={c['beta']} nbosonic={c['nb']}")
            refused = [w for w in programs if isinstance(r[w], str)]
            if refused:
                for w in programs:
                    print(f"  {w}: " + (r[w] if w in refused else "exit code 0, results written, max|spin susc| = "
                                        f"{abs(r[w][NAMES[4]]).max():.3g}, min = {r[w][NAMES[4]].real.min():.3g}"))
                bad |= i < 2
                continue
            for n in NAMES:
                dev = lambda a, b: abs(r[a][n] - r[b][n]).max() / abs(r[b][n]).max()
                line = f"  {n:24s} ALPS against original {dev('ALPS', 'original'):.2e}"
                if "undone" in programs:
                    line += f"   both undone against original {dev('undone', 'original'):.2e}"
                    bad |= dev("undone", "original") > 1e-8
                print(line)
    return int(bad)


if __name__ == "__main__":
    sys.exit(main())
