# SPDX-License-Identifier: MIT
"""usage: atomic_vertex.py   ($ALPS_BIN, and $ORIGINAL_BIN to check the original program as well)
Vertex of the Hubbard atom written by the generators against exact diagonalization.

The two-particle Green's function is integrated over the time-ordered simplex exactly: the
integral over beta > ta > tb > tc > 0 of exp(a ta + b tb + c tc) is a divided difference of
exp, taken from the exponential of a bidiagonal 4x4 matrix, which is regular for degenerate
energies. No analytic vertex formula is used.
"""
import itertools
import os
import subprocess
import sys
import tempfile

import h5py
import numpy as np
from scipy.linalg import expm

from dfio import read

PROGRAMS = [("ALPS", os.path.join(os.environ["ALPS_BIN"], "opendf_atomic"))]
if os.environ.get("ORIGINAL_BIN"):
    PROGRAMS.append(("original", os.path.join(os.environ["ORIGINAL_BIN"], "generate_atomic")))


def exact_vertex(U, beta, nf, nb):
    # basis |n_up, n_dn>, c_dn with the Jordan-Wigner sign
    a, z, one = np.array([[0, 1], [0, 0]], float), np.diag([1.0, -1]), np.eye(2)
    c = [np.kron(a, one), np.kron(z, a)]
    n = [x.T @ x for x in c]
    E = np.diag(U * (n[0] - 0.5 * np.eye(4)) @ (n[1] - 0.5 * np.eye(4)))
    boltz = np.exp(-beta * E)
    Z = boltz.sum()
    w = lambda m: (2 * m + 1) * np.pi / beta

    def g(m):  # -<T c c+>
        return sum(c[0][i, j] ** 2 * (boltz[i] + boltz[j]) / Z / (1j * w(m) + E[i] - E[j])
                   for i in range(4) for j in range(4))

    def g4(s, n1, m, n2):  # int d^3tau <T c_up(w1) c+_up(w1+W) c_s(w2+W) c+_s(w2; tau=0)>
        ops = [(c[0], w(n1)), (c[0].T, -w(n1 + m)), (c[s], w(n2 + m))]
        last, tot = c[s].T, 0
        for perm in itertools.permutations(range(3)):
            sign = np.linalg.det(np.eye(3)[list(perm)])
            (A, wa), (B, wb), (C, wc) = (ops[p] for p in perm)
            for i, j, k, l in itertools.product(range(4), repeat=4):
                amp = A[i, j] * B[j, k] * C[k, l] * last[l, i]
                if amp == 0:
                    continue
                xa = E[i] - E[j] + 1j * wa
                xb = xa + E[j] - E[k] + 1j * wb
                xc = xb + E[k] - E[l] + 1j * wc
                M = np.diag(np.array([xc, xb, xa, 0]) - E[i]) + np.diag([1, 1, 1], 1)
                tot += sign * amp * expm(beta * M)[0, 3]
        return tot / Z

    gs = {m: g(m) for m in range(-nf - nb, nf + nb)}
    F = np.zeros((2, 2 * nb - 1, 2 * nf, 2 * nf), complex)
    for s in (0, 1):
        for im, m in enumerate(range(-nb + 1, nb)):
            for i, n1 in enumerate(range(-nf, nf)):
                for j, n2 in enumerate(range(-nf, nf)):
                    disc = beta * gs[n1] * gs[n2] * (m == 0) - (s == 0) * (n1 == n2) * beta * gs[n1] * gs[n1 + m]
                    F[s, im, i, j] = (g4(s, n1, m, n2) - disc) / (gs[n1] * gs[n1 + m] * gs[n2 + m] * gs[n2])
    return F


def main():
    U, beta, nf, nb = 2.0, 2.0, 3, 3
    F = exact_vertex(U, beta, nf, nb)
    bad = 0
    with tempfile.TemporaryDirectory() as d:
        for which, prog in PROGRAMS:
            out = f"{d}/{which}.h5"
            r = subprocess.run([prog, f"--U={U}", f"--beta={beta}", f"--nfermionic={nf}", f"--nbosonic={nb}",
                                f"--output={out}"], cwd=d, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            if r.returncode:
                raise RuntimeError(r.stderr)
            for s, name in enumerate(("F00", "F01")):
                f = read(out, "/atomic/" + name)
                err = [abs(f[i] - F[s, i]).max() / abs(F[s, i]).max() for i in range(2 * nb - 1)]
                wrong = int((abs(f - F[s]) > 1e-8 * abs(F[s]).max()).sum())
                print(f"  {which:8s} {name}: max rel. deviation at m = -2..2: "
                      + " ".join(f"{e:.1e}" for e in err) + f"   wrong elements: {wrong} of {f.size}")
                bad |= which == "ALPS" and max(err) > 1e-8
    return int(bad)


if __name__ == "__main__":
    sys.exit(main())
