# SPDX-License-Identifier: MIT
"""usage: first_second_order.py   ($ALPS_BIN, and $ORIGINAL_BIN to run the original program as well)
First- and second-order weights of the dual self-energy against independent expressions.

First order. The impurity is a level at -mu without bath (Delta = 0). To first order in U
its Green's function is g = 1/(iw + mu - U n0), n0 = f(-mu), and its vertex is F_ud = -U.
The lattice self-energy to first order is the Hartree term U n_lat of the *lattice* density,
so the dual fermion correction must be exactly U (n_lat - n0),
n_lat = 1/N sum_k f(e_k - mu). Only Fermi functions enter the reference.

Second order. For a smooth g, Delta that is not a DMFT solution, the even part in U of the
dual self-energy must be Sigma(r, tau) = -U^2 G(r, tau)^2 G(-r, -tau) with the bare dual G
on the box of frequencies. The reference is evaluated in imaginary time and real space,
where the product is exact for a band-limited G; no ladder, channel or bubble appears.
"""
import os
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from dfio import bgrid, fgrid, read, run, write_input


TP = 0.6  # triangular lattice: e(k) = 0 = Delta at no point of the 4x4 mesh, where the original divides by zero
WHICH = ("ALPS",) + (("original",) if os.environ.get("ORIGINAL_BIN") else ())


def dispersion(kpts):
    k = 2 * np.pi * np.arange(kpts) / kpts
    kx, ky = k[:, None], k[None, :]
    return -2 * (np.cos(kx) + np.cos(ky)) - 2 * TP * np.cos(kx - ky)


def solve(which, d, U, beta, gw, delta, kpts, **kw):
    nf = len(gw) // 2
    nb = 2 * nf  # every pair of frequencies of the box
    f_ud = np.full((2 * nb - 1, 2 * nf, 2 * nf), -U, dtype=complex)
    # a relative noise of 1e-8: an early revision of the ALPS version could not treat an exactly constant vertex
    f_ud = f_ud * (1 + 1e-8 * np.random.default_rng(1).standard_normal(f_ud.shape))
    tag = f"{d}/{which}_{U:+}_{nf}_{len(kw)}"
    write_input(tag + "_in.h5", beta, gw, delta, 0 * f_ud, f_ud)
    args = dict(kpts=kpts, tp=TP, nbosonic=nb, df_sc_iter=1, save_susc=0, **kw)
    run(which, "triangular", tag + "_in.h5", tag + "_out.h5", **args)
    return {n: read(tag + "_out.h5", "/df/" + n) for n in ("sigma_lat", "sigma_dmft", "sigma_d", "gd0")}


def first_order(which, d, nf):
    beta, mu, U, kpts = 2.0, 0.7, 1e-3, 4
    f = lambda e: 1 / (np.exp(beta * e) + 1)
    n0, n_lat = f(-mu), f(dispersion(kpts) - mu).mean()
    corr = {}
    for u in (U, -U):
        gw = 1 / (fgrid(beta, nf) + mu - u * n0)
        r = solve(which, d, u, beta, gw, 0 * gw, kpts)
        corr[u] = (r["sigma_lat"] - r["sigma_dmft"][:, None, None])[nf]  # lowest frequency, all k
    slope = (corr[U] - corr[-U]) / (2 * U)
    return slope, n_lat - n0


def second_order(which, d):
    beta, U, kpts, nf = 2.0, 1e-3, 4, 4
    w = fgrid(beta, nf)
    gw, delta = 1 / (w + 0.3 - 0.8 / (w - 0.2)), 1.5 / (w + 0.4)
    p, m = (solve(which, d, u, beta, gw, delta, kpts) for u in (U, -U))
    even = 0.5 * (p["sigma_d"] + m["sigma_d"]) / U**2
    odd = 0.5 * (p["sigma_d"] - m["sigma_d"]) / U
    g = 1 / (1 / gw + delta - dispersion(kpts)[..., None]) - gw  # bare dual G, (kx, ky, w)
    # tau grid fine enough to integrate the product of three box-limited functions exactly
    nt = 8 * nf
    tau = beta * np.arange(nt) / nt
    ex = np.exp(-np.outer(w, tau))  # e^{-i w tau}
    gr = np.fft.ifftn(g, axes=(0, 1))
    grt = np.einsum("xyw,wt->xyt", gr, ex) / beta
    grmt = np.einsum("xyw,wt->xyt", gr, ex.conj()) / beta
    neg = (-np.arange(kpts)) % kpts
    s_rt = -grt**2 * grmt[neg][:, neg]
    ref = np.fft.fftn(np.einsum("xyt,wt->wxy", s_rt, ex.conj()) * beta / nt, axes=(1, 2))
    ref1 = g.mean(axis=(0, 1)).sum() / beta  # Hartree of the box: T sum_w G_loc(w)
    return odd, ref1, even, ref


def main():
    bad = 0
    with tempfile.TemporaryDirectory() as d, ThreadPoolExecutor(4) as pool:
        jobs = {(c, nf): pool.submit(first_order, c, d, nf) for c in WHICH for nf in (8, 12, 16)}
        jobs2 = {c: pool.submit(second_order, c, d) for c in WHICH}
        print("First order: dSigma/dU of the correction / (n_lat - n0), expected 1")
        for (c, nf), j in jobs.items():
            s, ref = j.result()
            print(f"  {c:8s} nf={nf:2d}  n_lat-n0 = {ref:+.8f}  slope = {s.mean().real:+.8f}  ratio = "
                  f"{s.mean().real / ref:.6f}  k-spread = {np.ptp(s.real):.1e}  max|Im| = {abs(s.imag).max():.1e}")
            if c == "ALPS":
                bad |= nf == 16 and abs(s.mean().real / ref - 1) > 2e-3
        print("Box sums, nf=4: odd part / T sum G_loc (expected 1); even part against the tau expression")
        for c, j in jobs2.items():
            odd, r1, even, ref = j.result()
            err = abs(even - ref).max() / abs(ref).max()
            print(f"  {c:8s} first order ratio = {np.mean(odd / r1).real:.8f}   second order rel. deviation = {err:.2e}")
            if c == "ALPS":
                bad |= err > 1e-4 or abs(np.mean(odd / r1) - 1) > 1e-4
    return int(bad)


if __name__ == "__main__":
    sys.exit(main())
