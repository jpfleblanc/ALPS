# SPDX-License-Identifier: MIT
"""usage: spin_field_ed.py "BETA,U,NBATH ..." [Figure_15/DMFT.dat]   Independent DMFT spin response at q = (pi,pi), half filling, square lattice, t = 1.
DMFT in a staggered field h (H = -h m, m = n_up - n_dn), impurity solved by exact diagonalization with NBATH bath sites per spin.
chi(pi,pi) = dm/dh: no vertex, no frequency box, no bubble, no Monte Carlo noise. Uses only numpy and scipy, nothing of ALPS."""
import itertools, sys, time
import numpy as np
from scipy.optimize import least_squares
U, beta, NW = 2.0, 3.0, 200
w = np.pi / beta * (2 * np.arange(NW) + 1); iw = 1j * w


def sector(Ns, N):
    return [s for s in range(1 << Ns) if bin(s).count("1") == N]


def hop(Ns, N, e, V):  # one spin: site 0 with bath 1..; onsite e
    st = sector(Ns, N); ix = {s: i for i, s in enumerate(st)}; H = np.zeros((len(st),) * 2)
    for i, s in enumerate(st):
        H[i, i] = sum(e[l] for l in range(Ns) if s >> l & 1)
        for l in range(1, Ns):
            if (s & 1) != (s >> l & 1):
                j = ix[s ^ 1 ^ (1 << l)]; sg = (-1)**bin(s >> 1 & ((1 << (l - 1)) - 1)).count("1"); H[i, j] += sg * V[l - 1]
    return H, np.array([s & 1 for s in st])


def solve(h, eb, V):  # G_up(iw), <m>; the down spin has the bath (-eb, V)
    Ns = len(V) + 1
    up = [hop(Ns, N, np.r_[-h, eb], V) for N in range(Ns + 1)]; dn = [hop(Ns, N, np.r_[h, -eb], V) for N in range(Ns + 1)]
    E, X = {}, {}
    for a in range(Ns + 1):
        for b in range(Ns + 1):
            (A, na), (B, nb) = up[a], dn[b]
            H = np.kron(A, np.eye(len(nb))) + np.kron(np.eye(len(na)), B) + np.diag(U * np.kron(na - .5, nb - .5))
            E[a, b], X[a, b] = np.linalg.eigh(H)
    e0 = min(x[0] for x in E.values()); Z = sum(np.exp(-beta * (x - e0)).sum() for x in E.values())
    G, m = np.zeros(NW, complex), 0.
    for (a, b), x in E.items():
        p = np.exp(-beta * (x - e0)); na, nb = up[a][1], dn[b][1]
        m += (X[a, b]**2 @ p) @ (np.kron(na, np.ones(len(nb))) - np.kron(np.ones(len(na)), nb))
        if a < Ns:  # c^dagger_up on site 0 (first in the order, no sign)
            s0, s1 = sector(Ns, a), sector(Ns, a + 1); C = np.zeros((len(s1), len(s0))); ix = {s: i for i, s in enumerate(s1)}
            for i, s in enumerate(s0):
                if not s & 1: C[ix[s | 1], i] = 1
            M = X[a + 1, b].T @ (C @ X[a, b].reshape(len(s0), -1)).reshape(len(s1) * len(nb), -1)
            y = E[a + 1, b]; W = M**2 * (p[None, :] + np.exp(-beta * (y - e0))[:, None]); d = (y[:, None] - x[None, :])
            keep = W > 1e-16 * Z; wt, dd = W[keep], d[keep]
            hist, edge = np.histogram(dd, bins=200000, weights=wt); mean, _ = np.histogram(dd, bins=edge, weights=wt * dd)
            k = hist > 0; pos = mean[k] / hist[k]  # poles merged within 1e-4
            G += (hist[k][None, :] / (iw[:, None] - pos[None, :])).sum(1)
    return G / Z, m / Z


def lattice(z_up, z_dn, K):
    k = 2 * np.pi * np.arange(K) / K; eps = -2 * (np.cos(k)[:, None] + np.cos(k)[None, :])
    ev, n = np.unique(np.round(eps.ravel(), 12), return_counts=True); n = n / n.sum()
    return z_dn * (n[None, :] / (z_up * z_dn)[:, None].__sub__(ev[None, :]**2)).sum(1)


def dmft(h, nb, K=128, start=None, tol=1e-9):
    x = np.r_[np.linspace(-2.5, 2.5, nb), np.full(nb, 2 / nb**.5)] if start is None else start
    S = np.zeros(NW, complex); nf = 60; wt = 1 / w[:nf]**.5; old = 9
    for it in range(80):
        gl = lattice(iw + h - S, iw - h + np.conj(S), K)  # Sigma_dn(iw) = -conj Sigma_up(iw)
        D = iw + h - S - 1 / gl
        f = lambda y: (lambda r: np.r_[r.real, r.imag])(((y[nb:]**2 / (iw[:nf, None] - y[:nb])).sum(1) - D[:nf]) * wt)
        r = least_squares(f, x, xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=400); x = r.x
        G, m = solve(h, x[:nb], x[nb:])
        S = iw + h - (x[nb:]**2 / (iw[:, None] - x[:nb])).sum(1) - 1 / G
        if abs(m - old) < tol * (1 if h == 0 else h): break
        old = m
    gl = lattice(iw + h - S, iw - h + np.conj(S), K)
    # m of the lattice: 2T sum_{w>0} 2 Re G_up, tail c/w^2 summed exactly
    c = (gl.real * w**2)[-1]; ml = 2 * 2 / beta * ((gl.real - c / w**2).sum() + c * beta**2 / 8)
    return dict(m=m, ml=ml, S=S, x=x, fit=np.sqrt(2 * r.cost), it=it + 1, dG=abs(gl - G).max())


def setup(b, u):
    global beta, U, w, iw
    beta, U = b, u; w = np.pi / beta * (2 * np.arange(NW) + 1); iw = 1j * w


def chi(b, u, nb, K=128, hs=(.01, .02)):
    """dm/dh at h = 0 from two fields (error h^4), and the h = 0 solution"""
    setup(b, u); r0 = dmft(0., nb, K); s = r0["x"].copy(); s[:nb] += 1e-4; v = []
    for h in hs:
        r = dmft(h, nb, K, s); s = r["x"].copy(); v.append((r["m"] / h, r["ml"] / h))
    v = np.array(v); a = (hs[1]**2 * v[0] - hs[0]**2 * v[1]) / (hs[1]**2 - hs[0]**2)
    k = 2 * np.pi * np.arange(K) / K; eps = -2 * (np.cos(k)[:, None] + np.cos(k)[None, :])
    # 2 chi0(pi,pi) with Sigma_DMFT: G(k + Q) = 1/(iw + eps - Sigma)
    d = sum((1 / (x - eps - y) / (x + eps - y) - 1 / (x - eps) / (x + eps)).mean().real for x, y in zip(iw, r0["S"]))
    with np.errstate(all="ignore"): free = np.where(abs(eps) > 1e-9, np.tanh(b * eps / 2) / (2 * eps), b / 4).mean()
    return a, 2 * (free - 2 * d / b), 2 * free, r0, r


if __name__ == "__main__":
    pub = {}
    if len(sys.argv) > 2:
        pub = {x: y for x, y in np.loadtxt(sys.argv[2])}  # Figure_15/DMFT.dat of the archive
    for b, u, nb in [tuple(float(y) for y in x.split(",")) for x in sys.argv[1].split()]:
        t = time.time(); a, bub, free, r0, r = chi(b, u, int(nb))
        print(f"beta {b:4.1f} U {u:.1f} nbath {int(nb)}: chi(pi,pi) impurity {a[0]:.5f} lattice {a[1]:.5f}; bubble {bub:.5f}, rest {a[0] - bub:.5f}; U=0 {free:.5f}"
              + (f"; published DMFT {pub[b]:.5f}, ratio {a[0] / pub[b]:.5f}" if b in pub and u == 2 else "")
              + f"; Im Sigma(w0) {r0['S'][0].imag:.5f}; fit residual {r['fit']:.0e}, iterations {r['it']}, {time.time() - t:.0f} s", flush=True)
