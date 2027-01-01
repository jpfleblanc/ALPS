"""usage: df_total.py ($DATA: both chains; $ALPS_BIN)   DF and DMFT susceptibilities from the vertex cut to N = 32, 48, 64 positive fermionic frequencies, for
both chains, extrapolated in 1/N, with the bubble summed over all frequencies. Writes $DATA/exact/df_total.csv."""
import csv, os, subprocess, sys, numpy as np, h5py
from concurrent.futures import ThreadPoolExecutor
REF, OPENDF = os.environ["DATA"], os.environ["ALPS_BIN"] + "/opendf"; here = REF + "/exact"; beta, K, M = 3., 32, 3
c = lambda d: d[..., 0] + 1j * d[..., 1]
def put(g, name, data, grids):
    def w(p, k, x):
        d = p.create_dataset(k, data=np.stack([np.real(x), np.imag(x)], -1)); d.attrs["__complex__"] = 1
    o = g.create_group(name); w(o, "data", data)
    for i, x in enumerate(grids): w(o.create_group(f"grids/{i}"), "values", x)
def chain(which):
    """g, Delta, Sigma at n >= 0 from the last one-particle iteration; F from the four-point run (formulas of ctaux_input.cpp)"""
    p = f"{REF}/{which}_code"
    with h5py.File(p + "/1_dmft/Greens_11.h5") as f: g, g0, s = (c(f[x + "_komega/data"][()])[:, 0].mean(-1) for x in ("G", "G0", "Sigma"))
    with h5py.File(p + "/2_fourpoint/sim.h5") as f:
        r = f["simulation/results"]; sg = r["Sign/mean/value"][()]; v = lambda n: r[n + "/mean/value"][()] / sg
        h = sum(v(f"G_omega_{s1}_re0") + 1j * v(f"G_omega_{s1}_im0") for s1 in ("up", "down")) / 2
        G4 = {ch: (v(f"G4_Q_K_Kprime_nu_omega_omegaprime_ph_{ch}_re_0_0_0_times_sign") + 1j * v(f"G4_Q_K_Kprime_nu_omega_omegaprime_ph_{ch}_im_0_0_0_times_sign")).reshape(7, 128, 128) for ch in ("uu", "ud")}
    n = np.arange(-64, 64); at = lambda f, n: np.where(n >= 0, f[np.maximum(n, 0)], np.conj(f[np.maximum(-n - 1, 0)])); F = {}
    for ch in G4:
        F[ch] = np.empty((7, 128, 128), complex)
        for m in range(-M, M + 1):
            a = at(h, n) * at(h, n + m); x = G4[ch][m + M] - (beta * np.outer(at(h, n), at(h, n)) if m == 0 else 0)
            F[ch][m + M] = (x + (np.diag(beta * a) if ch == "uu" else 0)) / np.outer(a, a)
    return at(g, n), at(g0, n), at(s, np.arange(-1024, 1024)), F
k = 2 * np.pi * np.arange(K) / K; eps = -2 * (np.cos(k)[:, None] + np.cos(k)[None, :])
w = lambda n: 1j * np.pi / beta * (2 * np.arange(-n, n) + 1)
def bubble(sig, box, shift):   # chi0 of n_up +- n_dn: Sigma(k) in the box, DMFT Sigma to 1024 frequencies, U = 0 beyond
    S = np.broadcast_to(sig[:, None, None], (2048, K, K)).copy(); m = len(box) // 2; S[1024 - m:1024 + m] = box
    z = w(1024)[:, None, None]; G, G0 = 1 / (z - eps - S), 1 / (z - eps); q = lambda x: np.roll(x, shift, (-2, -1))
    e2 = q(eps); f = lambda e: 1 / (1 + np.exp(beta * e)); d = e2 - eps
    with np.errstate(all="ignore"): fr = np.where(abs(d) > 1e-9, (f(eps) - f(e2)) / d, beta * f(eps) * (1 - f(eps)))
    return 2 * (fr.mean() - ((G * q(G) - G0 * q(G0)).sum() / beta / K**2).real)
Q = {"(pi,pi)": (16, 16), "(pi,0)": (16, 0), "(0,0)": (0, 0), "(pi/2,pi/2)": (8, 8)}
def solve(a):
    which, N, it = a; g, g0, sig, F = data[which]; d = f"{here}/boxes/{which}_N{N}_{'DMFT' if it == 0 else 'DF'}"; os.makedirs(d, exist_ok=True)
    s = slice(64 - N, 64 + N); W = 2j * np.pi / beta * np.arange(-M, M + 1); z = w(64)
    if not os.path.exists(d + "/done"):
        with h5py.File(d + "/in.h5", "w") as f:
            t = f.create_group("dmft")
            for i in "01": put(t, "gw" + i, g[s], [w(N)]); put(t, "delta" + i, (z - 1 / g0)[s], [w(N)])
            put(t, "F00", F["uu"][:, s, s], [W, w(N), w(N)]); put(t, "F01", F["ud"][:, s, s], [W, w(N), w(N)])
        subprocess.run(["nice", OPENDF, "--lattice=square", f"--kpts={K}", "--nbosonic=4", "--df_sc_cutoff=1e-8", f"--df_sc_iter={it}", "--df_sc_mix=0.5", "--input=in.h5", "--output=out.h5"], cwd=d, stdout=open(d + "/log", "w"), stderr=subprocess.STDOUT, check=True); open(d + "/done", "w").close()
    with h5py.File(d + "/out.h5") as f:
        box = c(f["df/sigma_lat/data"][()]); out = {}
        for ch, x in (("spin", 4), ("charge", 2)):
            v = f[f"df/{ch}_susc_W0.000000_k/data"][()][..., 0] * x
            for q, i in Q.items(): out[ch, q] = (v[i], bubble(sig, box, i))
    return a, out
data = {x: chain(x) for x in ("old", "new")}
jobs = [(x, N, it) for it in (0, 100) for x in data for N in (32, 48, 64)]
with ThreadPoolExecutor(int(os.environ.get("J", 4))) as P: R = dict(P.map(solve, jobs))
with open(here + "/df_total.csv", "w") as f:
    o = csv.writer(f); o.writerow("method data channel q vertex_N32 vertex_N48 vertex_N64 bubble total_linear total_quadratic".split())
    for it in (0, 100):
        for x in data:
            for ch in ("spin", "charge"):
                for q in Q:
                    v = [R[x, N, it][ch, q][0] for N in (32, 48, 64)]; b = R[x, 64, it][ch, q][1]; i = 1 / np.array([32, 48, 64])
                    row = ["DMFT" if it == 0 else "DF", x, ch, q, *v, b, b + np.polyfit(i[1:], v[1:], 1)[1], b + np.polyfit(i, v, 2)[2]]
                    o.writerow(row); print(*row[:4], *(f"{y:.5f}" for y in row[4:]))
