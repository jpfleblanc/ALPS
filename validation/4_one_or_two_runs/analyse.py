"""One CT-AUX run or two, at equal time. usage: analyse.py [blocks]  (after 3_long_runs.sh; published: 30)
KMESH=1 analyse.py 30 compares 16x16 with 32x32 k-points instead.
One unit of time is one part of either run (equal time by construction). A block of 4 units is
  direct:     4 parts with the four-point measurement, which give G, Sigma and G4
  two runs f: 4(1-f) parts without it for G and Sigma, and 4f parts with it for G4, f = 1/4 or 1/2.
Errors: standard deviation over consecutive blocks. Both runs follow the same chain from the same bath and seed, so the parts
without the measurement are taken from another stretch of the chain than the G4 they are combined with."""
import glob, os, shutil, subprocess, sys, tempfile, numpy as np, h5py
from concurrent.futures import ThreadPoolExecutor
OPENDF = os.environ["ALPS_BIN"] + "/opendf"; os.chdir(os.environ["DATA"] + "/one_or_two")
c = lambda d: d[..., 0] + 1j * d[..., 1]; NF, K = 32, int(os.environ.get("K", 16))
OBS = [f"G_omega_{s}_{p}0" for s in ("up", "down") for p in ("re", "im")]
G4 = [f"G4_Q_K_Kprime_nu_omega_omegaprime_ph_{ch}_{p}_0_0_0_times_sign" for ch in ("uu", "ud") for p in ("re", "im")]
def parts(d, names):
    n = len(glob.glob(d + "/part_*.h5")) + 1; X, N = {k: [] for k in names + ["Sign"]}, []
    for i in range(n):
        with h5py.File(f"{d}/part_{i}.h5" if i < n - 1 else d + "/sim.h5") as f:
            r = f["simulation/results"]; N.append(int(r["Sign/count"][()]))
            for k in X: X[k].append(r[k + "/mean/value"][()])
    assert len(set(N)) == 1, set(N)
    return n, N[0], {k: np.array(v) for k, v in X.items()}
non, son, on = parts("on", OBS + G4); noff, soff, off = parts("off", OBS)
assert (on["Sign"] == 1).all() and (off["Sign"] == 1).all()
B = int(sys.argv[1]) if len(sys.argv) > 1 else non // 4
with h5py.File("on/Greens_0.h5") as f: g0 = c(f["G0_komega/data"][()])[:, 0]
def greens(x):                                           # the spin average, as dca saves it
    g = (x["G_omega_up_re0"] + 1j * x["G_omega_up_im0"] + x["G_omega_down_re0"] + 1j * x["G_omega_down_im0"]) / 2; return np.stack([g, g], -1)
mean = lambda x, idx: {k: v[idx].mean(0) for k, v in x.items()}
def write_greens(path, G):
    shutil.copy("on/Greens_0.h5", path)
    with h5py.File(path, "r+") as f:
        for n, x in (("G", G), ("Sigma", 1 / g0 - 1 / G)): f[n + "_komega/data"][...] = np.stack([x.real, x.imag], -1)[:, None]
def solve(tag, v, g=None):
    """opendf with the vertex run v (means) and, if given, the one-particle G g"""
    with tempfile.TemporaryDirectory(dir=os.environ.get("TMP_DF", "/dev/shm")) as t:
        with h5py.File("on/sim.h5") as a, h5py.File(t + "/sim.h5", "w") as b:
            a.copy("parameters", b)
            for k in OBS + G4 + ["Sign"]: b[f"simulation/results/{k}/mean/value"] = v[k]
            b["simulation/results/Sign/count"] = np.uint64(son)
        write_greens(t + "/v.h5", greens(v)); cmd = [OPENDF, "--lattice=square", f"--kpts={K}", "--nbosonic=4", "--input_format=ctaux", "--input=sim.h5", "--ctaux_greens=v.h5", "--output=o.h5", "--df_sc_cutoff=1e-7", "--df_sc_mix=0.5", "--df_sc_iter=300"]
        if g is not None: write_greens(t + "/g.h5", g); cmd.append("--ctaux_one_particle=g.h5")
        r = subprocess.run(["nice"] + cmd, cwd=t, capture_output=True, text=True)
        if r.returncode: return dict(tag=tag, error=r.stderr[-300:])
        with h5py.File(t + "/o.h5") as f:
            S = c(f["df/sigma_lat/data"][()]); st = {k: float(x[()]) for k, x in f["df/status"].items()}; h = K // 2
            sp, ch = (f[f"df/{x}_susc_W0.000000_k/data"][()][..., 0] for x in ("spin", "charge"))
        assert st["converged"] and st["ladder_valid"] and st["susc_valid"], st
        return dict(an=S[NF, h, 0].imag, node=S[NF, h // 2, h // 2].imag, an1=S[NF + 1, h, 0].imag, spin=4 * sp[h, h], charge=2 * ch[0, 0], ev=st["max_eigenvalue"], mismatch=st["dmft_mismatch"], iterations=st["iterations"])
b = lambda i, n, w: np.arange(i * w, i * w + n)          # n parts from block i of width w
cfg = {"direct": lambda i: (b(i, 4, 4), None), "two runs 1/4": lambda i: (b(i, 1, 4), b((i + B // 2) % B, 3, 3)), "two runs 1/2": lambda i: (b(i, 2, 4), b((i + B // 2) % B, 2, 3))}
assert non >= 4 * B and noff >= 3 * B, (non, noff)
for i in range(B):                                       # the G and the G4 of a block share no samples
    for name in ("two runs 1/4", "two runs 1/2"):
        v, g = cfg[name](i); a, z = v[0] * son, (v[-1] + 1) * son; a2, z2 = g[0] * soff, (g[-1] + 1) * soff
        if not (z <= a2 or z2 <= a): print("overlap in block", i, name)
allG = greens(mean(off, np.arange(noff))); allV = mean(on, np.arange(non))
if os.environ.get("KMESH"):
    for K in (16, 32): print(K, solve("k-mesh", allV, allG))
    sys.exit()
jobs = {("reference", 0): (allV, allG)}
for i in range(B):
    for name, f in cfg.items():
        v, g = f(i); v = mean(on, v); G = greens(v) if g is None else greens(mean(off, g))
        jobs[name, i] = (v, None if g is None else G); jobs[name + ", its G only", i] = (allV, G); jobs[name + ", its vertex only", i] = (v, allG)
with ThreadPoolExecutor(int(os.environ.get("J", 6))) as P:
    R = dict(zip(jobs, P.map(lambda k: solve(k, *jobs[k]), jobs)))
bad = {k: r["error"] for k, r in R.items() if "error" in r}; print(len(bad), "runs without result", list(bad.items())[:3])
print(f"{B} blocks; samples per unit: on {son}, off {soff}; reference", R["reference", 0])
res, rng = {}, np.random.default_rng(1)
for name, f in cfg.items():                              # impurity quantities and G4
    G = np.array([greens(mean(on if f(i)[1] is None else off, f(i)[0] if f(i)[1] is None else f(i)[1])).mean(-1) for i in range(B)]); S = 1 / g0.mean(-1) - 1 / G
    for w in range(3): res[name, f"Im G(w{w})"] = G[:, w].imag; res[name, f"Im Sigma(w{w})"] = S[:, w].imag
    for ch in ("uu", "ud"):
        X = np.array([mean({k: on[k] for k in G4 if f"_{ch}_re" in k}, f(i)[0])[[k for k in G4 if f"_{ch}_re" in k][0]] for i in range(B)]).reshape(B, 7, 64, 64)[:, 3]
        res[name, f"G4 {ch}, rms error"] = np.sqrt(X.var(0, ddof=1).mean()); res[name, f"G4 {ch}(w0,-w0)"] = X[:, 32, 31]
for name in cfg:
    for s in ("", ", its G only", ", its vertex only"):
        for q in ("an", "node", "an1", "spin", "charge"): res[name + s, q] = np.array([R[name + s, i].get(q, np.nan) for i in range(B)])
np.savez("result.npz", **{f"{k[0]}|{k[1]}": v for k, v in res.items()}, son=son, soff=soff, **{"ref|" + k: v for k, v in R["reference", 0].items()})
std = lambda x: np.nanstd(x, ddof=1)
def ratio(x, y):
    bs = [std(x[j]) / std(y[j]) for j in rng.integers(B, size=(4000, B))]; return std(x) / std(y), *np.quantile(bs, (.025, .975))
print("quantity: mean(error of the mean) | error of one block, direct / two runs 1/4 / 1/2 | error ratio two runs : direct [95 %]")
names = [f"Im G(w{w})" for w in range(3)] + [f"Im Sigma(w{w})" for w in range(3)] + ["G4 uu(w0,-w0)", "G4 ud(w0,-w0)", "an", "node", "an1", "spin", "charge"]
for q in names:
    x = [res[n, q] for n in cfg]; print(f"{q:14s}", *(f"{np.nanmean(y):+.5f}({std(y) / B**.5:.5f})" for y in x), "|", *(f"{std(y):.2e}" for y in x), "|", *("%.2f [%.2f, %.2f]" % ratio(y, x[0]) for y in x[1:]))
for ch in ("uu", "ud"): print("G4", ch, "rms error at Omega = 0:", *(f"{res[n, f'G4 {ch}, rms error']:.2e}" for n in cfg))
print("error by source, and two-run error as a function of the share f of the time for G4: best f and its error relative to direct")
for q in ("an", "node", "an1", "spin", "charge"):
    d, g, v = std(res["direct", q]), std(res["two runs 1/4, its G only", q]), std(res["direct, its vertex only", q]); dg = std(res["direct, its G only", q])
    f = np.linspace(.01, .99, 99); e = np.sqrt(g**2 * .75 / (1 - f) + v**2 / f); cc = np.corrcoef(res["direct, its G only", q], res["direct, its vertex only", q])[0, 1]
    print(f"{q:7s} direct {d:.2e} (from G {dg:.2e}, from G4 {v:.2e}, correlation {cc:+.2f}); best f {f[e.argmin()]:.2f}: {e.min() / d:.2f}; f=1/4: {np.interp(.25, f, e) / d:.2f}")
print("drift test, first half against second half of the direct blocks (in standard errors):", {q: round(float((np.nanmean(res['direct', q][:B // 2]) - np.nanmean(res['direct', q][B // 2:])) / (std(res['direct', q]) * (4 / B)**.5)), 1) for q in ("an", "spin", "Im G(w0)")})
