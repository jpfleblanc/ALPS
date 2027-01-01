"""usage: exact_figure.py OUT (after df_total.py and dqmc_runs.sh; figure 7)   DF and DMFT of both chains against DQMC along Gamma - (pi,0) - (pi,pi) - Gamma"""
import csv, glob, os, sys, numpy as np, h5py, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
OUT = os.path.abspath(sys.argv[1])
src = open(os.path.dirname(os.path.abspath(__file__)) + "/df_total.py").read(); exec(src[:src.index("data = {x: chain")])
path = [(i, 0) for i in range(17)] + [(16, j) for j in range(1, 17)] + [(i, i) for i in range(15, -1, -1)]
def pos(a, b):                                # q = pi (a, b): position on the path
    if b == 0: return a
    return 1 + b if a == 1 else 2 + (1 - a) * 2**.5
x = [pos(i / 16, j / 16) if n < 48 else 2 + 2**.5 for n, (i, j) in enumerate(path)]; X = {}
for which in ("old", "new"):
    sig = chain(which)[2]
    for m in ("DMFT", "DF"):
        v = {}
        for N in (48, 64):
            with h5py.File(f"{here}/boxes/{which}_N{N}_{m}/out.h5") as f:
                box = c(f["df/sigma_lat/data"][()])
                for ch, k in (("spin", 4), ("charge", 2)): v[ch, N] = np.array([f[f"df/{ch}_susc_W0.000000_k/data"][i + (0,)] * k for i in path])
        b = np.array([bubble(sig, box, i) for i in path])
        for ch in ("spin", "charge"): X[which, m, ch] = b + (64 * v[ch, 64] - 48 * v[ch, 48]) / 16
def dqmc(L, S):
    rows = [l.split()[1:] for f in sorted(glob.glob(f"{here}/dqmc_data/L{L}_b3_S{S}.txt") + glob.glob(f"{here}/dqmc_data/L{L}_b3_S{S}_seed*.txt")) for l in open(f) if l[0] != "#"]
    a = np.array([r for r in rows if len(r) == len(rows[0])], float); n = len(a) // 5; a = a[:n * 5].reshape(n, 5, -1).mean(1); return a.mean(0), a.std(0, ddof=1) / n**.5
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), constrained_layout=True); pts = []
for a, ch, col in zip(ax, ("spin", "charge"), (2, 1)):
    for m, colour in (("DMFT", "#eb6834"), ("DF", "#2a78d6")):
        for which, ls, name in (("old", "--", "original chain"), ("new", "-", "ALPS chain")): a.plot(x, X[which, m, ch], ls, color=colour, lw=1.8, label=f"{m}, {name}")
    for L, mk in ((12, "s"), (16, "o")):
        (m1, e1), (m2, e2) = dqmc(L, 30), dqmc(L, 60); y, e = (4 * m2 - m1) / 3, np.hypot(4 * e2, e1) / 3; h = L // 2
        q = [(i, j) for i in range(h + 1) for j in range(i + 1)]; sel = [n for n, (i, j) in enumerate(q) if j == 0 or i == h or i == j]
        xs = [pos(q[n][0] / h, q[n][1] / h) for n in sel]; ys = [y[3 * n + col] for n in sel]; es = [e[3 * n + col] for n in sel]
        xs += [2 + 2**.5]; ys += [ys[0]]; es += [es[0]]
        a.errorbar(xs, ys, es, fmt=mk, ms=5, mfc="white", color="#222222", lw=1.2, capsize=2, zorder=5, label=f"exact (DQMC), {L}×{L}"); pts += [(ch, L, *r) for r in zip(xs, ys, es)]
    a.set(xticks=(0, 1, 2, 2 + 2**.5), xticklabels=("Γ", "(π,0)", "(π,π)", "Γ"), title={"spin": "Spin: χ of n↑ − n↓", "charge": "Charge: χ of n↑ + n↓"}[ch], ylabel="χ(q, Ω = 0)"); a.grid(axis="x", color="#dddddd"); a.spines[["top", "right"]].set_visible(False)
ax[0].legend(frameon=False, fontsize=9)
fig.suptitle("Static susceptibilities against exact lattice results. U/t = 2, T/t = 1/3, half filling")
fig.savefig(OUT + "/7_susceptibility_vs_exact.png", dpi=120)
with open(OUT + "/7_susceptibility_vs_exact.csv", "w") as f:
    w = csv.writer(f); w.writerow(["curve", "channel", "path_position", "chi", "error"])
    for (wh, m, ch), y in X.items(): w.writerows([f"{m} {'original' if wh == 'old' else 'ALPS'} chain", ch, f"{p:.4f}", f"{v:.5f}", ""] for p, v in zip(x, y))
    w.writerows([f"DQMC {L}x{L}", ch, f"{p:.4f}", f"{y:.5f}", f"{e:.5f}"] for ch, L, p, y, e in pts)
