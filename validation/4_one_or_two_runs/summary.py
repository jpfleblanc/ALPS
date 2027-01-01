"""usage: summary.py OUT (after analyse.py 30; figure 8)   Block independence, scaling to NOMEGA4 = 64, and the figure. Reads result.npz."""
import csv, os, sys, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
r = np.load(os.environ["DATA"] + "/one_or_two/result.npz"); B = 30; std = lambda x: x.std(ddof=1); Q = [("Im G(w0)", "impurity Im G(iω₀)"), ("Im Sigma(w0)", "impurity Im Σ(iω₀)"), ("G4 ud(w0,-w0)", "G4↑↓(iω₀, −iω₀)"), ("an", "DF Im Σ(iω₀), (π,0)"), ("node", "DF Im Σ(iω₀), (π/2,π/2)"), ("an1", "DF Im Σ(iω₁), (π,0)"), ("charge", "DF charge χ(0,0), vertex part"), ("spin", "DF spin χ(π,π), vertex part")]
lag = lambda x: np.corrcoef(x[:-1], x[1:])[0, 1]
print("lag-1 correlation of consecutive blocks (0 +- 0.18 expected):", {q: [round(float(lag(r[f"{n}|{q}"])), 2) for n in ("direct", "two runs 1/4", "two runs 1/2")] for q in ("Im G(w0)", "an", "spin", "charge")})
bb = lambda x, w: x[:len(x) // w * w].reshape(-1, w).mean(1)
print("errors of the mean from blocks of 1, 2, 3:", {(n, q): [f"{std(bb(r[f'{n}|{q}'], w)) / (30 // w)**.5:.2e}" for w in (1, 2, 3)] for n in ("direct", "two runs 1/4") for q in ("an", "spin")})
# samples per second and rank, measured with 2_rates.sh on 7 cores of a Ryzen 7 5800X; replace them by your own: off 2100/11.17 s, N32 1200/10.67 s, N64 360/10.49 s
off, n32, n64 = 2100 / 11.17, 1200 / 10.67, 360 / 10.49; print(f"rates {off:.0f} {n32:.0f} {n64:.1f}, off/N32 {off / n32:.2f}, off/N64 {off / n64:.2f}; the parts assume {18550 / 10500:.2f}")
k = ((18550 / off) / (10500 / n32)); print(f"time of an 'off' part / 'on' part with these rates: {k:.3f}")
s = (n32 / n64)**.5
for q in ("an", "node", "an1", "spin", "charge"):
    g, v, d = (std(r[f"{n}|{q}"]) for n in ("two runs 1/4, its G only", "direct, its vertex only", "direct")); f = np.linspace(.01, .99, 99)
    for name, c in (("N=32", 1), ("N=64 (scaled)", s)): e = np.sqrt(g**2 * .75 / (1 - f) + (c * v)**2 / f) / (c * d); print(f"  {q:7s} {name:14s} two runs / direct: best share for G4 {f[e.argmin()]:.2f}: {e.min():.2f}; f = 1/2: {np.interp(.5, f, e):.2f}; f = 1/4: {np.interp(.25, f, e):.2f}")
print("  impurity G, N=64, f=1/4:", round((n64 / off / .75)**.5, 2), " N=32:", round((n32 / off / .75)**.5, 2))
u2 = {"Im G(w0)": (1.36, .99, 1.91), "Im Sigma(w0)": (1.36, .99, 1.92), "an": (1.42, 1.03, 2.02), "node": (1.40, 1.00, 1.99), "charge": (.65, .41, .96), "spin": (.42, .32, .58)}   # direct / two runs, 32 repetitions
rng = np.random.default_rng(1); rows = []
fig, ax = plt.subplots(figsize=(9, 5), constrained_layout=True)
def ratio(a, b): z = [std(a[j]) / std(b[j]) for j in rng.integers(B, size=(4000, B))]; return std(a) / std(b), *np.quantile(z, (.025, .975))
for i, (q, lab) in enumerate(Q):
    y = len(Q) - 1 - i; S = [(ratio(r["two runs 1/4|" + q], r["direct|" + q]), .22, "#2a78d6", "o", "U/t = 6, a quarter of the time for G4"), (ratio(r["two runs 1/2|" + q], r["direct|" + q]), 0, "#1baf7a", "s", "U/t = 6, half of the time for G4")]
    if q in u2: a, lo, hi = u2[q]; S.append(((1 / a, 1 / hi, 1 / lo), -.22, "#eb6834", "^", "U/t = 2, a quarter of the time for G4 (earlier test)"))
    for (m, lo, hi), dy, col, mk, l in S: ax.errorbar(m, y + dy, xerr=[[m - lo], [hi - m]], fmt=mk, color=col, ms=6, lw=1.8, label=l if i == (0 if "U/t = 2" not in l else 0) else None); rows.append([lab, l, f"{m:.3f}", f"{lo:.3f}", f"{hi:.3f}"])
ax.axvline(1, color="#666666", lw=1); ax.set_xscale("log"); ax.set_xticks([.5, 1, 2, 4, 8]); ax.set_xticklabels(["½", "1", "2", "4", "8"]); ax.minorticks_off(); ax.set_yticks(range(len(Q))); ax.set_yticklabels([l for _, l in Q][::-1])
ax.set_xlabel("statistical error of two runs ÷ error of one run, same total time (95 % intervals)"); ax.text(.97, 7.62, "two runs better", ha="right", color="#555555", fontsize=9); ax.text(1.03, 7.62, "one run better", color="#555555", fontsize=9); ax.set_ylim(-.6, 8)
ax.spines[["top", "right"]].set_visible(False); ax.grid(axis="x", color="#e5e5e5"); ax.legend(frameon=False, fontsize=9, loc="lower center", bbox_to_anchor=(.45, 1.0), ncol=1)
fig.savefig(sys.argv[1] + "/8_one_or_two_ctaux_runs.png", dpi=120)
with open(sys.argv[1] + "/8_one_or_two_ctaux_runs.csv", "w") as f: w = csv.writer(f); w.writerow("quantity case ratio low high".split()); w.writerows(rows)
