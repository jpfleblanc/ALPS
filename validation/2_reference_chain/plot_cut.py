"""usage: plot_cut.py OUT.png CLUSTER [CLUSTER ...]   e.g. plot_cut.py cut_4A.png 4A
Sigma(k, i w0) along Gamma-(pi,0)-(pi,pi)-Gamma: DCA patches as plateaus (nearest cluster momentum), old-code DF as lines."""
import os, sys, h5py, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
B = os.environ["DATA"] + "/"
INK, INK2 = "#191919", "#666666"
DF = {1: ("#f47230", "DF, Ω₀ only"), 4: ("#257de0", "DF, Ω₋₃ to Ω₃")}
STY = {"1A": ("#9a9a9a", "DMFT, 1 site"), "4A": (INK, "DCA, 4 sites"), "8A": ("#00b894", "DCA, 8 sites"), "16B": ("#6a4ce2", "DCA, 16 sites"),
       "18A": ("#c2417c", "DCA, 18 sites"), "20A": ("#8a6d00", "DCA, 20 sites"), "26B": ("#0f7f8c", "DCA, 26 sites"), "32A": (INK, "DCA, 32 sites"), "50A": ("#8a6d00", "DCA, 50 sites")}
plt.rcParams.update({"font.size": 10, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2, "axes.edgecolor": "#c8c8c8"})
def df(nb):
    with h5py.File(f"{B}old_code/5_opendf/nb{nb}_bubble0/output.h5") as f: x = f["df/sigma_lat/data"][()]
    return (x[..., 0] + 1j * x[..., 1])[len(x) // 2]
def dca(c, skip=2, w=0):
    """Mean over iterations >= skip, its standard error, and the cluster momenta in units of 2 pi."""
    d, n = (B + "old_code/1_dmft/", 12) if c == "1A" else (f"{B}dca/{c}/", 8)
    S = []
    for i in range(skip, n):
        with h5py.File(f"{d}Greens_{i}.h5") as f:
            x = f["Sigma_komega/data"][w]; K = f["Sigma_komega/mesh/2/points"][()]
        S.append((x[..., 0] + 1j * x[..., 1]).mean(axis=1))
    S = np.array(S); m = np.sqrt(len(S))
    return S.mean(0), S.real.std(0, ddof=1) / m + 1j * S.imag.std(0, ddof=1) / m, K, S
def nearest(k, K):
    d = (k[:, None, :] - K[None] + np.pi) % (2 * np.pi) - np.pi
    r = (d ** 2).sum(-1); m = r.min(1, keepdims=True)
    return r < m + 1e-9
if __name__ == "__main__":
    out, cl = sys.argv[1], sys.argv[2:]
    corners = np.array([[0, 0], [np.pi, 0], [np.pi, np.pi], [0, 0]]); L = np.r_[0, np.cumsum(np.hypot(*np.diff(corners, axis=0).T))]
    fine = np.linspace(0, L[-1], 3001); kf = np.c_[np.interp(fine, L, corners[:, 0]), np.interp(fine, L, corners[:, 1])]
    h = 16; p = [(i, 0) for i in range(h)] + [(h, i) for i in range(h)] + [(i, i) for i in range(h, -1, -1)]
    ix, iy = np.array(p).T; x = np.r_[0, np.cumsum(np.hypot(np.diff(ix), np.diff(iy)))] * np.pi / h
    fig, ax = plt.subplots(2, 1, figsize=(8.4, 7.6), sharex=True, constrained_layout=True)
    for a, part in zip(ax, (np.real, np.imag)):
        for c in cl:
            s, e, K, _ = dca(c); near = nearest(kf, K)
            y = (near * part(s)).sum(1) / near.sum(1); er = (near * part(e)).sum(1) / near.sum(1)
            jump = np.r_[False, np.abs(np.diff(near.argmax(1))) > 0]; xx, yy, ee = fine.copy(), y.copy(), er.copy(); 
            col, lab = STY[c]
            a.fill_between(xx, yy - ee, yy + ee, color=col, alpha=0.18, lw=0, step=None); a.plot(xx, yy, color=col, lw=2, label=lab)
        for nb, (col, lab) in DF.items(): a.plot(x, part(df(nb))[ix, iy], color=col, lw=2, marker="o", ms=3.5, label=lab)
        a.set_xlim(0, L[-1]); a.grid(color="#ececec", lw=0.8); a.set_axisbelow(True); a.spines[["top", "right"]].set_visible(False)
    if "32A" in cl:
        from extrapolate import INF
        for a, n in zip(ax, ("Re", "Im")): a.fill_between([L[2] - 0.45, L[2] + 0.45], INF[n][0] - INF[n][1], INF[n][0] + INF[n][1], color="#c2417c", alpha=0.3, lw=0, zorder=4); a.plot([L[2] - 0.45, L[2] + 0.45], [INF[n][0]] * 2, color="#c2417c", lw=2.5, zorder=5, label="DCA, N → ∞ at (π, π)")
    ax[0].axhline(0, color="#c8c8c8", lw=1, zorder=0); ax[0].set_ylabel("Re Σ(k, iω₀) / t"); ax[1].set_ylabel("Im Σ(k, iω₀) / t")
    ax[1].set_xticks([L[0], L[1], L[2], (L[2] + L[3]) / 2, L[3]], ["Γ", "(π, 0)", "(π, π)", "(π/2, π/2)", "Γ"])
    ax[0].legend(frameon=False, ncol=2, fontsize=9)
    fig.suptitle("Self-energy at the lowest Matsubara frequency, old codes\nU/t = 2, T/t = 1/3, half filling. Bands: standard error over iterations", fontsize=11)
    fig.savefig(out, dpi=140)
    for c in cl:
        s, e, K, S = dca(c)
        for k, v, r in zip(K, s, e): print(c, np.round(k / np.pi, 3), "Re %.5f(%.5f) Im %.5f(%.5f)" % (v.real, r.real, v.imag, r.imag))
    for nb in DF:
        d = df(nb); print("DF nb", nb, {n: np.round(d[i, j], 5) for n, i, j in (("G", 0, 0), ("X", h, 0), ("M", h, h), ("N", 8, 8))})
        # patch averages on the 32x32 grid, ties shared
        g = np.arange(32) * 2 * np.pi / 32; k = np.array([(a, b) for a in g for b in g])
        for c in cl:
            K = dca(c)[2]; w = nearest(k, K).astype(float); w /= w.sum(1, keepdims=True)
            print("   averaged over", c, "patches:", [(tuple(np.round(q / np.pi, 2)), np.round(v, 5)) for q, v in zip(K, (w * d.ravel()[:, None]).sum(0) / w.sum(0))])
