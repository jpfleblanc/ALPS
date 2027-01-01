"""usage: sigma_maps.py ORIGINAL.h5 ALPS.h5 OUT   Maps of Re and Im Sigma(kx, ky) at the first Matsubara frequency: original OpenDF, ALPS opendf, difference.
Both files must come from the same input file. Writes OUT.png and OUT.csv (all k-points)."""
import csv, sys, h5py, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
def rd(p):
    with h5py.File(p) as f: x = f["df/sigma_lat/data"][()]
    return (x[..., 0] + 1j * x[..., 1])[len(x) // 2]
o, n = rd(sys.argv[1]), rd(sys.argv[2]); d = n - o; K = len(o); h = 1 + 1 / K
for t, f in (("Re", np.real), ("Im", np.imag)):
    print(f"{t}: original {f(o).min():+.6f} to {f(o).max():+.6f}; largest |difference| {abs(f(d)).max():.2e} at k-index {np.unravel_index(abs(f(d)).argmax(), d.shape)}, rms {np.sqrt((f(d)**2).mean()):.2e}, {abs(f(d)).max() / abs(f(o)).max():.2%} of the largest |{t} Sigma|")
for q, i in {"(pi,0)": (K // 2, 0), "(pi/2,pi/2)": (K // 4, K // 4), "(0,0)": (0, 0), "(pi,pi)": (K // 2, K // 2)}.items(): print(f"{q:12s} original {o[i]:.6f}  ALPS {n[i]:.6f}  difference {d[i]:.6f}")
seq = LinearSegmentedColormap.from_list("b", ["#e8f1fd", "#84b9f3", "#257de0", "#0e3d7e"])
div = LinearSegmentedColormap.from_list("d", ["#1757ac", "#84b9f3", "#efefef", "#f3a5a5", "#b52a2b"])
wrap = lambda a: np.pad(np.fft.fftshift(a), ((0, 1), (0, 1)), mode="wrap")
plt.rcParams.update({"font.size": 10, "axes.titlesize": 10})
fig, ax = plt.subplots(2, 3, figsize=(12.6, 7.6), constrained_layout=True)
for row, t, f in zip(ax, ("Re", "Im"), (np.real, np.imag)):
    lo, hi = min(f(o).min(), f(n).min()), max(f(o).max(), f(n).max()); m = abs(f(d)).max()
    for i, (a, x, s) in enumerate(zip(row, (f(o), f(n), f(d)), ("original OpenDF", "ALPS opendf", "difference, ALPS − original"))):
        # Im: one sign everywhere, so a one-colour scale over the range of the values
        kw = dict(cmap=seq.reversed() if t == "Im" else div) | (dict(vmin=lo, vmax=hi) if i < 2 else dict(vmin=-m, vmax=m) if t == "Re" else {})
        im = a.imshow(wrap(x).T, origin="lower", extent=(-h, h, -h, h), **kw)
        a.set(title=f"{t} Σ, {s}", xticks=(-1, 0, 1), yticks=(-1, 0, 1), xticklabels=("−π", "0", "π"), yticklabels=("−π", "0", "π"), xlabel="$k_x$", ylabel="$k_y$")
        cb = fig.colorbar(im, ax=a, shrink=0.85, label="Σ / t" if i == 0 else None)
        if i == 2: cb.formatter.set_powerlimits((0, 0)); cb.update_ticks()
fig.suptitle("Dual-fermion self-energy Σ(k, iω₀) from the same input file. U/t = 2, T/t = 1/3, half filling, Ω₋₃ to Ω₃, 32×32")
fig.savefig(sys.argv[3] + ".png", dpi=110)
with open(sys.argv[3] + ".csv", "w") as f:
    w = csv.writer(f); w.writerow("kx_over_pi ky_over_pi re_original im_original re_alps im_alps re_difference im_difference".split())
    for i in range(K):
        for j in range(K): w.writerow([2 * i / K, 2 * j / K] + [f"{v:.8f}" for z in (o, n, d) for v in (z[i, j].real, z[i, j].imag)])
