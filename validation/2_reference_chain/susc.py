"""Spin and charge susceptibilities, original program against ALPS: numbers, CSV and maps.
usage: susc.py OUT ($DATA: both chains and same_input; figure 6). chi is that of m = n_up - n_dn (4 x spin_susc) and of n = n_up + n_dn (2 x charge_susc)."""
import csv, os, sys, h5py, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
REF, here = os.environ["DATA"], os.path.abspath(sys.argv[1])
def rd(p, ch, W="0.000000"):
    with h5py.File(p + "/output.h5") as f: d = f[f"df/{ch}_susc_W{W}_k/data"][()]
    assert abs(d[..., 1]).max() < 1e-12
    return d[..., 0] * {"spin": 4, "charge": 2}[ch]
old, new = f"{REF}/old_code/5_opendf/nb%d_bubble%d", f"{REF}/new_code/5_opendf/nb%d_bubble%d"
same, orig = f"{REF}/same_input/nb%d_bubble%d", f"{REF}/variants/both_undone"   # the second one from 1_diagram_weights/run_variants.sh
Ws = ["0.000000", "2.094395", "4.188790", "6.283185"]; P = {"(pi,pi)": (16, 16), "(pi,0)": (16, 0), "(0,0)": (0, 0)}
with open(here + "/6_susceptibility_maps.csv", "w") as f:
    w = csv.writer(f); w.writerow("nbosonic channel part Omega q original alps_same_input alps_own_chain".split())
    for nb in (1, 4):
        for ch in ("spin", "charge"):
            for W in Ws:
                for b in (1, 0):
                    o, n = rd(old % (nb, b), ch, W), rd(new % (nb, b), ch, W)
                    s = rd(same % (nb, b), ch, W)
                    for q, i in P.items(): w.writerow([nb, ch, "total" if b else "vertex part", W, q, *(f"{x[i]:.6f}" for x in (o, s, n))])
                    print(f"nb={nb} {ch:6s} Omega={W} {'total ' if b else 'vertex'} original (pi,pi) {o[16,16]:+.5f} (0,0) {o[0,0]:+.5f} | max|diff| same input {abs(s-o).max():.1e} ({(abs(s-o)/abs(o)).max():.1e} rel), own chain {abs(n-o).max():.1e} ({(abs(n-o)/abs(o)).max():.1e} rel)")
for ch in ("spin", "charge") if os.path.exists(orig) else ():
    for W in Ws: print("ALPS with the original numerics, same input,", ch, W, "max|diff| to the original: %.1e" % abs(rd(orig, ch, W) - rd(old % (4, 1), ch, W)).max())
seq = LinearSegmentedColormap.from_list("b", ["#e8f1fd", "#84b9f3", "#257de0", "#0e3d7e"])
div = LinearSegmentedColormap.from_list("d", ["#1757ac", "#84b9f3", "#efefef", "#f3a5a5", "#b52a2b"])
wrap = lambda a: np.pad(np.fft.fftshift(a), ((0, 1), (0, 1)), mode="wrap")
plt.rcParams.update({"font.size": 10, "axes.titlesize": 10})
fig, ax = plt.subplots(2, 4, figsize=(16.5, 7.6), constrained_layout=True)
for row, ch, name in zip(ax, ("spin", "charge"), ("χ of n↑ − n↓ (spin)", "χ of n↑ + n↓ (charge)")):
    o, s, n = rd(old % (4, 1), ch), rd(same % (4, 1), ch), rd(new % (4, 1), ch)
    lo, hi = min(x.min() for x in (o, s, n)), max(x.max() for x in (o, s, n)); h = 1 + 1 / 32
    for i, (a, d, t) in enumerate(zip(row, (o, n, s - o, n - o), ("Original chain", "ALPS chain", "Difference, same input file\n(ALPS opendf − original)", "Difference, complete chains\n(ALPS − original)"))):
        m = abs(d).max(); kw = dict(cmap=seq, vmin=lo, vmax=hi) if i < 2 else dict(cmap=div, vmin=-m, vmax=m)
        im = a.imshow(wrap(d).T, origin="lower", extent=(-h, h, -h, h), **kw)
        a.set(title=t, xticks=(-1, 0, 1), yticks=(-1, 0, 1), xticklabels=("−π", "0", "π"), yticklabels=("−π", "0", "π"), xlabel="$q_x$", ylabel="$q_y$")
        cb = fig.colorbar(im, ax=a, shrink=0.8, label=name if i == 0 else None)
        if i > 1: cb.formatter.set_powerlimits((0, 0)); cb.update_ticks()
fig.suptitle("Dual-fermion susceptibilities at Ω = 0, lattice bubble included. U/t = 2, T/t = 1/3, half filling, Ω₋₃ to Ω₃, 32×32")
fig.savefig(here + "/6_susceptibility_maps.png", dpi=110)
