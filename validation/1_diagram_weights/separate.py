"""usage: separate.py ORIGINAL.h5 ALPS.h5 RUNS   Effect of each correction alone on Sigma(k, i w0) and the susceptibilities, same input file.
RUNS: output folder of run_variants.sh. First the check: ALPS with both corrections undone against the original program. Then each correction alone against that build.
Susceptibilities of n_up - n_dn (4 x spin_susc) and n_up + n_dn (2 x charge_susc). W0 is the static value."""
import sys, h5py, numpy as np
Z = lambda x: x[..., 0] + 1j * x[..., 1]
def rd(p):
    with h5py.File(p) as f:
        s = Z(f["df/sigma_lat/data"][()]); k = [x for x in f["df"] if "_susc_W" in x and x.endswith("_k")]
        return s[len(s) // 2], {(x.split("_")[0], round(float(x.split("_W")[1][:-2]) * 3 / (2 * np.pi))): f[f"df/{x}/data"][()][..., 0] * (4 if x.startswith("spin") else 2) for x in k}
o, n = rd(sys.argv[1]), rd(sys.argv[2]); w, b, z = (rd(f"{sys.argv[3]}/{v}/output.h5") for v in ("bubble_undone", "weight_undone", "both_undone"))
h = len(o[0]) // 2; pts = {"(pi,0)": (h, 0), "(pi/2,pi/2)": (h // 2, h // 2), "(pi,pi)": (h, h), "(0,0)": (0, 0)}
print("original program: Sigma", {q: str(np.round(o[0][i], 5)) for q, i in pts.items()}, "static spin(pi,pi) %.5f charge(pi,pi) %.5f charge(0,0) %.5f" % (o[1]["spin", 0][h, h], o[1]["charge", 0][h, h], o[1]["charge", 0][0, 0]))
def show(name, x, y):
    d = x[0] - y[0]; print(f"\n{name}\n  Sigma(k, iw0): max|Re| {abs(d.real).max():.1e}  max|Im| {abs(d.imag).max():.1e}  at", ", ".join(f"{q} {d[i].real:+.1e} {d[i].imag:+.1e}i" for q, i in pts.items()))
    for c in ("spin", "charge"):
        e = {m: x[1][c, m] - y[1][c, m] for m in range(-3, 4)}
        print(f"  {c:6s} static: max {abs(e[0]).max():.1e} ({(abs(e[0]) / abs(y[1][c, 0])).max():.3%})  (pi,pi) {e[0][h, h]:+.1e} (0,0) {e[0][0, 0]:+.1e}   max at W-3..W3:", " ".join(f"{abs(e[m]).max():.1e}" for m in e))
show("CHECK: both undone - original program", z, o)
show("first-order weight alone", w, z)
show("last bubble frequency alone", b, z)
show("both", n, z)
print("\nboth - (sum of the two alone), max: Sigma %.1e" % abs(n[0] + z[0] - w[0] - b[0]).max(), *(f"{c} {max(abs(n[1][c, m] + z[1][c, m] - w[1][c, m] - b[1][c, m]).max() for m in range(-3, 4)):.1e}" for c in ("spin", "charge")))
print("original, max |chi(W) - chi(-W)|:", *(f"{c} {max(abs(o[1][c, m] - o[1][c, -m]).max() for m in (1, 2, 3)):.1e}" for c in ("spin", "charge")), " ALPS:", *(f"{c} {max(abs(n[1][c, m] - n[1][c, -m]).max() for m in (1, 2, 3)):.1e}" for c in ("spin", "charge")))
