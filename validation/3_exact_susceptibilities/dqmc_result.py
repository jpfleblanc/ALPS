"""usage: dqmc_result.py ($DATA/exact/dqmc_data from dqmc_runs.sh)   DQMC susceptibilities: each run (errors from its consecutive blocks, grouped by 5), and dtau -> 0. chi_m uses the 2 S_x estimator."""
import glob, re, sys, os, numpy as np
here = os.environ["DATA"] + "/exact"; R = {}
for key in sorted({p.split("_seed")[0].removesuffix(".txt") for p in glob.glob(here + "/dqmc_data/L*.txt")}):
    p = key + ".txt"
    L, b, S = map(int, re.findall(r"L(\d+)_b(\d+)_S(\d+)", p)[0]); rows = [l.split()[1:] for f in sorted(glob.glob(key + ".txt") + glob.glob(key + "_seed*.txt")) for l in open(f) if l[0] != "#"]
    rows = [x for x in rows if len(x) == len(rows[0])]
    if len(rows) < 10: continue
    a = np.array(rows, float); g = 5; n = len(a) // g; a = a[:n * g].reshape(n, g, -1).mean(1)
    qs = [(i, j) for i in range(L // 2 + 1) for j in range(i + 1)]; m, e = a.mean(0), a.std(0, ddof=1) / n**.5
    for i, q in enumerate(qs):
        f = (q[0] * 2 / L, q[1] * 2 / L)
        R[b, L, S, f] = [(m[3 * i + k], e[3 * i + k]) for k in (2, 1, 0)]    # 2Sx, charge, Sz
names = {(1., 1.): "(pi,pi)", (1., 0.): "(pi,0)", (0., 0.): "(0,0)", (.5, .5): "(pi/2,pi/2)"}
out = {}
for b, L, S in sorted({k[:3] for k in R}):
    for f, n in names.items():
        if (b, L, S, f) in R: x = R[b, L, S, f]; print(f"beta={b} L={L} slices={S} {n:12s} spin {x[0][0]:.4f}({x[0][1]:.4f})  charge {x[1][0]:.5f}({x[1][1]:.5f})  spin from S_z {x[2][0]:.3f}({x[2][1]:.3f})")
print("dtau -> 0: (4 x fine - coarse)/3")
for b, L, S in sorted({k[:3] for k in R}):
    if (b, L, 2 * S, (1., 1.)) not in R: continue
    for f, n in names.items():
        x, y = R[b, L, S, f], R[b, L, 2 * S, f]; z = [((4 * y[k][0] - x[k][0]) / 3, np.hypot(4 * y[k][1], x[k][1]) / 3) for k in (0, 1)]
        print(f"beta={b} L={L} {n:12s} spin {z[0][0]:.4f}({z[0][1]:.4f})  charge {z[1][0]:.5f}({z[1][1]:.5f})")

# beta = 3: least squares chi(L, dtau) = chi + fs(L) + a dtau^2 over L = 12 and 16; L = 8 has a free offset and only helps to fix a.
# fs(L) is the small finite-size shift of the DF result itself (finite_size.py, at most 0.0056 at L = 12).
FS = {"spin": {12: (.0012, .0026, .0056, .0011), 16: (.0001, .0003, .0007, .0001)}, "charge": {12: (-.0001, .0005, .0011, .0001), 16: (0, .0001, .0001, 0)}}
print("exact, L -> infinity, dtau -> 0, beta = 3")
with open(here + "/dqmc_final.csv", "w") as out:
    out.write("channel,q,chi,error,chi2,dof\n")
    for k, ch in ((0, "spin"), (1, "charge")):
        for i, (f, n) in enumerate(names.items()):
            A, y, e = [], [], []
            for b, L, S in sorted({x[:3] for x in R}):
                if b != 3: continue
                v, err = R[b, L, S, f][k]; A.append([L != 8, (3 / S)**2, L == 8]); y.append(v - (FS[ch][L][i] if L != 8 else 0)); e.append(err)
            A, y, e = np.array(A, float), np.array(y), np.array(e); C = np.linalg.inv((A / e[:, None]**2).T @ A); x = C @ (A / e[:, None]**2).T @ y
            c2 = (((y - A @ x) / e)**2).sum(); out.write(f"{ch},{n.replace(',', ' ')},{x[0]:.5f},{C[0, 0]**.5:.5f},{c2:.1f},{len(y) - 3}\n")
            print(f"{ch:6s} {n:12s} {x[0]:.4f}({C[0, 0]**.5:.4f})  chi2 {c2:.1f} / {len(y) - 3}")
