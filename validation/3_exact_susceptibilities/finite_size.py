"""usage: finite_size.py (after df_total.py)   DF total (vertex part at N = 32 + full bubble) on L x L k-points minus that on 32 x 32, old data: the finite-size effect to expect in DQMC"""
import os, subprocess, sys, numpy as np, h5py
src = open(os.path.dirname(os.path.abspath(__file__)) + "/df_total.py").read(); src = src[:src.index("data = {x: chain")]; exec(src)
from concurrent.futures import ThreadPoolExecutor
def one(L):
    global K
    d = f"{here}/boxes/old_N32_DF_K{L}"; os.makedirs(d, exist_ok=True)
    subprocess.run([OPENDF, "--lattice=square", f"--kpts={L}", "--nbosonic=4", "--df_sc_cutoff=1e-8", "--df_sc_mix=0.5", f"--input={here}/boxes/old_N32_DF/in.h5", "--output=out.h5"], cwd=d, stdout=subprocess.DEVNULL, check=True)
with ThreadPoolExecutor(3) as P: list(P.map(one, (8, 12, 16)))
g, g0, sig, F = chain("old"); ref = None
for L in (32, 16, 12, 8):
    K = L; k = 2 * np.pi * np.arange(K) / K; eps = -2 * (np.cos(k)[:, None] + np.cos(k)[None, :]); r = {}
    with h5py.File(f"{here}/boxes/old_N32_DF" + (f"_K{L}" if L < 32 else "") + "/out.h5") as f:
        box = c(f["df/sigma_lat/data"][()])
        for ch, x in (("spin", 4), ("charge", 2)):
            v = f[f"df/{ch}_susc_W0.000000_k/data"][()][..., 0] * x
            for q, i in {"(pi,pi)": (L // 2, L // 2), "(pi,0)": (L // 2, 0), "(0,0)": (0, 0), "(pi/2,pi/2)": (L // 4, L // 4)}.items(): r[ch, q] = v[i] + bubble(sig, box, i)
    ref = ref or r; print(L, {f"{a} {b}": round(float(r[a, b] - ref[a, b]), 4) for a, b in r})
