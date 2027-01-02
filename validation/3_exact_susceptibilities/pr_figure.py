"""usage: pr_figure.py DIR   Figure 7b, for the pull request: figure 7 drawn again from DIR/7_susceptibility_vs_exact.csv. The curves
"DMFT" of that file are opendf without dual-fermion iterations (df_sc_iter=0, local DMFT self-energy), and are labelled so here."""
import csv, sys, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = sys.argv[1]; R = {}
for r in csv.DictReader(open(D + "/7_susceptibility_vs_exact.csv")):
    R.setdefault((r["curve"], r["channel"]), []).append((float(r["path_position"]), float(r["chi"]), float(r["error"] or 0)))
C = [("DMFT original chain", "--", "#eb6834", "DF, no iterations, original code"), ("DMFT ALPS chain", "-", "#eb6834", "DF, no iterations, ALPS"),
     ("DF original chain", "--", "#2a78d6", "DF, converged, original code"), ("DF ALPS chain", "-", "#2a78d6", "DF, converged, ALPS")]
fig, ax = plt.subplots(1, 2, figsize=(12, 5.2)); e = 2 + 2**.5
for a, ch in zip(ax, ("spin", "charge")):
    for name, ls, col, lab in C: a.plot(*list(zip(*R[name, ch]))[:2], ls, color=col, lw=2, label=lab)
    for L, mk in ((12, "s"), (16, "o")):
        x, y, err = zip(*R[f"DQMC {L}x{L}", ch]); a.errorbar(x, y, err, fmt=mk, ms=6, mfc="white", color="#222222", lw=1.2, capsize=2, zorder=5, label=f"DQMC, {L}×{L} sites")
    a.set_xticks((0, 1, 2, e), ("Γ", "(π,0)", "(π,π)", "Γ")); a.tick_params(labelsize=13); a.grid(axis="x", color="#dddddd"); a.spines[["top", "right"]].set_visible(False)
    a.set_title({"spin": "Spin: χ of n↑ − n↓", "charge": "Charge: χ of n↑ + n↓"}[ch], fontsize=15); a.set_ylabel("χ(q, Ω = 0)", fontsize=14)
fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False, fontsize=13)
fig.tight_layout(rect=(0, .14, 1, 1)); fig.savefig(D + "/7b_susceptibility_no_iterations_vs_dqmc.png", dpi=110)
