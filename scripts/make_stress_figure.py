"""Figure 6: factorial stress test heatmap (power and calibration)."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

base = Path(__file__).resolve().parents[1]
cells = json.loads((base / "results" / "simulation_stress" / "summary.json").read_text(encoding="utf-8"))["cells"]
ns = [16, 32, 64]; qs = [3, 6, 12]; rhos = [0.0, 0.6]

fig, axes = plt.subplots(1, 2, figsize=(10, 4.0), sharey=True)
for ax, rho in zip(axes, rhos):
    M = np.array([[next(c["power"] for c in cells if c["n"] == n and c["q"] == q and c["rho"] == rho) for n in ns] for q in qs])
    im = ax.imshow(M, vmin=0, vmax=1, cmap="viridis", aspect="auto", origin="lower")
    for i, q in enumerate(qs):
        for j, n in enumerate(ns):
            ax.text(j, i, f"{M[i, j]:.2f}", ha="center", va="center",
                    color="white" if M[i, j] < 0.6 else "black", fontsize=9)
    ax.set_xticks(range(len(ns))); ax.set_xticklabels([f"n={n}" for n in ns])
    ax.set_yticks(range(len(qs))); ax.set_yticklabels([f"q={q}" for q in qs])
    r = [] if rho == 0.0 else [c["fwer"] for c in cells]
    ax.set_title(r"$\rho$ = %.1f  (max FWER %.3f)" % (rho, max(c["fwer"] for c in cells if c["rho"] == rho)), loc="left", fontsize=10)
    ax.set_xlabel("Sample size")
axes[0].set_ylabel("Pathway size")
fig.colorbar(im, ax=axes, fraction=0.025, pad=0.02, label="Power (shift 1.2)")
fig.savefig(base / "manuscript" / "figures" / "Figure6_stress.png", dpi=300, bbox_inches="tight")
fig.savefig(base / "manuscript" / "figures" / "Figure6_stress.svg", bbox_inches="tight")
print("wrote Figure6_stress.png/svg")
