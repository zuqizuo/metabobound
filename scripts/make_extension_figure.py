"""Figure 5: ambiguity sweep, naive best-annotation selection bias,
and the known-identity oracle. Reads results/simulation_extension/summary.json.
"""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

base = Path(__file__).resolve().parents[1]
summary = json.loads((base / "results" / "simulation_extension" / "summary.json").read_text(encoding="utf-8"))
sc = summary["scenarios"]
ambs = sorted({s["ambiguity"] for s in sc})
x = [a * 100 for a in ambs]

def series(method, effect, key):
    vals = []
    for a in ambs:
        row = next(s for s in sc if s["ambiguity"] == a and s["effect"] == effect)
        v = row.get(f"{method}_{key}")
        vals.append(np.nan if v is None else v)
    return vals

fig, axes = plt.subplots(1, 2, figsize=(11, 4.4))
ax = axes[0]
ax.plot(x, series("coherent", 1.2, "power"), "o-", color="#1f5fa8", label="Coherent envelopes", lw=2)
ax.plot(x, series("separate", 1.2, "power"), "s--", color="#d9772b", label="Separate envelopes", lw=2)
ax.plot(x, series("best", 1.2, "power"), "^:", color="#c0392b", label="Naive best annotation", lw=2)
ax.plot(x, series("oracle", 1.2, "power"), "D-.", color="#6b6b6b", label="Known identities (oracle)", lw=2)
ax.set_xlabel("Ambiguous groups (%)")
ax.set_ylabel("Power (shift 1.2)")
ax.set_ylim(0, 1.02)
ax.set_xticks(x)
ax.set_title("A  Power at increasing ambiguity", loc="left")
ax.legend(frameon=False, fontsize=8, loc="lower left")

ax = axes[1]
ax.axhline(0.05, color="k", ls=":", lw=1, label="Nominal 0.05")
ax.plot(x, series("coherent", 1.2, "fwer"), "o-", color="#1f5fa8", label="Coherent envelopes", lw=2)
ax.plot(x, series("separate", 1.2, "fwer"), "s--", color="#d9772b", label="Separate envelopes", lw=2)
ax.plot(x, series("best", 1.2, "fwer"), "^:", color="#c0392b", label="Naive best annotation", lw=2)
ax.plot(x, series("oracle", 1.2, "fwer"), "D-.", color="#6b6b6b", label="Known identities (oracle)", lw=2)
ax.set_xlabel("Ambiguous groups (%)")
ax.set_ylabel("False rejections among null pathways")
ax.set_xticks(x)
ax.set_title("B  Calibration of null pathways (shift 1.2)", loc="left")
ax.legend(frameon=False, fontsize=8, loc="upper left")

fig.tight_layout()
figdir = base / "manuscript" / "figures"
fig.savefig(figdir / "Figure5_extension.png", dpi=300, bbox_inches="tight")
fig.savefig(figdir / "Figure5_extension.svg", bbox_inches="tight")
print("wrote Figure5_extension.png/svg")
