"""Factorial stress test: sample size x pathway size x feature correlation.
Ion-level model (the model used for the real-data analyses), 499 permutations.
Reports coherent power (shift 1.2) and familywise error (global null)."""
import argparse, json, time
from pathlib import Path
import numpy as np
import pandas as pd
from metabobound.core import IonAssignmentModel, pathway_test, feature_scores

def make(rng, n, q, rho, effect):
    p = 4 * q
    eps = rng.normal(size=(n, p))
    u = rng.normal(size=(n, 1))
    x = np.sqrt(1 - rho) * eps + np.sqrt(rho) * u
    y = np.array([0] * (n // 2) + [1] * (n - n // 2))
    x[y == 1, :q] += effect
    cand = {f"g{i}": [f"m{i}"] for i in range(p)}
    for i in rng.choice(p, p // 2, replace=False):
        cand[f"g{i}"].append(f"m{int(rng.integers(p))}")
        cand[f"g{i}"].append(f"decoy{i}")
    paths = {f"P{k}": [f"m{i}" for i in range(k * q, (k + 1) * q)] for k in range(4)}
    return x, y, cand, paths

def run(reps, perms, seed):
    rng = np.random.default_rng(seed)
    rec = []
    for n in [16, 32, 64]:
        for q in [3, 6, 12]:
            for rho in [0.0, 0.6]:
                for effect in [0.0, 1.2]:
                    for r in range(reps):
                        x, y, cand, paths = make(rng, n, q, rho, effect)
                        try:
                            model = IonAssignmentModel(cand)
                        except ValueError:
                            continue
                        rows, _ = pathway_test(model, x, y, paths, perms, int(rng.integers(2**31)))
                        sig = rows[0]; null = rows[1:]
                        rec.append(dict(n=n, q=q, rho=rho, effect=effect, rep=r,
                                        power=float(sig["p_upper_holm"] <= .05),
                                        null_rej=int(any(z["p_upper_holm"] <= .05 for z in null))))
    return pd.DataFrame(rec)

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--perms", type=int, default=499)
    ap.add_argument("--seed", type=int, default=20261209)
    ap.add_argument("--out", default="results/simulation_stress")
    a = ap.parse_args()
    t = time.perf_counter()
    df = run(a.reps, a.perms, a.seed)
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / "replicates.csv", index=False)
    rows = []
    for (n, q, rho), sub in df.groupby(["n", "q", "rho"]):
        pw = sub[sub.effect == 1.2]["power"].mean()
        fw = sub[sub.effect == 0.0]["null_rej"].mean()
        rows.append(dict(n=int(n), q=int(q), rho=float(rho), power=float(pw), fwer=float(fw)))
    summary = dict(reps=a.reps, perms=a.perms, seed=a.seed,
                   seconds=time.perf_counter() - t, cells=rows)
    (out / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print("done", round(summary["seconds"], 1), "s")
    print(pd.DataFrame(rows).to_string(index=False))
