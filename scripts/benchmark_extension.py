"""Extension benchmark: ambiguity sweep, naive best-annotation baseline,
known-identity oracle, and the true-identity-absent boundary.

Uses the same generative design and injective model as scripts/benchmark.py so
the new results are directly comparable with the main simulation. This script
adds analyses; it does not replace the frozen primary simulation.
"""
import argparse, json, time, hashlib, platform
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from metabobound.core import (AssignmentModel, pathway_test, feature_scores,
                              permute_labels, holm)

P_SIZE = 6


def make_data(rng, n=32, p=24, effect=0.0):
    x = rng.normal(size=(n, p)) + .4 * rng.normal(size=(n, 1))
    y = np.array([0] * (n // 2) + [1] * (n // 2))
    x[y == 1, :P_SIZE] += effect
    return x, y


def build_candidates(rng, p, ambiguity, drop_truth=False):
    cand = {f"g{i}": [f"m{i}"] for i in range(p)}
    if ambiguity > 0:
        for i in rng.choice(p, int(p * ambiguity), replace=False):
            if drop_truth:
                cand[f"g{i}"] = [f"m{int(rng.integers(p))}", f"decoy{i}"]
            else:
                cand[f"g{i}"].append(f"m{int(rng.integers(p))}")
                cand[f"g{i}"].append(f"decoy{i}")
    return cand


def fixed_annotation_p(assignment, pathway, perm_scores, t0):
    """Permutation p-value for one FIXED annotation A* (unit weights)."""
    groups = list(assignment.keys())
    member = np.array([1.0 if assignment[g] in pathway else 0.0 for g in groups])
    tb = (perm_scores @ member) / P_SIZE
    return (1 + int(np.sum(tb >= t0 - 1e-10 * max(1.0, t0)))) / (perm_scores.shape[0] + 1)


def run_scenario(rng, ambiguity, effect, reps, permutations):
    records = []
    for rep in range(reps):
        x, y = make_data(rng, effect=effect)
        cand = build_candidates(rng, 24, ambiguity)
        try:
            model = AssignmentModel(cand)
        except ValueError:
            continue
        run_seed = int(rng.integers(2 ** 31))
        rows, wit = pathway_test(model, x, y,
                                 {f"P{k}": [f"m{i}" for i in range(k * P_SIZE, (k + 1) * P_SIZE)]
                                  for k in range(4)}, permutations, run_seed)
        scores = feature_scores(x, y)
        truth_obs = [np.sum(scores[k * P_SIZE:(k + 1) * P_SIZE]) / P_SIZE for k in range(4)]
        # shared permutation schedule
        prng = np.random.default_rng(run_seed)
        perm_scores = np.array([feature_scores(x, permute_labels(y, prng))
                                for _ in range(permutations)])
        # oracle (true fixed mapping)
        oracle_p = [(1 + int(np.sum((perm_scores[:, k * P_SIZE:(k + 1) * P_SIZE].sum(1) / P_SIZE)
                                     >= truth_obs[k] - 1e-10 * max(1.0, truth_obs[k])))) / (permutations + 1)
                    for k in range(4)]
        oracle_holm = holm(oracle_p)
        # naive best-annotation: use the annotation attaining U_0, then a fixed-annotation p
        best_p = []
        for k, row in enumerate(rows):
            A_star = wit[row["pathway"]]["upper"]
            best_p.append(fixed_annotation_p(A_star, set(f"m{i}" for i in range(k * P_SIZE, (k + 1) * P_SIZE)),
                                             perm_scores, row["score_upper"]))
        best_holm = holm(best_p)
        coh_holm = [r["p_upper_holm"] for r in rows]
        sep_holm = holm([r["p_upper_separate"] for r in rows])
        for k, row in enumerate(rows):
            records.append(dict(
                ambiguity=ambiguity, effect=effect, replicate=rep, pathway=k,
                truth_signal=int(effect > 0 and k == 0),
                coherent_p=row["p_upper"], coherent_holm=coh_holm[k],
                separate_p=row["p_upper_separate"], separate_holm=sep_holm[k],
                best_p=best_p[k], best_holm=best_holm[k],
                oracle_p=oracle_p[k], oracle_holm=oracle_holm[k],
                coverage=float(row["score_lower"] - 1e-9 <= truth_obs[k] <= row["score_upper"] + 1e-9)))
    return records


def run_misspec(rng, reps, permutations, ambiguity=0.5, effect=1.2):
    records = []
    for rep in range(reps):
        x, y = make_data(rng, effect=effect)
        cand = build_candidates(rng, 24, ambiguity, drop_truth=True)
        try:
            model = AssignmentModel(cand)
        except ValueError:
            continue
        run_seed = int(rng.integers(2 ** 31))
        rows, wit = pathway_test(model, x, y,
                                 {f"P{k}": [f"m{i}" for i in range(k * P_SIZE, (k + 1) * P_SIZE)]
                                  for k in range(4)}, permutations, run_seed)
        scores = feature_scores(x, y)
        for k, row in enumerate(rows):
            truth = np.sum(scores[k * P_SIZE:(k + 1) * P_SIZE]) / P_SIZE
            records.append(dict(replicate=rep, pathway=k,
                                coverage=float(row["score_lower"] <= truth <= row["score_upper"]),
                                gap=float(truth - row["score_upper"])))
    return records


def summarize(df, reps):
    out = []
    for (a, e), sub in df.groupby(["ambiguity", "effect"]):
        nrep = sub["replicate"].nunique()
        null = sub[sub.truth_signal == 0]
        sig = sub[sub.truth_signal == 1]
        row = dict(ambiguity=a, effect=e, replicates=int(nrep))
        for m in ["coherent", "separate", "best", "oracle"]:
            null_rej = null.assign(rej=null[m + "_holm"] <= .05).groupby("replicate").rej.any()
            row[m + "_fwer"] = float(null_rej.mean())
            p = (sig[m + "_holm"] <= .05).mean() if len(sig) else None
            row[m + "_power"] = None if p is None or np.isnan(p) else float(p)
        row["coverage"] = float(sub["coverage"].mean())
        out.append(row)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--null-reps", type=int, default=300)
    ap.add_argument("--power-reps", type=int, default=200)
    ap.add_argument("--permutations", type=int, default=999)
    ap.add_argument("--seed", type=int, default=20261208)
    ap.add_argument("--out", default="results/simulation_extension")
    ap.add_argument("--quick", action="store_true")
    args = ap.parse_args()
    if args.quick:
        args.null_reps = args.power_reps = 5
    rng = np.random.default_rng(args.seed)
    start = time.perf_counter()
    records = []
    for ambiguity in [0.0, 0.25, 0.5, 0.75]:
        for effect in [0.0, 0.6, 1.2]:
            reps = args.null_reps if effect == 0 else args.power_reps
            records += run_scenario(rng, ambiguity, effect, reps, args.permutations)
    miss = run_misspec(rng, args.power_reps, args.permutations)
    df = pd.DataFrame(records)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    df.to_csv(out / "replicates.csv", index=False)
    summary = dict(seed=args.seed, permutations=args.permutations,
                   null_reps=args.null_reps, power_reps=args.power_reps,
                   python=platform.python_version(), numpy=np.__version__,
                   core_sha256=hashlib.sha256(Path("metabobound/core.py").read_bytes()).hexdigest(),
                   seconds=time.perf_counter() - start,
                   scenarios=summarize(df, args.null_reps))
    (out / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    mdf = pd.DataFrame(miss)
    mdf.to_csv(out / "misspecification.csv", index=False)
    (out / "misspecification_summary.json").write_text(json.dumps(
        dict(replicates=int(mdf["replicate"].nunique()),
             coverage=float(mdf["coverage"].mean()),
             median_gap=float(mdf["gap"].median()),
             fraction_truth_above_upper=float((mdf["gap"] > 0).mean())), indent=2), encoding="utf-8")
    print("done", round(summary["seconds"], 1), "s;", len(df), "rows")
