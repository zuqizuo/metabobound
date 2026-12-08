"""Directional (signed) pathway-statistic sensitivity vs omnibus squared score.
Uses the injective model and the same generative design as the main simulation."""
import argparse, json
import numpy as np
from metabobound.core import AssignmentModel, pathway_test, permute_labels, holm

def signed_scores(x, y):
    a, b = x[y == 1], x[y == 0]
    diff = a.mean(0) - b.mean(0)
    var = a.var(0, ddof=1) / len(a) + b.var(0, ddof=1) / len(b)
    return diff / np.sqrt(np.maximum(var, 1e-12))

def make(rng, effect):
    n, p = 32, 24
    x = rng.normal(size=(n, p)) + .4 * rng.normal(size=(n, 1))
    y = np.array([0] * (n // 2) + [1] * (n // 2))
    x[y == 1, :6] += effect
    cand = {f"g{i}": [f"m{i}"] for i in range(p)}
    for i in rng.choice(p, p // 2, replace=False):
        cand[f"g{i}"].append(f"m{int(rng.integers(p))}")
        cand[f"g{i}"].append(f"decoy{i}")
    paths = {f"P{k}": [f"m{i}" for i in range(k * 6, (k + 1) * 6)] for k in range(4)}
    return x, y, cand, paths

def run(reps, effect, perms, seed):
    rng = np.random.default_rng(seed)
    out = []
    for r in range(reps):
        x, y, cand, paths = make(rng, effect)
        model = AssignmentModel(cand)
        rows, _ = pathway_test(model, x, y, paths, perms, int(rng.integers(2**31)))
        omni_holm = [z["p_upper_holm"] for z in rows]
        s0 = signed_scores(x, y)
        run_seed = int(rng.integers(2**31))
        prng = np.random.default_rng(run_seed)
        # one-sided positive coherent envelope on the signed statistic
        upper = [[] for _ in paths]
        for _ in range(perms):
            sb = signed_scores(x, permute_labels(y, prng))
            for k, (name, ms) in enumerate(paths.items()):
                upper[k].append(model.bounds(sb - s0, ms).upper)
        pplus = [(1 + sum(u >= 0 for u in upper[k])) / (perms + 1) for k in range(len(paths))]
        dir_holm = holm(pplus)
        # sign consistency of the observed signed statistic
        L = [model.bounds(s0, ms).lower for ms in paths.values()]
        U = [model.bounds(s0, ms).upper for ms in paths.values()]
        out.append(dict(rep=r, omni_sig=int(omni_holm[0] <= .05), dir_sig=int(dir_holm[0] <= .05),
                        omni_null=int(any(v <= .05 for v in omni_holm[1:])),
                        dir_null=int(any(v <= .05 for v in dir_holm[1:])),
                        sig_lower=L[0], sig_upper=U[0], sign_consistent=int(L[0] > 0)))
    return out

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=40)
    ap.add_argument("--effect", type=float, default=1.2)
    ap.add_argument("--perms", type=int, default=999)
    ap.add_argument("--seed", type=int, default=20261210)
    a = ap.parse_args()
    rec = run(a.reps, a.effect, a.perms, a.seed)
    import numpy as np
    print("effect", a.effect, "reps", len(rec))
    print("omnibus power %.3f  directional power %.3f" % (np.mean([r["omni_sig"] for r in rec]), np.mean([r["dir_sig"] for r in rec])))
    print("omnibus null-rej %.3f  directional null-rej %.3f" % (np.mean([r["omni_null"] for r in rec]), np.mean([r["dir_null"] for r in rec])))
    print("signal sign-consistent fraction %.3f" % np.mean([r["sign_consistent"] for r in rec]))
