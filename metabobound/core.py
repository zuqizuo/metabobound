"""Exact assignment extrema and conservative randomization envelopes.

One row represents one already deconvoluted neutral-compound group. The
injectivity constraint is appropriate only after redundant ions are collapsed.
"""
from dataclasses import dataclass
import itertools
import numpy as np
from scipy.optimize import linear_sum_assignment


@dataclass
class Bound:
    lower: float
    upper: float
    lower_assignment: dict
    upper_assignment: dict


class AssignmentModel:
    def __init__(self, candidates, reference_universe=None, normalize_multiplicity=False,
                 reference_degrees=None):
        if not candidates:
            raise ValueError("At least one group is required")
        self.groups = list(candidates)
        self.candidates = {g: tuple(sorted(set(map(str, cs)))) for g, cs in candidates.items()}
        if any(not cs for cs in self.candidates.values()):
            raise ValueError("Every group needs at least one candidate")
        self.metabolites = sorted(set(itertools.chain.from_iterable(self.candidates.values())))
        self.reference_universe = frozenset(self.metabolites if reference_universe is None else reference_universe)
        if not set(self.metabolites).issubset(self.reference_universe):
            raise ValueError("Reference universe must contain every candidate")
        self.allowed = np.array([[m in self.candidates[g] for m in self.metabolites]
                                 for g in self.groups])
        self.normalize_multiplicity = normalize_multiplicity
        self.reference_degrees = (dict(reference_degrees) if reference_degrees is not None else
                                  dict(zip(self.metabolites,self.allowed.sum(0).tolist())))
        if normalize_multiplicity:
            for m,current_degree in zip(self.metabolites,self.allowed.sum(0)):
                try:degree=float(self.reference_degrees[m])
                except (KeyError,TypeError,ValueError) as exc:
                    raise ValueError('Reference degrees must cover every current candidate') from exc
                if not np.isfinite(degree) or degree<=0 or degree<current_degree:
                    raise ValueError('Reference degrees must be finite positive and at least current candidate incidence')
        self._solve(np.zeros(self.allowed.shape))  # detects Hall-condition failures

    def _solve(self, cost):
        if len(self.groups) > len(self.metabolites):
            raise ValueError("No injective assignment: too few distinct metabolites")
        try:
            rows, cols = linear_sum_assignment(np.where(self.allowed, cost, np.inf))
        except ValueError as exc:
            raise ValueError("No feasible injective assignment; check candidate sets and ion grouping") from exc
        assignment = {self.groups[i]: self.metabolites[j] for i, j in zip(rows, cols)}
        return float(cost[rows, cols].sum()), assignment

    def bounds(self, scores, pathway):
        scores = np.asarray(scores, float)
        if scores.shape != (len(self.groups),) or not np.isfinite(scores).all():
            raise ValueError("Scores must be finite and follow model.groups order")
        pathway = set(pathway)
        if not pathway:
            raise ValueError("Empty pathway")
        # Fixed candidate-universe denominator; never depends on an assignment or labels.
        denominator = len(pathway.intersection(self.reference_universe))
        if not denominator:
            raise ValueError("Pathway has no metabolites in the candidate universe")
        member = np.array([m in pathway for m in self.metabolites], float)
        if self.normalize_multiplicity:
            member /= np.array([self.reference_degrees[m] for m in self.metabolites])
        cost = scores[:, None] * member[None, :] / denominator
        lo, a_lo = self._solve(cost)
        neg_hi, a_hi = self._solve(-cost)
        return Bound(lo, -neg_hi, a_lo, a_hi)

    def pin(self, group, metabolite):
        if metabolite not in self.candidates[group]:
            raise ValueError("Pin must be an existing candidate")
        return type(self)({g: [metabolite] if g == group else cs
                           for g, cs in self.candidates.items()}, self.reference_universe,
                          self.normalize_multiplicity, self.reference_degrees)

    def priorities(self, scores, pathway):
        """Guaranteed observed-score width reduction after a perfect single ID.

        This is minimax value of information, not an expected probability of
        experimental success. Impossible candidate outcomes are excluded.
        """
        base = self.bounds(scores, pathway)
        width = base.upper - base.lower
        result = []
        for g, cs in self.candidates.items():
            if len(cs) == 1:
                continue
            widths = {}
            for m in cs:
                try:
                    b = self.pin(g, m).bounds(scores, pathway)
                except ValueError:
                    continue
                widths[m] = max(0., b.upper - b.lower)
            worst = max(widths.values())
            result.append(dict(group=g, guaranteed_width_reduction=max(0., width-worst),
                               worst_remaining_width=worst, outcome_widths=widths))
        return sorted(result, key=lambda row: (-row["guaranteed_width_reduction"], row["group"]))


class IonAssignmentModel(AssignmentModel):
    """One identity per ion, allowing multiple ions to share a metabolite.

    Fixed inverse candidate-degree weights optionally cap each metabolite's
    total possible evidence weight at one. No grouping inferred from outcomes.
    """
    def _solve(self, cost):
        masked=np.where(self.allowed,cost,np.inf)
        cols=masked.argmin(1)
        rows=np.arange(len(self.groups))
        return float(cost[rows,cols].sum()),dict(zip(self.groups,[self.metabolites[j] for j in cols]))

    def coefficient_bounds(self,pathways):
        lo,hi=[],[]
        for p in pathways.values():
            p=set(p);denom=len(p & self.reference_universe)
            if not denom:raise ValueError('Pathway has no candidate coverage')
            weights=np.array([float(m in p)/denom for m in self.metabolites])
            if self.normalize_multiplicity:
                weights/=np.array([self.reference_degrees[m] for m in self.metabolites])
            lo.append(np.where(self.allowed,weights,np.inf).min(1))
            hi.append(np.where(self.allowed,weights,-np.inf).max(1))
        return np.array(lo).T,np.array(hi).T

    def extrema_many(self,scores,pathways):
        """Exact separable extrema for signed score vectors, batched in BLAS."""
        lo,hi=self.coefficient_bounds(pathways)
        scores=np.asarray(scores)
        positive=np.maximum(scores,0);negative=np.minimum(scores,0)
        return positive@lo+negative@hi,positive@hi+negative@lo


def validate_partition(values,n,name):
    array=np.asarray(values)
    if array.shape!=(n,):raise ValueError(f'{name} vector length mismatch')
    for value in array:
        try:missing=value is None or bool(value!=value)
        except (TypeError,ValueError) as exc:raise ValueError(f'{name} contains missing or non-scalar categories') from exc
        if missing:raise ValueError(f'{name} contains missing categories')
    try:np.unique(array)
    except TypeError as exc:raise ValueError(f'{name} categories must have comparable types') from exc
    return array


def validate_design(x, labels, blocks=None):
    x, labels = np.asarray(x, float), np.asarray(labels)
    if x.ndim != 2 or x.shape[0] != len(labels) or not np.isfinite(x).all():
        raise ValueError("X must be a finite sample-by-group matrix aligned to labels")
    if set(labels.tolist()) != {0, 1} or min(np.sum(labels == 0), np.sum(labels == 1)) < 2:
        raise ValueError("Labels must be 0/1 with at least two observations per arm")
    if blocks is not None:
        blocks = validate_partition(blocks,len(labels),'Block')
        for b in np.unique(blocks):
            idx = np.flatnonzero(blocks == b)
            if len(idx) != 2 or set(labels[idx]) != {0, 1}:
                raise ValueError("Paired mode requires exactly one 0 and one 1 per subject")
    return x, labels.astype(int), blocks


def feature_scores(x, labels, blocks=None):
    """Squared studentized contrast; omnibus magnitude, without direction claims."""
    x, labels, blocks = validate_design(x, labels, blocks)
    if blocks is None:
        a, b = x[labels == 1], x[labels == 0]
        diff = a.mean(0) - b.mean(0)
        variance = a.var(0, ddof=1)/len(a) + b.var(0, ddof=1)/len(b)
    else:
        diffs = np.array([x[(blocks == b) & (labels == 1)][0] -
                          x[(blocks == b) & (labels == 0)][0] for b in np.unique(blocks)])
        diff = diffs.mean(0)
        variance = diffs.var(0, ddof=1)/len(diffs)
    # Fixed numerical ridge: documented, identical for observed and permuted data.
    return diff**2 / np.maximum(variance, 1e-12)


def permute_labels(labels, rng, blocks=None, strata=None):
    if blocks is None and strata is None:
        return rng.permutation(labels)
    if blocks is not None and strata is not None:
        raise ValueError('Use either paired blocks or unpaired permutation strata')
    out = np.asarray(labels).copy()
    partition=np.asarray(blocks if blocks is not None else strata)
    if partition.shape!=out.shape:raise ValueError('Permutation partition length mismatch')
    for b in np.unique(partition):
        idx = np.flatnonzero(partition == b)
        out[idx] = rng.permutation(out[idx])
    return out


def pathway_test(model, x, labels, pathways, permutations=999, seed=42, blocks=None,
                 strata=None, envelope='coherent'):
    """Pointwise p-value envelopes on a shared Monte Carlo permutation schedule.

    p_upper dominates the MC permutation p-value of every FIXED feasible
    assignment. It need not equal the sharp supremum over fixed assignments.
    """
    if not isinstance(permutations, int) or permutations < 1:
        raise ValueError("permutations must be a positive integer")
    x, labels, blocks = validate_design(x, labels, blocks)
    if blocks is not None and strata is not None:
        raise ValueError('Use either paired blocks or unpaired permutation strata')
    if strata is not None:strata=validate_partition(strata,len(labels),'Strata')
    if x.shape[1] != len(model.groups):
        raise ValueError("Matrix columns must match model.groups")
    if not pathways:
        raise ValueError("At least one pathway is required")
    pathways = {p: set(ms) for p, ms in pathways.items()}
    scores = feature_scores(x, labels, blocks)
    observed = {p: model.bounds(scores, ms) for p, ms in pathways.items()}
    if envelope not in ('coherent','separate'):raise ValueError('Unknown envelope')
    rng = np.random.default_rng(seed)
    perm_scores=np.array([feature_scores(x,permute_labels(labels,rng,blocks,strata),blocks)
                          for _ in range(permutations)])
    if isinstance(model,IonAssignmentModel):
        ls,us=model.extrema_many(perm_scores,pathways)
        ld,ud=model.extrema_many(perm_scores-scores,pathways)
    else:
        ls=np.empty((permutations,len(pathways)));us=np.empty_like(ls)
        ld=np.empty_like(ls);ud=np.empty_like(ls)
        for i,s in enumerate(perm_scores):
            for j,(p,ms) in enumerate(pathways.items()):
                b=model.bounds(s,ms);d=model.bounds(s-scores,ms)
                ls[i,j],us[i,j]=b.lower,b.upper
                ld[i,j],ud[i,j]=d.lower,d.upper
    obslo=np.array([b.lower for b in observed.values()])
    obshi=np.array([b.upper for b in observed.values()])
    tol=1e-10*np.maximum(1.,np.maximum(np.abs(us),np.abs(obshi)))
    separate_lo=(1+(ls>=obshi).sum(0))/(permutations+1)
    separate_hi=(1+(us>=obslo-tol).sum(0))/(permutations+1)
    coherent_lo=(1+(ld>=0).sum(0))/(permutations+1)
    coherent_hi=(1+(ud>=-tol).sum(0))/(permutations+1)
    rows, witnesses = [], {}
    for j,(p, b) in enumerate(observed.items()):
        rows.append(dict(pathway=p, score_lower=b.lower, score_upper=b.upper,
                         ambiguity_width=max(0., b.upper-b.lower),
                         p_lower=float(coherent_lo[j] if envelope=='coherent' else separate_lo[j]),
                         p_upper=float(coherent_hi[j] if envelope=='coherent' else separate_hi[j]),
                         p_upper_separate=float(separate_hi[j]),p_lower_separate=float(separate_lo[j])))
        witnesses[p] = dict(lower=b.lower_assignment, upper=b.upper_assignment)
    adjusted = holm([r["p_upper"] for r in rows])
    for row, p in zip(rows, adjusted):
        row["p_upper_holm"] = p
        row["status"] = "robust_rejection" if p <= .05 else "unresolved"
    return rows, witnesses


def holm(pvalues):
    p = np.asarray(pvalues, float)
    order = np.argsort(p)
    out = np.empty_like(p)
    out[order] = np.minimum(1., np.maximum.accumulate((len(p)-np.arange(len(p))) * p[order]))
    return out.tolist()
