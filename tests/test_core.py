import itertools
import unittest
import numpy as np
from metabobound.core import AssignmentModel, feature_scores, pathway_test, holm, permute_labels


def feasible(model):
    return [a for a in itertools.product(*(model.candidates[g] for g in model.groups))
            if len(set(a)) == len(a)]


class TestMathematics(unittest.TestCase):
    def test_bounds_against_exhaustive_search(self):
        rng = np.random.default_rng(91)
        for _ in range(50):
            candidates = {f"g{i}": [f"m{i}"] + [f"m{j}" for j in range(5) if rng.random()<.4]
                          for i in range(4)}
            model = AssignmentModel(candidates)
            scores = rng.normal(size=4)
            pathway = {"m0", "m1"}
            values = [sum(s for s,m in zip(scores,a) if m in pathway)/2 for a in feasible(model)]
            b = model.bounds(scores, pathway)
            self.assertAlmostEqual(b.lower, min(values))
            self.assertAlmostEqual(b.upper, max(values))
            for assignment, value in [(b.lower_assignment,b.lower),(b.upper_assignment,b.upper)]:
                self.assertEqual(len(set(assignment.values())), 4)
                self.assertAlmostEqual(sum(s for g,s in zip(model.groups,scores)
                                           if assignment[g] in pathway)/2, value)

    def test_p_envelope_every_fixed_assignment(self):
        model = AssignmentModel({"a":["x","y"],"b":["y","z"],"c":["x","z","q"]})
        x = np.random.default_rng(17).normal(size=(10,3))
        y = np.array([0]*5+[1]*5)
        rows, _ = pathway_test(model,x,y,{"p":["x","y"]},49,8)
        rng = np.random.default_rng(8)
        observed = feature_scores(x,y)
        perms = [feature_scores(x,permute_labels(y,rng)) for _ in range(49)]
        for a in feasible(model):
            weights = np.array([m in {"x","y"} for m in a])/2
            value = observed @ weights
            p = (1+sum(s @ weights >= value-1e-10*max(1.,abs(value),abs(s@weights))
                       for s in perms))/50
            self.assertLessEqual(rows[0]["p_lower"], p)
            self.assertGreaterEqual(rows[0]["p_upper"], p)

    def test_paired_uses_donor_contrasts(self):
        x = np.array([[100,2],[101,4],[200,5],[203,6],[300,6],[302,9]],float)
        y = np.array([0,1]*3)
        blocks = np.repeat(np.arange(3),2)
        a = feature_scores(x,y,blocks)
        shifted = x + np.repeat([1000,-800,400],2)[:,None]
        np.testing.assert_allclose(a, feature_scores(shifted,y,blocks))
        rng = np.random.default_rng(1)
        for _ in range(20):
            p = permute_labels(y,rng,blocks)
            self.assertTrue(all(sum(p[blocks==b])==1 for b in range(3)))

    def test_bad_designs(self):
        with self.assertRaises(ValueError):
            AssignmentModel({"a":["x"],"b":["x"]})
        with self.assertRaises(ValueError):
            feature_scores([[1],[2],[3],[4]],[0,0,1,1],["a","a","b","b"])
        with self.assertRaises(ValueError):
            feature_scores([[1],[np.nan],[3],[4]],[0,0,1,1])

    def test_pinning_narrows_and_priority_is_minimax(self):
        model = AssignmentModel({"a":["x","z"],"b":["y","q"]})
        b = model.bounds([10,2],["x","y"])
        for g in model.groups:
            for m in model.candidates[g]:
                pinned = model.pin(g,m).bounds([10,2],["x","y"])
                self.assertGreaterEqual(pinned.lower,b.lower-1e-12)
                self.assertLessEqual(pinned.upper,b.upper+1e-12)
        priorities = model.priorities([10,2],["x","y"])
        self.assertEqual(priorities[0]["group"],"a")
        self.assertAlmostEqual(priorities[0]["guaranteed_width_reduction"],5.)

    def test_unique_mapping_collapses_interval(self):
        model=AssignmentModel({"a":["x"],"b":["y"]})
        x=np.random.default_rng(9).normal(size=(12,2))
        row=pathway_test(model,x,[0]*6+[1]*6,{"p":["x"]},39)[0][0]
        self.assertAlmostEqual(row["score_lower"],row["score_upper"])
        self.assertEqual(row["p_lower"],row["p_upper"])

    def test_holm(self):
        np.testing.assert_allclose(holm([.01,.04,.03]),[.03,.06,.06])

    def test_unrestricted_outside_candidates_remove_robust_evidence(self):
        model=AssignmentModel({"a":["x","outside_a"],"b":["y","outside_b"]})
        x=np.random.default_rng(31).normal(size=(12,2))
        x[6:]+=8
        row=pathway_test(model,x,[0]*6+[1]*6,{"p":["x","y"]},39)[0][0]
        self.assertEqual(row["score_lower"],0.)
        self.assertEqual(row["p_upper"],1.)
        self.assertEqual(row["status"],"unresolved")


if __name__ == "__main__":
    unittest.main()
