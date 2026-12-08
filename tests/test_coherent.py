import itertools,unittest
import numpy as np
from metabobound import IonAssignmentModel,AssignmentModel,pathway_test
from metabobound.core import feature_scores,permute_labels

class CoherentTests(unittest.TestCase):
 def test_signed_extrema_ion_exhaustive(self):
  model=IonAssignmentModel({'a':['x','y'],'b':['x','z'],'c':['x','y']},normalize_multiplicity=True)
  paths={'p':{'x','y'}}
  rng=np.random.default_rng(33);scores=rng.normal(size=(50,3))
  lo,hi=model.extrema_many(scores,paths)
  for i,s in enumerate(scores):
   values=[]
   for a in itertools.product(*(model.candidates[g] for g in model.groups)):
    values.append(sum(v/model.reference_degrees[m] for v,m in zip(s,a) if m in paths['p'])/2)
   self.assertAlmostEqual(lo[i,0],min(values));self.assertAlmostEqual(hi[i,0],max(values))

 def test_coherent_p_enclosure_and_old_ordering(self):
  for cls in [AssignmentModel,IonAssignmentModel]:
   model=cls({'a':['x','y'],'b':['y','z'],'c':['x','q']})
   x=np.random.default_rng(31).normal(size=(12,3));y=np.array([0]*6+[1]*6)
   row=pathway_test(model,x,y,{'p':{'x','y'}},199,4)[0][0]
   self.assertLessEqual(row['p_lower_separate'],row['p_lower'])
   self.assertLessEqual(row['p_upper'],row['p_upper_separate'])
   rng=np.random.default_rng(4);obs=feature_scores(x,y)
   perms=np.array([feature_scores(x,permute_labels(y,rng)) for _ in range(199)])
   for assignment in itertools.product(*(model.candidates[g] for g in model.groups)):
    if cls is AssignmentModel and len(set(assignment))!=3:continue
    weights=np.array([m in {'x','y'} for m in assignment])/2
    p=(1+np.sum((perms-obs)@weights>=0))/200
    self.assertLessEqual(row['p_lower'],p);self.assertGreaterEqual(row['p_upper'],p)

 def test_frozen_degree_and_pinning(self):
  model=IonAssignmentModel({'a':['x','y'],'b':['x','z']},normalize_multiplicity=True)
  pinned=model.pin('a','y')
  self.assertEqual(pinned.reference_degrees['x'],2)
  self.assertEqual(pinned.normalize_multiplicity,True)
  b=model.bounds([10,3],['x']);p=pinned.bounds([10,3],['x'])
  self.assertGreaterEqual(p.lower,b.lower);self.assertLessEqual(p.upper,b.upper)

 def test_strata_preserve_counts(self):
  y=np.array([0,0,1,0,1,1]);strata=np.array(['a']*3+['b']*3)
  rng=np.random.default_rng(2)
  for _ in range(20):
   perm=permute_labels(y,rng,strata=strata)
   for s in ['a','b']:self.assertEqual(sum(perm[strata==s]),sum(y[strata==s]))

 def test_invalid_frozen_degrees(self):
  c={'a':['x'],'b':['x']}
  for degrees in [{},{'x':0},{'x':float('nan')},{'x':1}]:
   with self.assertRaises(ValueError):IonAssignmentModel(c,normalize_multiplicity=True,reference_degrees=degrees)

 def test_missing_strata_rejected_before_randomization(self):
  model=IonAssignmentModel({'a':['x']})
  x=np.arange(6.)[:,None];y=[0,0,0,1,1,1]
  with self.assertRaises(ValueError):pathway_test(model,x,y,{'p':['x']},9,strata=[1,1,np.nan,2,2,2])
  with self.assertRaises(ValueError):pathway_test(model,x,y,{'p':['x']},9,
           blocks=['a','b','c','a','b','c'],strata=[1]*6)

if __name__=='__main__':unittest.main()
