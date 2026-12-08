import unittest
from pathlib import Path
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]

class ChemicalAuditTests(unittest.TestCase):
 @unittest.skipUnless((ROOT/'data/reference/standard_crosswalk.csv').exists(),'Public benchmark inputs not installed')
 def test_d_arabitol_cannot_be_validated_as_l_arabitol(self):
  cross=pd.read_csv(ROOT/'data/reference/standard_crosswalk.csv')
  row=cross[(cross.assay=='ST001637_AN002676')&(cross.name=='Arabitol')].iloc[0]
  self.assertFalse(bool(row.retained))
  self.assertEqual(row.reason,'structure_conflict')
  self.assertEqual(row.source_inchikey,'HEBKCHPVOIAQTA-QWWZWVQMSA-N')
  reference=pd.read_csv(ROOT/'data/standards_neg/reference_identities.csv')
  self.assertNotIn('Arabitol',set(reference.group))

if __name__=='__main__':unittest.main()
