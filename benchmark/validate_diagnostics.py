"""Check the extended diagnostic pipeline against completed panel chains."""
import numpy as np
import pandas as pd
from full_table_summary import diagnostic
from summarize import rhat
from paths import ROOT

def main():
    rows=[]
    for tag,n in [('standards_pos',20000),('standards_neg',5000)]:
        traces=[pd.read_csv(ROOT/'results/baselines/BAUM'/tag/f'seed{s}_n{n}/trace.csv').iloc[n//2:] for s in [42,2026]]
        for c in ['n_selected','eta0','sigma2']:
            data=np.array([t[c].to_numpy() for t in traces]);d=diagnostic(data)
            np.testing.assert_allclose(d['rhat'],rhat(data),rtol=1e-10,atol=1e-10)
            rows.append(dict(dataset=tag,variable=c,**d,independent_rhat_agreement=True))
    assert diagnostic(np.zeros((2,100)))['constant']
    pd.DataFrame(rows).to_csv(ROOT/'results/summary/panel_baum_extended_diagnostics.csv',index=False)
    print(pd.DataFrame(rows).to_string(index=False))

if __name__=='__main__':main()
