from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import numpy as np,pandas as pd
from inference import Covariance, P, Y, baseline, adjust
from expand_personality import compute
from check_results import validate

def toy(ids):
    rng=np.random.default_rng(71);n=len(ids);z=rng.normal(size=(n,18));S=(z@z.T/18+np.eye(n))*.1;labels=[f'{i}:{j}' for k,j in enumerate(ids) for i in ids[k:]];V=np.eye(len(labels))*1e-7
    return Covariance(pd.DataFrame(S,index=ids,columns=ids),pd.DataFrame(V,index=labels,columns=labels))

def test_primary():
    t,j=baseline(toy(P+Y));assert len(t)==18 and len(j)==1;assert np.allclose(adjust([.01,.03,.04]),[.03,.06,.06])

def test_expansion():
    for h in ['INT','DEP']:
        t,W,J,v=compute(toy(P+Y+['ADHD',h,'IQ','EA']));assert len(t[t.test_family!=''])==100;assert v=={'beta_rows':60,'unique_M6_rows':15,'total_r2_rows':12};assert W.shape==(len(t),len(t))

def test_archived_results(): validate()
