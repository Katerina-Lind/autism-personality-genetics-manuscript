#!/usr/bin/env python3
"""Check distributed estimates, contrast arithmetic, correction families and main Table 2."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm
from inference import adjust
ROOT=Path(__file__).resolve().parents[1]; S=ROOT/'tables/supplementary'; P=['O','C','E','A','N']; specs=['pairwise','common','depression']
def load(n): return pd.read_csv(next(S.glob(f'Table_S{n:02d}_*.tsv')),sep='\t')
def validate():
    e=pd.concat([load(i) for i in range(8,13)],ignore_index=True)
    counts={'rg_between':5,'beta_between':20,'beta_change_within':30,'beta_change_between':15,'unique_between':20,'unique_pairwise_between':10}
    for sp in specs:
        a=e[e.specification==sp]; assert not a.duplicated(['family','model','term','outcome']).any(); assert len(a[a.test_family.notna()])==100
        np.testing.assert_allclose(a.CI_low,a.estimate-1.96*a.SE,atol=1e-10);np.testing.assert_allclose(a.CI_high,a.estimate+1.96*a.SE,atol=1e-10)
        for name,n in counts.items():
            t=a[a.test_family==name];assert len(t)==n; p=2*norm.sf(abs(t.estimate/t.SE));np.testing.assert_allclose(t.P,p,rtol=1e-8,atol=1e-14);np.testing.assert_allclose(t.P_Holm,adjust(p),rtol=1e-8,atol=1e-14)
        for family in ['rg','beta','unique_r2','beta_change']:
            t=a[a.family==family].pivot(index=['model','term'],columns='outcome',values='estimate');np.testing.assert_allclose(t.Late-t.Early,t.Late_minus_early,atol=1e-12)
        b=a[(a.family=='beta')].pivot(index=['term','outcome'],columns='model',values='estimate'); c=a[a.family=='beta_change'].pivot(index=['term','outcome'],columns='model',values='estimate');
        for m in ['M2','M4','M6']:np.testing.assert_allclose(b[m]-b.M0,c[m+'-M0'],atol=1e-12)
        u=a[(a.family=='unique_r2')&(a.model=='M6')].pivot(index='term',columns='outcome',values='estimate').Late_minus_early
        for row in a[a.family=='unique_differentiation'].itertuples():
            j,k=row.term.split('-');np.testing.assert_allclose(row.estimate,u[j]-u[k],atol=1e-12)
        f=load(15);f=f[f.analysis=={'pairwise':'Pairwise','common':'Common','depression':'Depression'}[sp]].pivot(index='statistic',columns='outcome',values='estimate');
        np.testing.assert_allclose(f.loc['Block:All_personality'],f.loc['Block:Personality_without_E']+a[(a.family=='unique_r2')&(a.model=='M6')&(a.term=='E')].set_index('outcome').loc[f.columns,'estimate'],atol=1e-12)
    t=load(13);i=load(14); q=pd.concat([t,i]);q=q[q.specification=='pairwise']; expected=pd.read_csv(ROOT/'tables/main/Table_2.tsv',sep='\t')
    models=[f'M{i}' for i in range(7)]+['Beyond_psych','Beyond_cognition','Beyond_both']
    for idx,m in enumerate(models):
        for col,y in enumerate(['Early','Late','Late_minus_early'],1):
            row=q[(q.model==m)&(q.outcome==y)].iloc[0]; fmt=f'{row.estimate*100:.1f} ({row.CI_low*100:.1f}, {row.CI_high*100:.1f})';assert fmt==expected.iloc[idx,col],(m,y,fmt,expected.iloc[idx,col])
    print('PASS: 300 expanded Holm tests, contrast identities, block decomposition, and all 30 manuscript Table 2 cells')
if __name__=='__main__':validate()
