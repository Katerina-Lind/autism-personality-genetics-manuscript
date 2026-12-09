#!/usr/bin/env python3
"""Exploratory extension of v1.0.0. Run from repository root, beside inference.py.
All contrasts are functions of one S,V per specification. No LDSC recomputation.
R2 values are fractions, not percentage points. Existing results are not overwritten.
"""
import argparse
import hashlib
import json
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
from inference import Covariance, regress, check, adjust, nested, final, P, Y

MODELS = ('M0', 'M2', 'M4', 'M6')
OUTCOMES = ('Early', 'Late', 'Late_minus_early')


def models(c):
    psych = ['ADHD', 'INT' if 'INT' in c.ids else 'DEP']
    cog = ['IQ', 'EA']
    return {'M0': P, 'M2': P + psych, 'M4': P + cog, 'M6': P + psych + cog}


def compute(c):
    specs = models(c)
    for p in specs.values():
        check(c, p)
    keys = []
    def add_keys(family, model, term, outcomes=OUTCOMES):
        keys.extend((family, model, term, y) for y in outcomes)
    for j in P:
        add_keys('rg', 'Bivariate', j)
    for m in MODELS:
        for j in P:
            add_keys('beta', m, j)
            add_keys('unique_r2', m, j)
        add_keys('total_r2', m, 'R2')
    for m in MODELS[1:]:
        for j in P:
            add_keys('beta_change', m+'-M0', j)
    # E-first ordering makes E-versus-other contrasts directly readable.
    trait_pairs = list(combinations(['E', 'O', 'C', 'A', 'N'], 2))
    for j,k in trait_pairs:
        add_keys('unique_differentiation', 'M6', j+'-'+k, ('Late_minus_early',))
    def fn(x):
        R = c.corr(x)
        betas, totals, unique = {}, {}, {}
        vals = []
        def append(a):
            a = np.asarray(a)
            vals.extend([a[0], a[1], a[1]-a[0]])
        for j in P:
            append(R.loc[j, Y].to_numpy())
        for m,p in specs.items():
            b,r = regress(R,p)
            betas[m] = b[:len(P)]
            totals[m] = r
            u = np.array([r-regress(R,[k for k in p if k != j])[1] for j in P])
            # Independent algebraic identity for the drop-one R2 at every evaluation.
            inv = np.linalg.inv(R.loc[p,p].to_numpy())
            np.testing.assert_allclose(u, b[:len(P)]**2 / np.diag(inv)[:len(P),None], atol=1e-10, rtol=1e-7)
            unique[m] = u
            for i in range(len(P)):
                append(betas[m][i]); append(u[i])
            append(r)
        for m in MODELS[1:]:
            for i in range(len(P)):
                append(betas[m][i] - betas['M0'][i])
        d = unique['M6'][:,1] - unique['M6'][:,0]
        for j,k in trait_pairs:
            vals.append(d[P.index(j)]-d[P.index(k)])
        return np.asarray(vals)
    est,se,W,J = c.delta(fn)
    assert len(keys) == len(est) and len(set(keys)) == len(keys)
    assert np.isfinite(est).all() and np.isfinite(se).all()
    t = pd.DataFrame(keys, columns=['family','model','term','outcome'])
    t['estimate'],t['SE'] = est,se
    t['CI_low'],t['CI_high'] = est-1.96*se,est+1.96*se
    t['P'] = np.nan
    t['P_Holm'] = np.nan
    t['test_family'] = ''
    contrast = t.outcome.eq('Late_minus_early')
    # No test of a squared coefficient (unique R2) against zero within one outcome.
    families = {
        'rg_between': t.family.eq('rg') & contrast,
        'beta_between': t.family.eq('beta') & contrast,
        'beta_change_within': t.family.eq('beta_change') & ~contrast,
        'beta_change_between': t.family.eq('beta_change') & contrast,
        'unique_between': t.family.eq('unique_r2') & contrast,
        'unique_pairwise_between': t.family.eq('unique_differentiation'),
    }
    counts = dict(zip(families, [5,20,30,15,20,10]))
    for name,k in families.items():
        assert k.sum() == counts[name] and (t.loc[k,'SE']>0).all(), name
        t.loc[k,'P'] = 2*norm.sf(abs(t.loc[k,'estimate']/t.loc[k,'SE']))
        t.loc[k,'P_Holm'] = adjust(t.loc[k,'P'])
        t.loc[k,'test_family'] = name
    # Validate against the v1.0.0 implementations (point estimates AND SEs).
    old_total,old_inc,old_beta,_ = nested(c)
    old_final,_,_,_ = final(c)
    def compare(a,b,keys,label):
        z = a.merge(b,on=keys,suffixes=('_new','_old'),validate='one_to_one')
        assert len(z)==len(a)==len(b), label
        for col in ['estimate','SE','CI_low','CI_high']:
            np.testing.assert_allclose(z[col+'_new'],z[col+'_old'],rtol=2e-5,atol=1e-7,err_msg=label+': '+col)
        return len(z)
    beta=t[t.family.eq('beta')]
    unique=t[t.family.eq('unique_r2')]
    a=old_final[old_final.statistic.str.startswith('Unique:')].copy()
    a['term']=a.statistic.str.split(':').str[1]
    validation={
        'beta_rows':compare(beta,old_beta,['model','term','outcome'],'nested beta'),
        'unique_M6_rows':compare(unique[unique.model.eq('M6')],a,['term','outcome'],'final unique'),
        'total_r2_rows':compare(t[t.family.eq('total_r2')],old_total[old_total.model.isin(MODELS)],['model','term','outcome'],'nested R2'),
    }
    return t,W,J,validation


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--matrix-dir',type=Path,required=True,help='Directory containing S.csv and V.csv')
    parser.add_argument('--spec',choices=['pairwise','common','depression'],required=True)
    parser.add_argument('--out',type=Path,default=Path('output/expanded_v1_1'))
    parser.add_argument('--reference',type=Path,help='Optional existing *_coefficients.tsv to verify numerical reproduction')
    args=parser.parse_args()
    dest=args.out/args.spec
    if dest.exists(): raise FileExistsError(f'{dest} exists; choose a new --out directory')
    c=Covariance.load(args.matrix_dir)
    assert ('DEP' in c.ids if args.spec=='depression' else 'INT' in c.ids), 'Specification does not match psychiatric trait'
    t,W,J,validation=compute(c)
    if args.reference:
        old=pd.read_csv(args.reference,sep='\t')
        old=old[old.term.isin(P)&old.model.isin(MODELS)]
        a=t[t.family.eq('beta')].merge(old,on=['model','term','outcome'],suffixes=('_new','_old'),validate='one_to_one')
        assert len(a)==60==len(old), 'Reference row mismatch'
        for col in ['estimate','SE','CI_low','CI_high']:
            np.testing.assert_allclose(a[col+'_new'],a[col+'_old'],rtol=2e-5,atol=1e-7,err_msg='Saved coefficient reference: '+col)
        validation['saved_reference_rows']=len(a)
    dest.mkdir(parents=True,exist_ok=False)
    files={'rg':'bivariate_correlations','beta':'personality_coefficients','beta_change':'cross_model_contrasts','unique_r2':'trait_unique_r2','unique_differentiation':'trait_differentiation_contrasts','total_r2':'total_r2'}
    for fam,name in files.items():
        t[t.family.eq(fam)].to_csv(dest/(name+'.tsv'),sep='\t',index=False,na_rep='NA')
    t[t.family.eq('unique_r2')&t.outcome.eq('Late_minus_early')].to_csv(dest/'trait_unique_r2_contrasts.tsv',sep='\t',index=False,na_rep='NA')
    t.to_csv(dest/'all_estimates.tsv',sep='\t',index=False,na_rep='NA')
    np.savez_compressed(dest/'joint_inference.npz',W=W,J=J,labels=t[['family','model','term','outcome']].astype(str).agg(':'.join,axis=1).to_numpy(dtype=str))
    manifest=dict(spec=args.spec,matrix_dir=str(args.matrix_dir.resolve()),traits=c.ids,validation=validation,
        matrix_sha256={f:hashlib.sha256((args.matrix_dir/f).read_bytes()).hexdigest() for f in ['S.csv','V.csv']},
        test_families=t[t.test_family.ne('')].groupby('test_family').size().to_dict(),r2_unit='fraction',
        inference='centred finite-difference full-covariance delta method; pointwise normal CI; Holm within each listed family and specification')
    (dest/'validation.json').write_text(json.dumps(manifest,indent=2)+'\n')
    print(json.dumps(manifest,indent=2))
    print('\n=== Unique R2, percentage points ===')
    u=t[t.family.eq('unique_r2')].pivot(index=['model','term'],columns='outcome',values='estimate')*100
    print(u.round(3).to_string())
    print('\n=== Cross-model coefficient changes: Holm P < .05 ===')
    print(t[t.family.eq('beta_change')&t.P_Holm.lt(.05)].to_string(index=False))
    print('\n=== All M6 pairwise comparisons of unique R2 differentiation ===')
    print(t[t.family.eq('unique_differentiation')].to_string(index=False))
    print(f'\nPASS: {dest}')

if __name__=='__main__': main()
