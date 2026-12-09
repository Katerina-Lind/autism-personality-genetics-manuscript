#!/usr/bin/env python3
"""Rerun the paper's full-precision inference from locally available S/V matrices.
Writes into a NEW build directory, not the distributed result tables.
"""
import argparse, json, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
from inference import Covariance, P, Y, regress, check, baseline, nested, final
from expand_personality import compute

RUNS = ['baseline8','baseline8_common','baseline7','baseline7_common','overall6','pairwise','common','depression']
SPECS = ['pairwise','common','depression']
LABEL = {'pairwise':'Pairwise','common':'Common','depression':'Depression'}

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--runs',type=Path,default=Path('runs')); p.add_argument('--out',type=Path,default=Path('build/recomputed')); p.add_argument('--allow-different-matrices',action='store_true'); a=p.parse_args()
    root=Path(__file__).resolve().parents[1]; paths={x:a.runs/x/'results/main' for x in RUNS}
    # The published overall benchmark is the six-trait submatrix, not an independent LDSC fit.
    parent=paths['baseline8']; ids=P+['ASD']; labels=[f'{i}:{j}' for k,j in enumerate(ids) for i in ids[k:]]
    S=pd.read_csv(parent/'S.csv',index_col=0); V=pd.read_csv(parent/'V.csv',index_col=0)
    matrices={x:Covariance.load(paths[x]) for x in RUNS if x!='overall6'}
    matrices['overall6']=Covariance(S.loc[ids,ids],V.loc[labels,labels])
    for sp in SPECS:
        expected=json.loads((root/'validation'/f'{sp}.json').read_text())['matrix_sha256']; observed={f:hashlib.sha256((paths[sp]/f).read_bytes()).hexdigest() for f in expected}
        if expected!=observed and not a.allow_different_matrices: raise ValueError(f'{sp}: input byte hashes differ from archive; use --allow-different-matrices only after investigation')
    a.out.mkdir(parents=True,exist_ok=False)
    def write(n,d): d.to_csv(a.out/(n+'.tsv'),sep='\t',index=False,na_rep='NA')
    def cat(xs): return pd.concat(xs,ignore_index=True)
    base=[]; joint=[]; diag=[]; qc=[]; rg=[]; tot=[]; inc=[]; extended=[]; extra=[]
    for name in RUNS:
        c=matrices[name]; q=c.qc(); diag.append({'run':name,'min_R_eigenvalue':np.linalg.eigvalsh(c.R).min(),'min_V_eigenvalue':np.linalg.eigvalsh(c.V).min(),'min_h2_Z':q.h2_Z.min()})
        # Raw QC logs/counts remain in the distributed historical QC table.
        qc.append(q.assign(specification=name)); rg.append(c.rg_table().assign(specification=name))
        if name in ('baseline7','baseline7_common'):
            b,j=baseline(c); base.append(b.rename(columns={'statistic':'term'}).assign(analysis='pairwise' if name=='baseline7' else 'common_snp')); joint.append(j.assign(analysis=name))
        if name=='overall6':
            check(c,P,['ASD']); est,se,*_=c.delta(lambda x:np.r_[regress(c.corr(x),P,['ASD'])[0].ravel(),regress(c.corr(x),P,['ASD'])[1]])
            write('Table_S06_overall_ASD_regression',pd.DataFrame({'model':'big_five','outcome':'ASD','term':P+['R2'],'estimate':est,'se':se,'ci_low':est-1.96*se,'ci_high':est+1.96*se})); write('Table_S07_overall_ASD_correlations',c.rg_table())
        if name not in SPECS: continue
        n,i,_,_=nested(c); tot.append(n.assign(specification=name));inc.append(i.assign(specification=name)); f,_,_,_=final(c);extra.append(f.assign(analysis=LABEL[name]));tab,W,J,validation=compute(c);extended.append(tab.assign(specification=name)); print(name,validation,flush=True)
    write('Table_S02_LDSC_QC_recomputed_core',cat(qc));write('Table_S03_matrix_diagnostics',pd.DataFrame(diag));write('Table_S04_primary_estimates',cat(base));write('Table_S05_primary_tests',cat(joint))
    x=cat(extended)
    for no,fam,n in [(8,'rg','bivariate_correlations'),(9,'beta','personality_coefficients'),(10,'beta_change','cross_model_contrasts'),(11,'unique_r2','trait_unique_r2'),(12,'unique_differentiation','trait_differentiation_contrasts')]: write(f'Table_S{no:02d}_{n}',x[x.family==fam])
    write('Table_S13_domain_total',cat(tot)); write('Table_S14_domain_increment',cat(inc));f=cat(extra)
    for no,fam,n in [(15,'Block','block'),(16,'Cognitive','cognitive'),(17,'Commonality','commonality'),(18,'Beta','alternative_cognitive_coefficients')]: write(f'Table_S{no:02d}_{n}',f[f.family==fam])
    write('Table_S19_genetic_correlations',cat(rg).loc[lambda x:x.specification.isin(['baseline7','baseline7_common',*SPECS])]); print('PASS: regenerated inference tables in',a.out)
if __name__=='__main__':main()
