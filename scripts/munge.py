"""Explicit schema harmonisation; no guessed allele orientation or sample size."""
import argparse, json, pathlib, re, zipfile, contextlib
import numpy as np
import pandas as pd
from scipy.special import ndtri
from data import digest
BASE=pathlib.Path('data'); OUT=BASE/'munged'

def read_table(path, **kwargs):
    # Raw input must be a single plain-text or gzip-compressed whitespace table.
    return pd.read_csv(path,sep=r'\s+',compression='infer',**kwargs)

@contextlib.contextmanager
def open_table(path, **kwargs):
    path=pathlib.Path(path)
    if path.suffix=='.zip':
        with zipfile.ZipFile(path) as z:
            names=[n for n in z.namelist() if not n.endswith('/') and '__MACOSX/' not in n and not pathlib.PurePosixPath(n).name.startswith('.')]
            if len(names)!=1: raise ValueError(f'Expected one data table: {names}')
            with z.open(names[0]) as f:
                yield pd.read_csv(f,sep=r'\s+',**kwargs)
    else:
        yield read_table(path,**kwargs)
def numeric(x): return pd.to_numeric(x,errors='coerce')
def get_z(d,c):
    if c.get('z'): return numeric(d[c['z']])
    if c.get('beta'): effect=numeric(d[c['beta']])
    elif c.get('or'):
        odds=numeric(d[c['or']]); effect=np.log(odds.where(odds>0))
    else: raise ValueError('Specify signed Z or BETA/OR')
    if c.get('se'):
        if c.get('or') and not c.get('beta'): raise ValueError('For OR with SE, first convert to log-OR BETA and verify SE scale; or use P')
        se=numeric(d[c['se']]); return effect/se.where(se>0)
    if c.get('p'):
        p=numeric(d[c['p']]); return -ndtri(p.where((p>0)&(p<=1))/2)*np.sign(effect)
    raise ValueError('Need SE or P for signed effect')
def get_n(d,t):
    c=t['columns']; mode=t['n_mode']
    if mode not in ('total','effective','total_to_effective','factor_effective'): raise ValueError(f'Review N convention: {t["id"]}')
    if c.get('n') and t.get('n_constant') is not None: raise ValueError('Select either SNP-specific N or constant N, not both')
    if c.get('n'): n=numeric(d[c['n']])
    elif t.get('n_constant') is not None: n=pd.Series(float(t['n_constant']),index=d.index)
    else: raise ValueError('Missing N')
    if mode=='total_to_effective':
        v=t.get('case_fraction');
        if v is None or not 0<v<1: raise ValueError('Case fraction required')
        n=n*4*v*(1-v)
    return n

def harmonize(d,t,hm,qc):
    c=t['columns']; snp=d[c['snp']].astype(str); a1=d[c['a1']].astype(str).str.upper(); a2=d[c['a2']].astype(str).str.upper()
    z=get_z(d,c)*t['sign']; n=get_n(d,t)
    keep=snp.str.fullmatch(r'rs\d+') & a1.isin(list('ACGT')) & a2.isin(list('ACGT')) & (a1!=a2) & np.isfinite(z) & np.isfinite(n) & (n>0)
    if c.get('p'):
        p=numeric(d[c['p']]); keep &= (p>=0)&(p<=1) # zero P acceptable only when valid signed Z or BETA/SE exists
    if c.get('info'): keep &= numeric(d[c['info']]).between(qc['info_min'],1.1)
    elif not t.get('allow_missing_info'): raise ValueError('INFO unavailable; document upstream QC and explicitly allow omission')
    if c.get('eaf'): keep &= numeric(d[c['eaf']]).between(qc['maf_min'],1-qc['maf_min'])
    elif not t.get('allow_missing_eaf'): raise ValueError('EAF unavailable; document upstream QC and explicitly allow omission')
    if c.get('chr'):
        chrom=pd.to_numeric(d[c['chr']].astype(str).str.replace(r'^chr','',regex=True,case=False),errors='coerce'); keep &= chrom.between(1,22)
    k=pd.DataFrame({'SNP':snp[keep],'A1':a1[keep],'A2':a2[keep],'N':n[keep],'Z':z[keep]}).merge(hm,on='SNP',how='inner',validate='many_to_one')
    a,b,r,s=[k[v] for v in ['A1','A2','REF1','REF2']]
    ca=a.str.translate(str.maketrans('ACGT','TGCA')); cb=b.str.translate(str.maketrans('ACGT','TGCA'))
    direct=((a==r)&(b==s))|((ca==r)&(cb==s)); reverse=((a==s)&(b==r))|((ca==s)&(cb==r))
    k=k.loc[direct ^ reverse].copy(); k['Z']=k['Z']*np.where(reverse.loc[k.index],-1,1); k['A1']=k['REF1']; k['A2']=k['REF2']
    return k[['SNP','A1','A2','N','Z']]

def main():
    p=argparse.ArgumentParser(); p.add_argument('--config',default='config/traits.json'); p.add_argument('--inspect',action='store_true'); a=p.parse_args()
    conf=json.load(open(a.config)); qc=conf['qc']; traits=[t for t in conf['traits'] if t['enabled']]
    if a.inspect:
        for t in traits:
            path=pathlib.Path(t['file']); print(t['id'],path)
            if path.is_file():
                with open_table(path,nrows=3) as d: print(d.to_string(index=False))
            else: print('NOT DOWNLOADED')
        return
    hm=read_table(BASE/'reference/w_hm3.snplist',dtype=str).rename(columns={'A1':'REF1','A2':'REF2'})[['SNP','REF1','REF2']]
    hm=hm.loc[~hm.SNP.duplicated(keep=False)].copy(); hm=hm.loc[~(hm.REF1+hm.REF2).isin(['AT','TA','CG','GC'])]
    OUT.mkdir(parents=True,exist_ok=True); records=[]
    lock={x['trait']:x for x in json.load(open(BASE/'download-lock.json'))}
    for t in traits:
        if not t['approved'] or t['ancestry']!='EUR' or t['genome_build']=='REVIEW' or t['sign'] not in [-1,1]: raise ValueError(f'Unapproved metadata: {t["id"]}')
        if digest(t['file'])!=lock[t['id']]['sha256']: raise ValueError('Raw input changed after download')
        c=t['columns']; cols=list(set(v for v in c.values() if v)); count=0; chunks=[]
        with open_table(t['file'],usecols=cols,chunksize=400000,dtype=str) as reader:
            for d in reader:
                count+=len(d); chunks.append(harmonize(d,t,hm,qc))
        k=pd.concat(chunks,ignore_index=True); matched=len(k); k=k.loc[~k.SNP.duplicated(keep=False)].copy()
        # Remove variants with unusually low N relative to the robust upper tail.
        n90=k.N.quantile(.9); k=k.loc[k.N>=n90/1.5].copy()
        if len(k)<qc['min_snps']: raise ValueError(f'{t["id"]}: only {len(k)} usable SNPs')
        k.to_csv(OUT/f'{t["id"]}.sumstats.gz',sep='\t',index=False,compression='gzip')
        records.append(dict(trait=t['id'],raw_rows=count,hm3_matched_before_duplicates=matched,final_snps=len(k),N_median=k.N.median(),N_min=k.N.min(),N_max=k.N.max(),mean_chisq=np.mean(k.Z**2),info_available=bool(c.get('info')),eaf_available=bool(c.get('eaf')),n_mode=t['n_mode']))
        pd.DataFrame(records).to_csv(OUT/'qc.tsv',sep='\t',index=False)
if __name__=='__main__': main()
