"""Create isolated LDSC analyses; identical 8-trait and 11-trait common sets."""
from pathlib import Path
import argparse,json,subprocess,sys
import pandas as pd
P=['O','C','E','A','N']; Y=['ASD_early','ASD_late']; B=P+['ASD']+Y; X=P+Y+['ADHD','INT','IQ','EA']; D=[('DEP' if i=='INT' else i) for i in X]
RUNS={'baseline8':B,'baseline8_common':B,'baseline7':P+Y,'baseline7_common':P+Y,'pairwise':X,'common':X,'depression':D}

def common_set(ids):
    common=None
    for t in ids:
        s=pd.read_csv(f'data/munged/{t}.sumstats.gz',sep=r'\s+',usecols=['SNP']).SNP
        assert s.is_unique
        common=set(s) if common is None else common.intersection(s)
    print('Common SNPs:',len(common)); return common

def link(src,dst):
    if dst.is_symlink():
        if dst.resolve()!=src.resolve(): raise ValueError(dst)
    elif dst.exists(): raise ValueError(f'Existing regular file: {dst}')
    else: dst.symlink_to(src.resolve(strict=True))

def main():
    p=argparse.ArgumentParser(); p.add_argument('--runs',nargs='*',choices=RUNS,default=list(RUNS)); a=p.parse_args()
    conf=json.load(open('data/traits.prepared.json')); traits={t['id']:t for t in conf['traits']}; root=Path.cwd(); common={}
    for name in a.runs:
        ids=RUNS[name]; dest=root/'runs'/name; (dest/'data/munged').mkdir(parents=True,exist_ok=True); (dest/'results/main').mkdir(parents=True,exist_ok=True); (dest/'config').mkdir(exist_ok=True)
        link(root/'data/reference',dest/'data/reference'); (dest/'config/traits.json').write_text(json.dumps(dict(traits=[traits[i] for i in ids],qc=conf['qc']),indent=2))
        use_common=name in ('baseline8_common','baseline7_common','common')
        if use_common:
            key='extended' if name=='common' else 'baseline'
            if key not in common: common[key]=common_set(X if key=='extended' else B)
            s=common[key]; (dest/'data/common_snps.txt').write_text('\n'.join(sorted(s))+'\n')
        for t in ids:
            src=root/f'data/munged/{t}.sumstats.gz'; dst=dest/f'data/munged/{t}.sumstats.gz'
            if use_common:
                d=pd.read_csv(src,sep=r'\s+'); d=d[d.SNP.isin(s)].sort_values('SNP'); assert len(d)==len(s); d.to_csv(dst,sep='\t',index=False,compression='gzip')
            else: link(src,dst)
        with (dest/'results/main/run.log').open('w') as log:
            subprocess.run(['Rscript',str(root/'scripts/ldsc.R'),'config/traits.json','main'],cwd=dest,stdout=log,stderr=subprocess.STDOUT,check=True)
        print('PASS LDSC',name,flush=True)
if __name__=='__main__': main()
