"""Acquire pinned releases; local copies are preferred, no redistribution of GWAS."""
import argparse, json, os, shutil, gzip
from pathlib import Path
import numpy as np
import pandas as pd
from data import fetch, digest, get
from munge import open_table

def atomic_json(p,obj):
    p.parent.mkdir(parents=True,exist_ok=True); tmp=p.with_suffix('.tmp'); tmp.write_text(json.dumps(obj,indent=2)+'\n'); tmp.replace(p)

def main():
    p=argparse.ArgumentParser(); p.add_argument('--local',type=Path); p.add_argument('--download',action='store_true'); a=p.parse_args()
    conf=json.load(open('config/traits.json')); lock=[]; missing=[]
    for t in conf['traits']:
        path=Path(t['file']); path.parent.mkdir(parents=True,exist_ok=True); name=t.get('original_filename',path.name)
        if not path.exists() and a.local:
            candidates=[a.local/name,a.local/path.name,a.local/path.relative_to('data/raw')]
            src=next((x for x in candidates if x.is_file()),None)
            if src: path.symlink_to(src.resolve())
        url=t.get('url'); md5=None; size=None
        if not path.exists() and a.download:
            if t['id']=='ADHD':
                j=get('https://api.figshare.com/v2/articles/22564390/versions/1')
                matches=[f for f in j['files'] if f['name']==name]
                if len(matches)==1:
                    f=matches[0]; url=f['download_url']; md5=f.get('computed_md5'); size=f.get('size')
            if url: fetch(url,path,size=size,md5=md5)
        if not path.is_file(): missing.append(f'{t["id"]}: {path} ({name})'); continue
        sha=digest(path)
        if t.get('sha256') and sha!=t['sha256']: raise ValueError(f'{path}: SHA256 mismatch {sha}; obtain exact release; never silently replace')
        if t['id']=='ADHD':
            prepared=Path('data/prepared/ADHD.tsv.gz'); prepared.parent.mkdir(exist_ok=True)
            tmp=prepared.with_name('ADHD.tmp.gz')
            with gzip.open(tmp,'wt') as f:
                for i,d in enumerate(pd.read_csv(path,sep=r'\s+',chunksize=400000)):
                    n=d.Nca+d.Nco; d['N_effective']=4*d.Nca*d.Nco/n
                    eaf=(d.FRQ_A_38691*d.Nca+d.FRQ_U_186843*d.Nco)/n
                    d['MAF']=np.minimum(eaf,1-eaf); d['Z']=np.log(d.OR)/d.SE
                    d[['SNP','CHR','BP','A1','A2','Z','P','N_effective','INFO','MAF']].to_csv(f,sep='\t',index=False,header=i==0)
            tmp.replace(prepared); t['file']=str(prepared)
        lock.append(dict(trait=t['id'],file=t['file'],original_file=str(path),original_sha256=sha,sha256=digest(t['file']),url=url,bytes=Path(t['file']).stat().st_size,metadata_note=t['metadata_note']))
        print('PASS',t['id'],sha)
    if missing: raise SystemExit('Missing exact inputs:\n'+'\n'.join(missing))
    atomic_json(Path('data/download-lock.json'),lock); atomic_json(Path('data/traits.prepared.json'),conf)
if __name__=='__main__':main()
