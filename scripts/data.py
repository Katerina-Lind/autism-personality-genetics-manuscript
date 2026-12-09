"""Discover source files, download explicitly approved files, preserve provenance."""
import argparse, csv, hashlib, json, pathlib, re, subprocess, sys, time
from urllib.request import Request, urlopen
ROOT=pathlib.Path('.')
def get(url):
    for i in range(3):
        try:
            with urlopen(Request(url,headers={'User-Agent':'autism-personality-research/0.1'}),timeout=60) as r: return json.load(r)
        except Exception:
            if i==2: raise
            time.sleep(2**i)
def pages(url):
    while url:
        j=get(url); yield from j['data']; url=j.get('links',{}).get('next')
def osf_files(node):
    seen=set()
    def walk(url):
        if url in seen: return
        seen.add(url)
        for x in pages(url):
            a=x['attributes']; links=x.get('links',{})
            if a.get('kind')=='file':
                yield dict(name=a['name'],path=a.get('materialized_path',a['name']),url=links['download'],size=a.get('size'),md5=(a.get('extra',{}).get('hashes') or {}).get('md5'),file_id=x['id'])
            else:
                rel=x.get('relationships',{}).get('files',{}).get('links',{}).get('related',{})
                u=rel.get('href') if isinstance(rel,dict) else rel
                if u: yield from walk(u)
    def nodes(n):
        yield from walk(f'https://api.osf.io/v2/nodes/{n}/files/')
        for child in pages(f'https://api.osf.io/v2/nodes/{n}/children/'):
            yield from nodes(child['id'])
    yield from nodes(node)
def inventory():
    out=[]; errors=[]
    for source,s in json.load(open('config/sources.json')).items():
        try:
            if s['provider']=='osf': files=list(osf_files(s['id']))
            else:
                u=f"https://api.figshare.com/v2/articles/{s['id']}" + (f"/versions/{s['version']}" if 'version' in s else '')
                j=get(u); files=[dict(name=f['name'],path=f['name'],url=f['download_url'],size=f.get('size'),md5=f.get('computed_md5') or f.get('supplied_md5'),file_id=str(f['id'])) for f in j['files']]
            out.extend(dict(source=source,**f) for f in files)
            print(source,len(files),'files',file=sys.stderr)
        except Exception as e: errors.append(f'{source}: {e}')
    p=ROOT/'data/inventory.tsv'; p.parent.mkdir(exist_ok=True)
    with p.open('w') as f:
        w=csv.DictWriter(f,fieldnames=['source','name','path','url','size','md5','file_id'],delimiter='\t'); w.writeheader(); w.writerows(out)
    if errors: print('\n'.join(errors),file=sys.stderr); return 1
    return 0
def read_config(path):
    return json.load(open(path))
def digest(p,algorithm='sha256'):
    h=hashlib.new(algorithm)
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def fetch(url,p,size=None,md5=None):
    p=pathlib.Path(p); p.parent.mkdir(parents=True,exist_ok=True)
    def good(f): return f.is_file() and f.stat().st_size>0 and (not size or f.stat().st_size==int(size)) and (not md5 or digest(f,'md5')==md5.lower())
    if not good(p):
        tmp=p.with_name(p.name+'.part')
        subprocess.run(['curl','--fail','--location','--retry','4','--retry-delay','3','--continue-at','-','--output',str(tmp),url],check=True)
        if not good(tmp):
            tmp.unlink(missing_ok=True); raise RuntimeError(f'Integrity failure: {p}')
        tmp.replace(p)
    return digest(p)
def download(config):
    conf=read_config(config); inv=ROOT/'data/inventory.tsv'
    rows=list(csv.DictReader(inv.open(),delimiter='\t')) if inv.exists() else []
    lock=[]
    lockpath=ROOT/'data/download-lock.json'
    old_lock={x['trait']:x for x in json.load(lockpath.open())} if lockpath.exists() else {}
    for t in conf['traits']:
        if not t.get('enabled',True): continue
        if not t.get('approved') or not t.get('metadata_note'): raise ValueError(f"Review file, ancestry, allele orientation, N and terms first: {t['id']}")
        p=pathlib.Path(t['file']); url=t.get('url'); m={}
        if t.get('file_id'):
            matches=[r for r in rows if r['source']==t['source'] and r['file_id']==str(t['file_id'])]
            if len(matches)!=1: raise ValueError(f"Unique inventory ID needed: {t['id']}")
            m=matches[0]; url=m['url']
        if url:
            # Never relabel an existing unverified file as a newly selected release.
            previous_path=ROOT/'data/download-lock.json'
            previous={x['trait']:x for x in json.load(previous_path.open())} if previous_path.exists() else {}
            old=previous.get(t['id'],{})
            if p.exists() and not m.get('md5') and (old.get('url')!=url or old.get('sha256')!=digest(p)):
                raise ValueError(f'{p} already exists without matching download provenance; move it aside or explicitly configure as a local input')
            sha=fetch(url,p,m.get('size'),m.get('md5'))
        elif p.is_file(): sha=digest(p)
        else: raise ValueError(f"No selected source or local file: {t['id']}")
        lock.append(dict(trait=t['id'],source=t['source'],file=str(p),url=url,source_file_id=t.get('file_id'),source_md5=m.get('md5'),bytes=p.stat().st_size,sha256=sha,metadata_note=t['metadata_note']))
        old_lock[t['id']]=lock[-1]
        lockpath.parent.mkdir(exist_ok=True)
        tmp=lockpath.with_suffix('.tmp'); tmp.write_text(json.dumps(list(old_lock.values()),indent=2)+'\n'); tmp.replace(lockpath)
    lockpath.write_text(json.dumps(lock,indent=2)+'\n')
def references():
    import gzip, shutil, tarfile
    root=ROOT/'data/reference'; root.mkdir(parents=True,exist_ok=True)
    refs=[('8182036','eur_w_ld_chr.tar.gz','e2f16343c4cfaa76caa7d0c03d26b489'),('7773502','w_hm3.snplist.gz','153ecc2bcfa740afafe656e6a384d769')]
    for record,name,md5 in refs:
        fetch(f'https://zenodo.org/records/{record}/files/{name}?download=1',root/name,md5=md5)
    with tarfile.open(root/refs[0][1]) as tar:
        tar.extractall(root,filter='data')
    with gzip.open(root/refs[1][1],'rb') as f,open(root/'w_hm3.snplist','wb') as o: shutil.copyfileobj(f,o)
    for c in range(1,23):
        for suffix in ['.l2.ldscore.gz','.l2.M_5_50']:
            assert (root/f'eur_w_ld_chr/{c}{suffix}').is_file(),f'Missing LD file {c}{suffix}'
    (root/'checksums.json').write_text(json.dumps({n:digest(root/n) for _,n,_ in refs},indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('command',choices=['discover','download','references']); p.add_argument('--config',default='config/traits.json'); a=p.parse_args()
    if a.command=='discover': sys.exit(inventory())
    elif a.command=='download': download(a.config)
    else: references()
