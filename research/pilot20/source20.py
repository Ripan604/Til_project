"""Public input preparation. Source data and linkages stay in local cache."""
from pathlib import Path
import concurrent.futures as cf, json,hashlib,zipfile,requests,time,os,sys
BASE=Path(__file__).resolve().parent
C=BASE/'cache'; C.mkdir(exist_ok=True)
R=BASE/'results';R.mkdir(exist_ok=True)
ORIG=BASE.parent/'extension'/'slides'/'cache'
ZURL='https://zenodo.org/records/21985179/files/'
def digest(f,alg='sha256'):
    h=hashlib.new(alg)
    with f.open('rb') as fp:
        for b in iter(lambda:fp.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
assert digest(BASE/'PLAN.md')==(BASE/'PLAN.sha256').read_text().strip()
def inputs():
    for key,name,sha in [('maps.zip','TCGA_COAD_tissue_level_map.zip','a09481702053093ae078f415a89300c0aed8527b7144ae3187adcf7bc3dcdd2d'),('tcga_metadata.xlsx','tcga_metadata.xlsx','2f57b10d9ddfa57c68f3042d8e1b1cef52a04d77c72e5fb5ff5842e32c3fbfdd'),('usage_notes.xlsx','usage_notes.xlsx','303450c4bfd92256d63a8a0c4f2afde815db928cfd5a4c94b451315e695dd213')]:
        f=C/key
        if not f.exists():
            old=BASE.parent/'replication/cache'/key
            if old.exists():f.write_bytes(old.read_bytes())
            else:
                res=requests.get(ZURL+name+'?download=1',timeout=160)
                res.raise_for_status();f.write_bytes(res.content)
        assert digest(f)==sha,key
    fp=C/'gdc.json'
    if not fp.exists():
        if (ORIG/'files.json').is_file():fp.write_bytes((ORIG/'files.json').read_bytes())
        else:
            ff={'op':'and','content':[{'op':'in','content':{'field':k,'value':[v]}} for k,v in [('cases.project.project_id','TCGA-COAD'),('data_format','SVS')]]}
            res=requests.get('https://api.gdc.cancer.gov/files',params={'filters':json.dumps(ff),'fields':'file_name,file_size,file_id,md5sum,access','size':4000},timeout=90)
            res.raise_for_status();fp.write_bytes(res.content)
    g=json.loads(fp.read_bytes())['data']
    assert len(g['hits'])==g['pagination']['total']
    with zipfile.ZipFile(C/'maps.zip') as z:
        names={Path(k).stem.lower():k for k in z.namelist() if '/tumor_til_map/' in k and 'MACOSX' not in k and k.endswith('.png')}
    assert len(names)==347
    records=[]
    for ob in g['hits']:
        stem=Path(ob['file_name']).stem.lower()
        if ob['access']=='open' and stem in names and stem[12:23]=='-01z-00-dx1':
            records.append(dict(ob,map=names[stem]))
    records.sort(key=lambda a:(a['file_size'],a['file_name']))
    assert len(records)==len({a['file_name'][:12] for a in records})==347
    items=records[:20]
    selector=hashlib.sha256('\n'.join(x['md5sum'] for x in items).encode()).hexdigest()
    if (BASE/'frame.sha256').exists():assert selector==(BASE/'frame.sha256').read_text().strip()
    else:(BASE/'frame.sha256').write_text(selector+'\n')
    (C/'local_only.json').write_text(json.dumps(items,indent=1))
    return items
def path(i,r):
    old=ORIG/(r['file_name'].split('.')[0]+'.svs')
    return old if old.is_file() else C/f'S{i:02}.svs'
def one(i,r):
    f=path(i,r);n=r['file_size']
    if not f.exists():
        temp=f.with_suffix('.svspart')
        url='https://api.gdc.cancer.gov/data/'+r['id']
        # A repeat attempt resumes at the last complete 1 MiB boundary.
        start=temp.stat().st_size if temp.exists() else 0
        if start>n or start%1048576: start=0
        if start==n and digest(temp,'md5')!=r['md5sum']:start=0
        step=1048576 if start else 4194304
        def part(a):
            end=min(a+step,n)-1
            for attempt in range(5):
                try:
                    with requests.get(url,headers={'Range':f'bytes={a}-{end}','Accept-Encoding':'identity'},stream=True,timeout=(10,65)) as resp:
                        if resp.status_code!=206 or resp.headers.get('Content-Range','').removeprefix('bytes ')!=f'{a}-{end}/{n}':
                            raise ValueError((resp.status_code,resp.headers.get('Content-Range')))
                        b=resp.content
                        assert len(b)==end-a+1
                        return b
                except Exception:
                    if attempt>=4:raise
                    time.sleep(1+attempt)
        with cf.ThreadPoolExecutor(max_workers=5) as pool,temp.open('ab' if start else 'wb') as w:
            for block in pool.map(part,range(start,n,step)):w.write(block)
        assert temp.stat().st_size==n and digest(temp,'md5')==r['md5sum']
        temp.replace(f)
    assert f.stat().st_size==n and digest(f,'md5')==r['md5sum']
    print('verified',i,n,flush=True)
    return f
if __name__=='__main__':
    items=inputs()
    print('selected',len(items),'bytes',sum(x['file_size'] for x in items),'cached',sum(path(i,r).exists() for i,r in enumerate(items,1)),flush=True)
    assert sum(x['file_size'] for x in items)<5_000_000_000
    err=[]
    for i,r in enumerate(items,1):
        try:one(i,r)
        except Exception as e:print('failure',i,type(e).__name__,str(e)[:20],flush=True);err.append(i)
    if err:raise RuntimeError(err)
