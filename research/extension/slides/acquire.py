"""Public slide data for exploratory patch analysis. Cache contents must remain local."""
from pathlib import Path
import hashlib,json,requests,time,pandas as pd,concurrent.futures as cf,re,zipfile,struct,io
BASE=Path(__file__).resolve().parent
CACHE=BASE/'cache'
ROOT=BASE.parents[1]
CACHE.mkdir(exist_ok=True)
SALTZ='https://stonybrookmedicine.app.box.com/index.php?rm=box_download_shared_file&shared_name=ecr7ba8czvqygw90iym0hwpnprrofoas&file_id=f_248047512009'
SIZE=1907934914
def fetch_catalog():
 p=CACHE/'files.json'
 if not p.exists():
  q={"filters":json.dumps({"op":"and","content":[{"op":"in","content":{"field":"cases.project.project_id","value":["TCGA-COAD"]}},{"op":"in","content":{"field":"data_format","value":["SVS"]}}]}),"fields":"file_name,file_size,file_id,md5sum,access","size":4000}
  r=requests.get('https://api.gdc.cancer.gov/files',params=q,timeout=90)
  r.raise_for_status()
  p.write_bytes(r.content)
 obj=json.loads(p.read_bytes())
 assert not obj.get('warnings') and obj['data']['pagination']['total']==len(obj['data']['hits'])
 a=pd.DataFrame(obj['data']['hits'])
 a['slide']=a.file_name.str.split('.').str[0]
 a=a[a.slide.str.contains('-DX')].copy()
 a['patient_id']=a.slide.str[:12]
 assert a.slide.is_unique and a.access.eq('open').all()
 return a
def getrange(u,start,end,sz,attempts=3):
 for i in range(attempts):
  try:
   with requests.get(u,stream=True,timeout=(10,60),headers={'Range':f'bytes={start}-{end}'}) as r:
    assert r.status_code==206 and r.headers.get('Content-Range','').endswith(f'{start}-{end}/{sz}'),(r.status_code,r.headers.get('Content-Range'))
    b=r.content
    assert len(b)==end-start+1
    return b
  except Exception:
   if i==attempts-1:raise
   time.sleep(i+1)
def maparchive():
 out=CACHE/'saltz_coad.zip'
 if not out.exists():
  tail=getrange(SALTZ,SIZE-256,SIZE-1,SIZE)
  eocd=tail.index(b'PK\x05\x06')
  a,b=struct.unpack('<II',tail[eocd+12:eocd+20])
  print('central',a,b,flush=True)
  central=getrange(SALTZ,b,SIZE-1,SIZE)
  p=io.BytesIO(central)
  # Central directory only: absolute offsets adjusted below.
  with zipfile.ZipFile(p) as z:
   files=[f for f in z.infolist() if f.filename.startswith('TIL_maps_after_thres_v1/coad/') and f.filename.endswith('.png')]
   assert len(files)>300
   start=files[0].header_offset+b;end=files[-1].header_offset+b+files[-1].compress_size+255
   print('Reading Saltz archive section',len(files),start,end,end-start+1,flush=True)
   data=getrange(SALTZ,start,end,SIZE)
   with zipfile.ZipFile(CACHE/'current.zip','w') as w:
    for f in files:
     offset=f.header_offset+b-start
     assert data[offset:offset+4]==b'PK\x03\x04'
     nn,ex=struct.unpack('<HH',data[offset+26:offset+30])
     d=offset+30+nn+ex
     raw=data[d:d+f.compress_size]
     import zlib
     png=zlib.decompress(raw,-15) if f.compress_type==8 else raw
     assert len(png)==f.file_size and zlib.crc32(png)==f.CRC
     w.writestr(Path(f.filename).name,png)
   (CACHE/'current.zip').replace(out)
 return out
def subset():
 a=fetch_catalog()
 b=pd.read_csv(ROOT/'paired/cache/manual_paired.csv')
 return a[a.slide.str.endswith('-DX1')&a.patient_id.isin(b.patient_id)].sort_values(['file_size','slide']).reset_index(drop=True)
def svs(i):
 row=subset().iloc[i]
 name=CACHE/(row.slide+'.svs')
 if not name.exists():
  try:
   u='https://api.gdc.cancer.gov/data/'+row.id
   size=int(row.file_size)
   step=4194304
   def chunk(a):
    return getrange(u,a,min(size-1,a+step-1),size,attempts=2)
   first=chunk(0)
   with cf.ThreadPoolExecutor(3) as pool:
    b=first+b''.join(pool.map(chunk,range(step,size,step)))
   assert hashlib.md5(b).hexdigest()==row.md5sum
   name.write_bytes(b)
  except Exception as e:print('slide',i,'download failed:',str(e)[:80],flush=True);return False
 print('slide',i,'verified',name.stat().st_size,flush=True);return True
if __name__=='__main__':
 import sys
 tasks=sys.argv[1:]
 with cf.ThreadPoolExecutor(max_workers=4) as p:
  jobs=[p.submit(maparchive) if t=='maps' else p.submit(svs,int(t)) for t in tasks]
  for job in jobs:job.result()