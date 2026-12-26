"""Resumable download of the published validation archive with integrity check."""
import hashlib, requests, time, concurrent.futures
from pathlib import Path
cache=Path(__file__).resolve().parent/'cache'
url='https://zenodo.org/records/1214456/files/CRC-VAL-HE-7K.zip'
size=800276929
dest=cache/'CRC-VAL-HE-7K.zip'
part=cache/'ranges'
part.mkdir(exist_ok=True,parents=True)
unit=8*1024*1024
def get(i):
    a=i*unit
    b=min(a+unit,size)-1
    path=part/str(i)
    if path.exists() and path.stat().st_size==b-a+1:return path
    for n in range(5):
        try:
            q=url if n%2==0 else 'https://zenodo.org/api/records/1214456/files/CRC-VAL-HE-7K.zip/content'
            r=requests.get(q,headers={'Range':f'bytes={a}-{b}'},timeout=(20,70))
            assert r.status_code==206 and r.headers['Content-Range']==f'bytes {a}-{b}/{size}' and len(r.content)==b-a+1,(r.status_code,r.headers.get('Content-Range'))
            path.write_bytes(r.content)
            print(i,len(r.content),flush=True)
            return path
        except Exception as e:
            print('Retry',i,str(e)[:80],flush=True)
            time.sleep(3+4*n)
    raise RuntimeError(i)
if __name__=='__main__' and not dest.exists():
    ids=list(range((size+unit-1)//unit))
    with concurrent.futures.ThreadPoolExecutor(6) as pool:
        paths=list(pool.map(get,ids[::-1]))[::-1]
    h=hashlib.md5()
    with open(part/'full','wb') as f:
        for q in paths:
            data=q.read_bytes();h.update(data);f.write(data)
    assert h.hexdigest()=='2fd1651b4f94ebd818ebf90ad2b6ce06'
    if not dest.exists(): (part/'full').replace(dest)
