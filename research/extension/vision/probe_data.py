"""Get fixed NCT samples by archive range. Check ZIP CRCs and preserve aggregate digests."""
from pathlib import Path
import requests, zipfile, time, hashlib, io, zlib, struct, concurrent.futures
import numpy as np
from PIL import Image
import cv2
cv2.setNumThreads(1)
home=Path(__file__).resolve().parent
cache=home/'cache'
cache.mkdir(exist_ok=True)
size=11690284003
url="https://zenodo.org/records/1214456/files/NCT-CRC-HE-100K.zip"
classes=['BACK','NORM','DEB','TUM','ADI','MUC','MUS','STR','LYM']
def get(a,b):
    name=cache/f'nct-{a}-{b}.bin'
    if not name.exists():
        for i in range(6):
            try:
                resp=requests.get(url,headers={'Range':f'bytes={a}-{b-1}'},timeout=90)
                assert resp.status_code==206 and resp.headers['Content-Range']==f'bytes {a}-{b-1}/{size}'
                assert len(resp.content)==b-a
                name.write_bytes(resp.content)
                break
            except Exception as e:
                print(a,'retry',i,str(e)[:70],flush=True);time.sleep(i*3+1)
    return name.read_bytes()
def sample():
    tail=get(size-1000,size)
    pos=tail.index(b'PK\x06\x06')
    start=struct.unpack('<Q',tail[pos+48:pos+56])[0]
    print('NCT zip start',start,flush=True)
    with zipfile.ZipFile(io.BytesIO(get(start,size))) as z:
        info=z.infolist()
        assert len(info)==100010
        def group(k):
            a=[i for i,f in enumerate(info) if f.filename.endswith('.tif') and f.filename.split('/')[1]==k]
            first=int(np.random.default_rng(12085+classes.index(k)).integers(0,len(a)-95))
            files=[info[j] for j in a[first:first+96]]
            offset=start+files[0].header_offset
            stop=start+info[a[first+95]+1].header_offset if a[first+95]+1<len(info) else start
            assert stop-offset<24000000
            buf=get(offset,stop)
            x=[]
            for f in files:
                head=start+f.header_offset-offset
                assert buf[head:head+4]==b'PK\x03\x04'
                n,m=struct.unpack('<HH',buf[head+26:head+30])
                p=head+n+m+30
                b=buf[p:p+f.compress_size]
                if f.compress_type==8:b=zlib.decompress(b,-15)
                assert len(b)==f.file_size and zlib.crc32(b)==f.CRC
                x.append(np.asarray(Image.open(io.BytesIO(b)).convert('RGB')))
            print('read',k,len(x),flush=True)
            return x
        with concurrent.futures.ThreadPoolExecutor(4) as pool:
            train=np.concatenate(list(pool.map(group,classes)))
    with zipfile.ZipFile(cache/'CRC-VAL-HE-7K.zip') as z:
        valid=[]
        for i,k in enumerate(classes):
            paths=sorted(n for n in z.namelist() if n.endswith('.tif') and n.split('/')[1]==k)
            names=np.random.default_rng(12095+i).choice(paths,50,replace=False)
            valid.extend([np.asarray(Image.open(io.BytesIO(z.read(n))).convert('RGB')) for n in names])
        valid=np.stack(valid)
    htr={hashlib.sha256(a).hexdigest() for a in train}
    hva={hashlib.sha256(a).hexdigest() for a in valid}
    assert not htr&hva
    print('Unique training and validation patches',len(htr),len(hva),flush=True)
    np.savez(cache/'probes.npz',train=train,test=valid)
    (home/'results'/'image_checksums.txt').write_text('\n'.join(hashlib.sha256(x).hexdigest() for x in [train,valid]))
if __name__=='__main__':sample()
