from pathlib import Path
import hashlib, requests, concurrent.futures, time
BASE=Path(__file__).resolve().parent
cache=BASE/"cache"
cache.mkdir(exist_ok=True)
rev="eb2f3115704b53c8d96de18963d93d5bfc9545e6"
urls={f'https://huggingface.co/TIACentre/TIAToolbox_pretrained_weights/resolve/{rev}/{name}.pth':None for name in ['resnet18-kather100k','hovernet_fast-pannuke']}
urls['https://zenodo.org/records/1214456/files/CRC-VAL-HE-7K.zip']='2fd1651b4f94ebd818ebf90ad2b6ce06'
def fetch(url):
    target=cache/url.split('/')[-1]
    if target.is_file():return
    tmp=target.with_suffix('.part')
    for source in [url,url.replace(rev,'main') if rev in url else url+'?download=1']:
        try:
            sha=hashlib.sha256(); md=hashlib.md5()
            with requests.get(source,stream=True,timeout=(15,90)) as r:
                print(target.name,r.status_code,r.headers.get('Content-Length'),flush=True)
                r.raise_for_status()
                with open(tmp,'wb') as f:
                    for part in r.iter_content(2**20):
                        f.write(part);sha.update(part);md.update(part)
                        if f.tell()%(2**26)==0:print(target.name,f.tell(),flush=True)
            if urls[url]: assert md.hexdigest()==urls[url]
            assert tmp.stat().st_size>10**7
            tmp.replace(target);print(target.name,sha.hexdigest(),flush=True);return
        except Exception as e: print(type(e).__name__,str(e)[:70],flush=True)
    raise RuntimeError(target.name)
if __name__=='__main__':
    with concurrent.futures.ThreadPoolExecutor(3) as pool:list(pool.map(fetch,urls))
