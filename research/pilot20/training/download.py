import requests,time,hashlib
from pathlib import Path
url='https://www.kaggle.com/api/v1/datasets/download/aadimator/lizard-dataset'
def download():
    f=Path("Lizard.zip")
    if not f.exists():
        with requests.get(url,stream=True,timeout=90) as r:
            print(r.status_code, r.headers.get('content-type'),r.headers.get('content-length'),flush=True)
            r.raise_for_status()
            with open('Lizard.part','wb') as fd:
                for i,b in enumerate(r.iter_content(2**20)):
                    fd.write(b)
                    if i%100==0:print(i,flush=True)
        Path('Lizard.part').rename(f)
    h=hashlib.sha256()
    with f.open('rb') as src:
        for block in iter(lambda:src.read(2**20),b''):h.update(block)
    if h.hexdigest()!='8ec75bcdfade3f14a9db6d4c6a40fb43eb77e9ce265608c84579de41347fb97e':
        raise ValueError('The Lizard file differs from the studied archive. Check the Kaggle release version.')
    print('Lizard SHA-256 verified:',h.hexdigest())
if __name__=='__main__':download()
