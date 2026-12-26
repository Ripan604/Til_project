"""Header-verified acquisition of Petäinen v1, CC BY 4.0. No patient data."""
from manifest import base,digest
import json,requests,zipfile
from collections import Counter
zipurl='https://data.mendeley.com/public-api/zip/37t2d6xmy2/download/1'
metaurl='https://data.mendeley.com/public-api/datasets/37t2d6xmy2?version=1'
def acquire():
    dest=base/'cache/Finnish.zip'
    lock=base/'results/Finnish_source.json'
    if not dest.exists() or not lock.exists():
        r=requests.get(metaurl,timeout=30);r.raise_for_status()
        info=r.json()
        assert info['doi']['id']=='10.17632/37t2d6xmy2.1' and info['data_licence']['short_name']=='CC BY 4.0'
        with requests.get(zipurl,stream=True,timeout=(10,90)) as r:
            r.raise_for_status()
            assert 'application/zip' in r.headers['Content-Type']
            with dest.open('wb') as w:
                for block in r.iter_content(1<<20):
                    w.write(block)
                    assert w.tell()<100_000_000
        with zipfile.ZipFile(dest) as z:
            assert z.testzip() is None
            names=[x for x in z.namelist() if x.lower().endswith(('.jpeg','.jpg'))]
            counts=Counter(x.split('/')[-2] for x in names)
            print(len(names),counts)
            assert len(set(names))==len(names)==2770
            assert set(counts)=={'Other','Stroma','Tumor'}
        obj=dict(doi=info['doi']['id'],license=info['data_licence']['short_name'],release=info['publish_date'],source=zipurl,record=metaurl,sha256=digest(dest),bytes=dest.stat().st_size,counts=counts)
        if not lock.exists():lock.write_text(json.dumps(obj,indent=2))
    assert digest(dest)==json.loads(lock.read_bytes())['sha256']
    return dest
if __name__=='__main__':print(acquire())

