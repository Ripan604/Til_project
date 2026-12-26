"""Obtain the prespecified public human workbooks and audit identifier formats."""
import sys,os,json,io,zipfile,hashlib,re,requests
from pathlib import Path
import pandas as pd
U=Path(__file__).resolve().parent
BASE=U.parent
CACHE=U/'cache'
OUT=U/'results'
for o in (OUT,CACHE):o.mkdir(exist_ok=True)
def digest(x):return hashlib.sha256(x).hexdigest()
def clinical():
    expected=json.loads((U/'inputs.json').read_bytes())['sha256']
    for k,h in expected.items():
        if (U/k).exists():assert digest((U/k).read_bytes())==h,k
    d=pd.read_csv(BASE/'paired/cache/manual_paired.csv').sort_values('patient_id').set_index('patient_id')
    assert len(d)==392 and d.index.is_unique and (d.site=='COAD').all()
    return d
books={'Wu':'PMC10238095','TSR22':'PMC8750571','TSR21':'PMC8616493'}
def read(k):
    rec=json.loads((U/(books[k]+'.json')).read_bytes())
    att=next(x for x in rec['attachments'] if x['url'].endswith(('supp1.xlsx','.zip')))
    f=CACHE/att['url'].split('/')[-1]
    if not f.exists():
        r=requests.get(att['url'],timeout=60);r.raise_for_status()
        assert digest(r.content)==att['sha256']
        f.write_bytes(r.content)
    assert digest(f.read_bytes())==att['sha256']
    if k=='Wu':
        s=pd.read_excel(f,sheet_name='Supplementary file 1i',usecols=['id','immunophenotype'])
    else:
        with zipfile.ZipFile(f) as z:
            buf=z.read(next(t for t in z.namelist() if t.endswith(('cohort_scores.xlsx','computed_scores.xlsx'))))
        s=pd.read_excel(io.BytesIO(buf),sheet_name=1,header=3,usecols=['Patient_ID','Stromal_percentage'])
    s.columns=['key','value']
    return s
if __name__=='__main__':
    for k in books:
        d=read(k)
        print(k,len(d),'key lengths',d.key.astype(str).str.len().value_counts().to_dict(),'id pattern',d.key.astype(str).str.fullmatch('TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}(-01)?').sum(), 'duplicate ids',d.key.duplicated().sum())
        print(d.value.value_counts(dropna=False).iloc[:17].to_dict())

