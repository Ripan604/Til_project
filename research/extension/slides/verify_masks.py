"""Verify original Saltz v1 COAD binary maps against the published table and DX1 IDs."""
from acquire import *
from PIL import Image
import numpy as np
def verify():
 x=pd.read_excel(ROOT/'prognosis/cache/til.xlsx')
 x=x[x.ParticipantBarcode.isin(pd.read_csv(ROOT/'paired/cache/manual_paired.csv').patient_id)]
 assert len(x)==x.ParticipantBarcode.nunique()==392
 z=zipfile.ZipFile(maparchive())
 records=[]
 for _,row in x.iterrows():
  name=row.Slide[:23]+'.png'
  assert name[:12]==row.ParticipantBarcode and name.endswith('-DX1.png')
  if name not in z.namelist(): continue
  raw=z.read(name)
  a=np.array(Image.open(io.BytesIO(raw)).convert('RGB'))
  positive=(a[:,:,0]>0)
  negative=(a[:,:,2]>0)
  assert not (positive&negative).any()
  n=positive.sum();m=negative.sum()
  assert n+m>0
  records.append(dict(key=name,n_positive=n,n_negative=m,reported=row.til_percentage,computed=100*n/(n+m),error_pct=abs(row.til_percentage-100*n/(n+m)),count_error=abs(row['Number of TIL Patches']-n),sha256=hashlib.sha256(raw).hexdigest()))
 d=pd.DataFrame(records)
 d.to_csv(CACHE/'mask_check.csv',index=False)
 r={'paired':len(x),'archive_coad_masks':len(z.namelist()),'paired_exact_id':len(d),'matching_positive_count':int(d.count_error.eq(0).sum()),'matching_pct_within_1e_8':int((d.error_pct<1e-8).sum()),'max_abs_pp_error':float(d.error_pct.max())}
 print(r)
 (BASE/'results').mkdir(exist_ok=True)
 (BASE/'results/mask_check.json').write_text(json.dumps(r,indent=2))
 return d
if __name__=='__main__':verify()